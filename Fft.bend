import Base
import ../bend-collections/src/math/f64.bend as D
import ./Sin.bend as S

# Binary64 radix-2 complex DFT, no normalization in either direction.
# For N=2^depth, the meaning in real arithmetic is
#   out[k] = sum_j in[j] exp(i sign 2 pi j k/N).
# Supply the rounded positive full turn to plan; negative reverses sign.
# At each stage generate successive roots by adding w * (exp(i a)-1)
# to w, evaluating cos(a)-1 as -2 sin(a/2)^2. The order of rounding
# along this recurrence matters.
#
# The transform runs in place on four Array<U32> (the cells' real and
# imaginary doubles, each as its low and high words): the input goes in at
# its bit-reversed places, then each stage (half size m = 1, 2, ... N/2)
# is one loop over its N/2 butterflies, root by root (the root moved on
# by the recurrence, in the loop's own words) and block by block; past
# 2048 cells, chunk by chunk first (CHUNK, below). A plan
# is the stages' increments, so making one costs two sines a stage. Every
# number is the one the list and tree transform this replaces computed (the
# same operations on the same operands); nothing is shared, counted or
# dropped but the input list and the answer.
#
# Parallel: convolve's two forward transforms (independent). Not within a
# transform: its butterflies write one array in place, and a stage reads
# what the stage before wrote.
#
# apply returns None on any other length. Use a bounded depth.

type Z is Data:
  Z{re: D.F64, im: D.F64}

def zero() -> Z:
  Z{D.zero(False{}), D.zero(False{})}

def add(x: Z, y: Z) -> Z:
  Z{a, b} = x
  Z{c, d} = y
  Z{D.add(a, c), D.add(b, d)}

def sub(x: Z, y: Z) -> Z:
  Z{a, b} = x
  Z{c, d} = y
  Z{D.sub(a, c), D.sub(b, d)}

def mul(x: Z, y: Z) -> Z:
  Z{+a, +b} = x
  Z{+c, +d} = y
  Z{D.sub(D.mul(a, c), D.mul(b, d)), D.add(D.mul(a, d), D.mul(b, c))}

# A complete binary tree in increasing order, with 2^d leaves.
type Bins is Data:
  Bin{z: Z}
  Halves{left: Bins, right: Bins}
  Invalid{}

# a stage's increment exp(i a) - 1, the outermost stage first
type Plan is Data:
  Scalar{}
  Radix{ir: D.F64, ii: D.F64, inner: Plan}

def plan(d: Nat, +signed.turn: D.F64) -> Plan:
  match d:
    case 0n:
      Scalar{}
    case 1n++p:
      +a = D.div(signed.turn, D.of_nat(Nat.pow(2n, 1n+p)))
      +s = S.sin(D.mul(D.of_bits(1071644672, 0), a))
      Radix{D.mul(D.mul(D.neg(D.of_nat(2n)), s), s), S.sin(a), plan(p, signed.turn)}

# 2^depth
def size(+p: Plan) -> U32:
  match p:
    case Scalar{}:
      1
    case Radix{ir, ii, +q}:
      U32.shl(size(q))

def depth(+p: Plan) -> Nat:
  match p:
    case Scalar{}:
      0n
    case Radix{ir, ii, +q}:
      1n+depth(q)

# ---- the cells ----

# the 2^d cells' words (re's low and high, im's low and high); ok: the
# input had 2^d terms
type Cells is Type:
  Cells{ok: Bool, rl: Array<U32>, rh: Array<U32>, il: Array<U32>, ih: Array<U32>}

# the index after r, counting from the top bit down (bit: the bit to try,
# z: r has it clear)
def rev.next(d: Nat, z: Bool, +r: U32, +bit: U32) -> U32:
  match d z:
    case 0n _:
      r
    case 1n+p True{}:
      U32.or(r, bit)
    case 1n+p False{}:
      +r2 = U32.xor(r, bit)
      +b2 = U32.shr(bit)
      rev.next(p, U32.is_zero(U32.and(r2, b2)), r2, b2)

def rev.after(+d: Nat, +r: U32, +top: U32) -> U32:
  rev.next(d, U32.is_zero(U32.and(r, top)), r, top)

# the terms into their bit-reversed cells (left: the cells not filled yet)
def load(xs: List<&2, Z>, left: Nat, +d: Nat, +top: U32, +r: U32, rl: Array<U32>, rh: Array<U32>, il: Array<U32>, ih: Array<U32>) -> Cells:
  match xs left:
    case Nil{} 0n:
      Cells{True{}, rl, rh, il, ih}
    case Con{Z{+re, +im}, t} 1n+p:
      load(t, p, d, top, rev.after(d, r, top), Array.set(U32, rl, r, D.word_lo(re)), Array.set(U32, rh, r, D.word_hi(re)), Array.set(U32, il, r, D.word_lo(im)), Array.set(U32, ih, r, D.word_hi(im)))
    case _ _:
      Cells{False{}, rl, rh, il, ih}

def cells(+p: Plan, xs: List<&2, Z>) -> Cells:
  +d = depth(p)
  load(xs, U32.to_nat(size(p)), d, U32.shr(size(p)), 0, [0 : U32^d], [0 : U32^d], [0 : U32^d], [0 : U32^d])

# ---- a stage ----

# A stage's N/2 butterflies (cells i and j = i + m, root w_k, k = i mod 2m)
# go one of two ways, both a loop of two turns a butterfly: the first turn
# has cell i's words in hand and asks for cell j's, the second has those and
# writes the two cells. across: one root's butterflies, block after block
# (i, i + 2m, ...); along: one block's, root after root (the root moved on
# by the recurrence at each). A stage with fewer blocks than WIDE goes
# along its blocks, the others across each root: either way few calls.

def WIDE() -> U32:
  4

# n: two for each butterfly left; w the root; a the cell i (second turn)
def across(n: Nat, ph: Bool, +i: U32, +m: U32, +wr: D.F64, +wi: D.F64, +ar: D.F64, +ai: D.F64, rl: Array<U32> & U32, rh: Array<U32> & U32, il: Array<U32> & U32, ih: Array<U32> & U32) -> Cells:
  match n ph:
    case 0n _:
      (a, xl) = rl
      (b, xh) = rh
      (c, yl) = il
      (e, yh) = ih
      Cells{True{}, a, b, c, e}
    case 1n+p True{}:
      (a, +xl) = rl
      (b, +xh) = rh
      (c, +yl) = il
      (e, +yh) = ih
      +j = U32.add(i, m)
      across(p, False{}, i, m, wr, wi, D.of_bits(xh, xl), D.of_bits(yh, yl), a[j], b[j], c[j], e[j])
    case 1n+p False{}:
      (a, +xl) = rl
      (b, +xh) = rh
      (c, +yl) = il
      (e, +yh) = ih
      +br = D.of_bits(xh, xl)
      +bi = D.of_bits(yh, yl)
      +tr = D.sub(D.mul(wr, br), D.mul(wi, bi))
      +ti = D.add(D.mul(wr, bi), D.mul(wi, br))
      +sr = D.add(ar, tr)
      +si = D.add(ai, ti)
      +dr = D.sub(ar, tr)
      +di = D.sub(ai, ti)
      +j = U32.add(i, m)
      +i2 = U32.add(j, m)
      a2 = Array.set(U32, Array.set(U32, a, i, D.word_lo(sr)), j, D.word_lo(dr))
      b2 = Array.set(U32, Array.set(U32, b, i, D.word_hi(sr)), j, D.word_hi(dr))
      c2 = Array.set(U32, Array.set(U32, c, i, D.word_lo(si)), j, D.word_lo(di))
      e2 = Array.set(U32, Array.set(U32, e, i, D.word_hi(si)), j, D.word_hi(di))
      across(p, True{}, i2, m, wr, wi, ar, ai, a2[i2], b2[i2], c2[i2], e2[i2])

# the same along a block: the next butterfly is cell i + 1's, the root's
# successor's
def along(n: Nat, ph: Bool, +i: U32, +m: U32, +ir: D.F64, +ii: D.F64, +wr: D.F64, +wi: D.F64, +ar: D.F64, +ai: D.F64, rl: Array<U32> & U32, rh: Array<U32> & U32, il: Array<U32> & U32, ih: Array<U32> & U32) -> Cells:
  match n ph:
    case 0n _:
      (a, xl) = rl
      (b, xh) = rh
      (c, yl) = il
      (e, yh) = ih
      Cells{True{}, a, b, c, e}
    case 1n+p True{}:
      (a, +xl) = rl
      (b, +xh) = rh
      (c, +yl) = il
      (e, +yh) = ih
      +j = U32.add(i, m)
      along(p, False{}, i, m, ir, ii, wr, wi, D.of_bits(xh, xl), D.of_bits(yh, yl), a[j], b[j], c[j], e[j])
    case 1n+p False{}:
      (a, +xl) = rl
      (b, +xh) = rh
      (c, +yl) = il
      (e, +yh) = ih
      +br = D.of_bits(xh, xl)
      +bi = D.of_bits(yh, yl)
      +tr = D.sub(D.mul(wr, br), D.mul(wi, bi))
      +ti = D.add(D.mul(wr, bi), D.mul(wi, br))
      +sr = D.add(ar, tr)
      +si = D.add(ai, ti)
      +dr = D.sub(ar, tr)
      +di = D.sub(ai, ti)
      +j = U32.add(i, m)
      +i2 = U32.add(i, 1)
      +nr = D.add(D.sub(D.mul(wr, ir), D.mul(wi, ii)), wr)
      +ni = D.add(D.add(D.mul(wr, ii), D.mul(wi, ir)), wi)
      a2 = Array.set(U32, Array.set(U32, a, i, D.word_lo(sr)), j, D.word_lo(dr))
      b2 = Array.set(U32, Array.set(U32, b, i, D.word_hi(sr)), j, D.word_hi(dr))
      c2 = Array.set(U32, Array.set(U32, c, i, D.word_lo(si)), j, D.word_lo(di))
      e2 = Array.set(U32, Array.set(U32, e, i, D.word_hi(si)), j, D.word_hi(di))
      along(p, True{}, i2, m, ir, ii, nr, ni, ar, ai, a2[i2], b2[i2], c2[i2], e2[i2])

# every root's butterflies (left: the roots to go, k the next, w its value)
def roots.over(left: Nat, +k: U32, +m: U32, +n2: Nat, +ir: D.F64, +ii: D.F64, +wr: D.F64, +wi: D.F64, c: Cells) -> Cells:
  match left c:
    case 1n+p Cells{ok, a, b, cc, e}:
      +z = D.zero(False{})
      +nr = D.add(D.sub(D.mul(wr, ir), D.mul(wi, ii)), wr)
      +ni = D.add(D.add(D.mul(wr, ii), D.mul(wi, ir)), wi)
      roots.over(p, U32.add(k, 1), m, n2, ir, ii, nr, ni, across(n2, True{}, k, m, wr, wi, z, z, a[k], b[k], cc[k], e[k]))
    case _ c:
      c

# every block's (left: the blocks to go, s the next one's first cell)
def blocks.over(left: Nat, +s: U32, +m: U32, +n2: Nat, +ir: D.F64, +ii: D.F64, c: Cells) -> Cells:
  match left c:
    case 1n+p Cells{ok, a, b, cc, e}:
      +z = D.zero(False{})
      blocks.over(p, U32.add(s, U32.add(m, m)), m, n2, ir, ii, along(n2, True{}, s, m, ir, ii, D.one(), z, z, z, a[s], b[s], cc[s], e[s]))
    case _ c:
      c

# the stage of half size m on the sz cells from s (few: its blocks are
# under WIDE)
def stage(few: Bool, +s: U32, +m: U32, +sz: U32, +ir: D.F64, +ii: D.F64, c: Cells) -> Cells:
  match few:
    case True{}:
      blocks.over(U32.to_nat(U32.div(sz, U32.add(m, m))), s, m, U32.to_nat(U32.add(m, m)), ir, ii, c)
    case False{}:
      roots.over(U32.to_nat(m), s, m, U32.to_nat(U32.div(sz, m)), ir, ii, D.one(), D.zero(False{}), c)

# the stages from the innermost (m = 1) out, on the sz cells from s; m:
# this plan's half size
def stages(+p: Plan, +s: U32, +m: U32, +sz: U32, c: Cells) -> Cells:
  match p:
    case Scalar{}:
      c
    case Radix{+ir, +ii, +q}:
      stage(U32.is_lt(U32.div(sz, U32.add(m, m)), WIDE()), s, m, sz, ir, ii, stages(q, s, U32.shr(m), sz, c))

# A transform wider than a chunk goes chunk by chunk first: a chunk's cells
# (2048 of them, 32 KB of words) stay in the near caches through all the stages that fit
# in it, where a stage across the whole transform touches cells a power of
# two apart, which fall in the same few cache lines' places and push each
# other out. The stages wider than a chunk then go along their blocks, each
# a pass over the cells in order. The butterflies and their roots are the
# same ones: only the order among butterflies that share no cell changes.

def CHUNK() -> U32:
  2048

def CHUNK.depth() -> Nat:
  11n

# chunk after chunk (left: how many, s: the next one's first cell): the
# plan q's stages, a chunk's own, on each
def chunks.over(left: Nat, +s: U32, +q: Plan, c: Cells) -> Cells:
  match left:
    case 0n:
      c
    case 1n+p:
      chunks.over(p, U32.add(s, CHUNK()), q, stages(q, s, U32.shr(CHUNK()), CHUNK(), c))

# n: the plan's stages wider than a chunk, the outermost first; under
# them, the chunks
def wide(n: Nat, +p: Plan, +m: U32, +sz: U32, c: Cells) -> Cells:
  match n p:
    case 0n q:
      chunks.over(U32.to_nat(U32.div(sz, CHUNK())), 0, q, c)
    case 1n+k Radix{+ir, +ii, +q}:
      blocks.over(U32.to_nat(U32.div(sz, U32.add(m, m))), 0, m, U32.to_nat(U32.add(m, m)), ir, ii, wide(k, q, U32.shr(m), sz, c))
    case 1n+k Scalar{}:
      c

def scheduled(small: Bool, +p: Plan, c: Cells) -> Cells:
  match small:
    case True{}:
      stages(p, 0, U32.shr(size(p)), size(p), c)
    case False{}:
      wide(Nat.sub(depth(p), CHUNK.depth()), p, U32.shr(size(p)), size(p), c)

def staged(+p: Plan, c: Cells) -> Cells:
  match c:
    case Cells{True{}, a, b, cc, e}:
      scheduled(U32.is_le(size(p), CHUNK()), p, Cells{True{}, a, b, cc, e})
    case Cells{False{}, a, b, cc, e}:
      Cells{False{}, a, b, cc, e}

# the transform of xs, in its cells
def transform(+p: Plan, xs: List<&2, Z>) -> Cells:
  staged(p, cells(p, xs))

# ---- out of the cells ----

# the cells below i onto acc, the last first (n: how many)
def dump(n: Nat, +i: U32, rl: Array<U32> & U32, rh: Array<U32> & U32, il: Array<U32> & U32, ih: Array<U32> & U32, acc: List<&2, Z>) -> List<&2, Z>:
  match n:
    case 0n:
      acc
    case 1n+p:
      (a, +xl) = rl
      (b, +xh) = rh
      (c, +yl) = il
      (e, +yh) = ih
      +j = U32.sub(i, 1)
      dump(p, j, a[j], b[j], c[j], e[j], Z{D.of_bits(xh, xl), D.of_bits(yh, yl)} <> acc)

def listed(+sz: U32, c: Cells) -> Maybe<&2, List<&2, Z>>:
  match c:
    case Cells{True{}, a, b, cc, e}:
      +l = U32.sub(sz, 1)
      Some{dump(U32.to_nat(sz), l, a[l], b[l], cc[l], e[l], [])}
    case Cells{False{}, a, b, cc, e}:
      None{}

# the same, as leaves
def leaves(n: Nat, +i: U32, rl: Array<U32> & U32, rh: Array<U32> & U32, il: Array<U32> & U32, ih: Array<U32> & U32, acc: List<&2, Bins>) -> List<&2, Bins>:
  match n:
    case 0n:
      acc
    case 1n+p:
      (a, +xl) = rl
      (b, +xh) = rh
      (c, +yl) = il
      (e, +yh) = ih
      +j = U32.sub(i, 1)
      leaves(p, j, a[j], b[j], c[j], e[j], Bin{Z{D.of_bits(xh, xl), D.of_bits(yh, yl)}} <> acc)

def paired(xs: List<&2, Bins>) -> List<&2, Bins>:
  match xs:
    case Con{a, Con{b, t}}:
      Halves{a, b} <> paired(t)
    case _:
      []

# 2^d trees in order as one
def joined(d: Nat, xs: List<&2, Bins>) -> Bins:
  match d xs:
    case 0n Con{a, t}:
      a
    case 1n+p xs:
      joined(p, paired(xs))
    case _ _:
      Invalid{}

def tree(+d: Nat, +sz: U32, c: Cells) -> Bins:
  match c:
    case Cells{True{}, a, b, cc, e}:
      +l = U32.sub(sz, 1)
      joined(d, leaves(U32.to_nat(sz), l, a[l], b[l], cc[l], e[l], []))
    case Cells{False{}, a, b, cc, e}:
      Invalid{}

def run(+p: Plan, xs: List<&2, Z>) -> Bins:
  tree(depth(p), size(p), transform(p, xs))

def cons(x: Z, tail: Maybe<&2, List<&2, Z>>) -> Maybe<&2, List<&2, Z>>:
  match tail:
    case None{}:
      None{}
    case Some{xs}:
      Some{x <> xs}

def flatten(t: Bins, tail: Maybe<&2, List<&2, Z>>) -> Maybe<&2, List<&2, Z>>:
  match t:
    case Bin{x}:
      cons(x, tail)
    case Halves{l, r}:
      flatten(l, flatten(r, tail))
    case Invalid{}:
      None{}

def apply(+p: Plan, xs: List<&2, Z>) -> Maybe<&2, List<&2, Z>>:
  listed(size(p), transform(p, xs))

# Pointwise spectral product. Invalid sizes propagate to flatten.
def product(x: Bins, y: Bins) -> Bins:
  match x y:
    case Bin{a} Bin{b}:
      Bin{mul(a, b)}
    case Halves{a, b} Halves{c, d}:
      l r = product(a, c) product(b, d)
      Halves{l, r}
    case _ _:
      Invalid{}

def inverse(+p: Plan, xs: Maybe<&2, List<&2, Z>>) -> Maybe<&2, List<&2, Z>>:
  match xs:
    case None{}:
      None{}
    case Some{ys}:
      apply(p, ys)

# ---- convolution in the cells ----

# x[i] y[i] into the bit-reversed cell of i (r), for the transform back:
# the cells of x and y at i are in hand
def times(n: Nat, +i: U32, +r: U32, +d: Nat, +top: U32, xrl: Array<U32> & U32, xrh: Array<U32> & U32, xil: Array<U32> & U32, xih: Array<U32> & U32, yrl: Array<U32> & U32, yrh: Array<U32> & U32, yil: Array<U32> & U32, yih: Array<U32> & U32, orl: Array<U32>, orh: Array<U32>, oil: Array<U32>, oih: Array<U32>) -> Cells:
  match n:
    case 0n:
      Cells{True{}, orl, orh, oil, oih}
    case 1n+p:
      (a, +al) = xrl
      (b, +ah) = xrh
      (c, +bl) = xil
      (e, +bh) = xih
      (f, +cl) = yrl
      (g, +ch) = yrh
      (h, +dl) = yil
      (k, +dh) = yih
      +xr = D.of_bits(ah, al)
      +xi = D.of_bits(bh, bl)
      +yr = D.of_bits(ch, cl)
      +yi = D.of_bits(dh, dl)
      +zr = D.sub(D.mul(xr, yr), D.mul(xi, yi))
      +zi = D.add(D.mul(xr, yi), D.mul(xi, yr))
      +j = U32.add(i, 1)
      times(p, j, rev.after(d, r, top), d, top, a[j], b[j], c[j], e[j], f[j], g[j], h[j], k[j], Array.set(U32, orl, r, D.word_lo(zr)), Array.set(U32, orh, r, D.word_hi(zr)), Array.set(U32, oil, r, D.word_lo(zi)), Array.set(U32, oih, r, D.word_hi(zi)))

def spectral(+d: Nat, +sz: U32, x: Cells, y: Cells) -> Cells:
  match x y:
    case Cells{True{}, a, b, c, e} Cells{True{}, f, g, h, k}:
      times(U32.to_nat(sz), 0, 0, d, U32.shr(sz), a[0], b[0], c[0], e[0], f[0], g[0], h[0], k[0], [0 : U32^d], [0 : U32^d], [0 : U32^d], [0 : U32^d])
    case Cells{u, a, b, c, e} Cells{v, f, g, h, k}:
      Cells{False{}, a, b, c, e}

# Circular convolution times N. Callers can keep a spectrum from run
# and use product / flatten / inverse directly for repeated use.
def convolve(+forward: Plan, +backward: Plan, xs: List<&2, Z>, ys: List<&2, Z>) -> Maybe<&2, List<&2, Z>>:
  a b = transform(forward, xs) transform(forward, ys)
  listed(size(forward), staged(backward, spectral(depth(forward), size(forward), a, b)))
