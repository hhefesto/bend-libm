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
# The transform runs in place on one Array<Z>, a cell's four words (the
# real and the imaginary double, each its low and high word) side by side:
# the input goes in at its bit-reversed places, the roots of every stage
# are made once into a second array, and the stages (half size m = 1, 2,
# ... N/2) go two at a time, a pass over the cells for each pair. A plan
# is the stages' increments, so making one costs two sines a stage. Every
# number is the one the list and tree transform this replaced computed (the
# same operations on the same operands; test/FftSame.bend holds it to
# those bits); nothing is shared, counted or dropped but the lists a
# caller gives and takes.
#
# A caller that has its terms one by one can do without the lists: write
# them into blank(d)'s cells (term i at cell i), give the array to
# apply.cells, convolve.cells or apply.product, and read the answer's
# terms out of the cells it gets (the same numbers apply and convolve
# list); filled puts a kept list in cells, bins makes an answer run's
# tree.
#
# Not parallel, on this branch: convolve's two forward transforms are
# independent (each has its own cells and its own roots) and were made
# side by side, but a def that can reach a fork runs as tasks, not on the
# stack, once there is more than one thread, and so does every caller of
# it; a caller with many transforms to do is the better grain. Measured in
# AASpectra's fit, which walks stretches of a gradient side by side on 8
# threads: 1.31 s with the transforms forked and worked in rows (branch
# fft-cells, 1939fc4), 1.15 s with neither. A caller whose one wide
# transform is the work takes that branch. Not within a transform here: a
# pass reads what the pass before wrote; the groups of one pass share no
# cell, but they write the one array, which has one owner, and halving it
# for two tasks copies it, which costs more than the pass; a stage's roots
# are a chain, each from the one before.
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

# the 2^d cells; ok: the input had 2^d terms
type Cells is Type:
  Cells{ok: Bool, zs: Array<Z>}

# 2^d cells, all zero
def blank(+d: Nat) -> Array<Z>:
  Array.new(Z, d, zero())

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
def load(xs: List<&2, Z>, left: Nat, +d: Nat, +top: U32, +r: U32, zs: Array<Z>) -> Cells:
  match xs left:
    case Nil{} 0n:
      Cells{True{}, zs}
    case Con{z, t} 1n+p:
      load(t, p, d, top, rev.after(d, r, top), Array.set(Z, zs, r, z))
    case _ _:
      Cells{False{}, zs}

def cells(+p: Plan, xs: List<&2, Z>) -> Cells:
  +d = depth(p)
  load(xs, U32.to_nat(size(p)), d, U32.shr(size(p)), 0, blank(d))

# A read and a write of one cell name it differently: the read i, the
# write i + lap, lap the cells' count (an Array's index wraps at its size,
# so that is the cell i). Compiled (bendbis and clang), a cell's four words
# then get their addresses again at the write, a sum each, where one name
# for both made the compiler keep every word's place from the read to the
# write in the stack: about 50 instructions fewer for four butterflies.

# ---- the roots ----

# A stage of half size m has m roots, w_0 = 1 and each next one its
# predecessor moved on by the stage's increment (the recurrence above, its
# rounding in that order). A transform makes them once, every stage's, into
# one array: the stage of half size m at m to 2m - 1 (cell 0 is not used).
# So a butterfly reads its root, where the loops before worked it out
# again at every block.

# n: the roots left of this stage, k: the next one's cell, w: its value
def roots.go(n: Nat, +k: U32, +ir: D.F64, +ii: D.F64, +wr: D.F64, +wi: D.F64, ws: Array<Z>) -> Array<Z>:
  match n:
    case 0n:
      ws
    case 1n+p:
      +nr = D.add(D.sub(D.mul(wr, ir), D.mul(wi, ii)), wr)
      +ni = D.add(D.add(D.mul(wr, ii), D.mul(wi, ir)), wi)
      roots.go(p, U32.add(k, 1), ir, ii, nr, ni, Array.set(Z, ws, k, Z{wr, wi}))

# every stage's, the outermost first; m: this plan's half size
def roots.of(+p: Plan, +m: U32, ws: Array<Z>) -> Array<Z>:
  match p:
    case Scalar{}:
      ws
    case Radix{+ir, +ii, +q}:
      roots.of(q, U32.shr(m), roots.go(U32.to_nat(m), m, ir, ii, D.one(), D.zero(False{}), ws))

def roots(+p: Plan) -> Array<Z>:
  roots.of(p, U32.shr(size(p)), blank(depth(p)))

# ---- a pass ----

# A pass is one loop over the cells, a turn for each of its groups t = 0,
# 1, ...: a turn reads its roots and its cells, works its butterflies and
# writes the cells (the reads one def after the other, each with what the
# ones before it read and worked out: a def cannot open what it has just
# read). quad: the stages of half sizes m and 2m together; a group is four
# cells i, i + m, i + 2m, i + 3m (k = t mod m, i = 4t - 3k) and their four
# butterflies, the stage m's two (root k both) and then the stage 2m's
# (roots k and k + m) on what those left: the cells are read and written
# once for two stages. one: the stage of half size 1 alone, when the
# stages are an odd number; a group is a butterfly, cells 2t and 2t + 1,
# its root the stage's only one. The butterflies are the old ones, each
# with its own operands in its own order; only the order among butterflies
# that share no cell changed.

# the roots and the cells
type Both is Type:
  Both{ws: Array<Z>, c: Array<Z>}

def one.b(r: Array<Z> & Z, +ar: D.F64, +ai: D.F64, +wr: D.F64, +wi: D.F64, +i: U32) -> Array<Z>:
  (c, Z{+br, +bi}) = r
  +tr = D.sub(D.mul(wr, br), D.mul(wi, bi))
  +ti = D.add(D.mul(wr, bi), D.mul(wi, br))
  Array.set(Z, Array.set(Z, c, i, Z{D.add(ar, tr), D.add(ai, ti)}), U32.add(i, 1), Z{D.sub(ar, tr), D.sub(ai, ti)})

def one.a(r: Array<Z> & Z, +wr: D.F64, +wi: D.F64, +i: U32, +lap: U32) -> Array<Z>:
  (c, Z{+ar, +ai}) = r
  one.b(Array.get(Z, c, U32.add(i, 1)), ar, ai, wr, wi, U32.add(i, lap))

# n: the groups left, t the next; w: the root
def one(n: Nat, +t: U32, +lap: U32, +wr: D.F64, +wi: D.F64, c: Array<Z>) -> Array<Z>:
  match n:
    case 0n:
      c
    case 1n+p:
      one(p, U32.add(t, 1), lap, wr, wi, one.a(Array.get(Z, c, U32.add(t, t)), wr, wi, U32.add(t, t), lap))

def first.w(r: Array<Z> & Z, c: Array<Z>, +sz: U32) -> Both:
  (ws, Z{+wr, +wi}) = r
  Both{ws, one(U32.to_nat(U32.shr(sz)), 0, sz, wr, wi, c)}

def first(odd: Bool, +sz: U32, st: Both) -> Both:
  match odd st:
    case True{} Both{ws, c}:
      first.w(Array.get(Z, ws, 1), c, sz)
    case False{} st:
      st

# The group's four butterflies, a def for each read, in the order the
# numbers are wanted: u, the stage m's root k, and the cells i + m and
# i + 3m it turns (p and q); the cells i and i + 2m and the stage m's four
# sums and differences (b0 to b3); v and x, the stage 2m's roots k and
# k + m, which turn b2 and b3 (f and g); the four cells written. j: the
# root u's cell, m + k.
def quad.x(r: Array<Z> & Z, c: Array<Z>, +b0r: D.F64, +b0i: D.F64, +b1r: D.F64, +b1i: D.F64, +b3r: D.F64, +b3i: D.F64, +fr: D.F64, +fi: D.F64, +i: U32, +m: U32, +lap: U32) -> Both:
  (ws, Z{+xr, +xi}) = r
  +gr = D.sub(D.mul(xr, b3r), D.mul(xi, b3i))
  +gi = D.add(D.mul(xr, b3i), D.mul(xi, b3r))
  +i0 = U32.add(i, lap)
  +i1 = U32.add(i0, m)
  +i2 = U32.add(i1, m)
  c0 = Array.set(Z, c, i0, Z{D.add(b0r, fr), D.add(b0i, fi)})
  c1 = Array.set(Z, c0, i1, Z{D.add(b1r, gr), D.add(b1i, gi)})
  c2 = Array.set(Z, c1, i2, Z{D.sub(b0r, fr), D.sub(b0i, fi)})
  Both{ws, Array.set(Z, c2, U32.add(i2, m), Z{D.sub(b1r, gr), D.sub(b1i, gi)})}

def quad.v(r: Array<Z> & Z, c: Array<Z>, +b0r: D.F64, +b0i: D.F64, +b1r: D.F64, +b1i: D.F64, +b2r: D.F64, +b2i: D.F64, +b3r: D.F64, +b3i: D.F64, +j: U32, +i: U32, +m: U32, +lap: U32) -> Both:
  (ws, Z{+vr, +vi}) = r
  quad.x(Array.get(Z, ws, U32.add(j, U32.add(m, m))), c, b0r, b0i, b1r, b1i, b3r, b3i, D.sub(D.mul(vr, b2r), D.mul(vi, b2i)), D.add(D.mul(vr, b2i), D.mul(vi, b2r)), i, m, lap)

def quad.c(ws: Array<Z>, r: Array<Z> & Z, +b0r: D.F64, +b0i: D.F64, +b1r: D.F64, +b1i: D.F64, +qr: D.F64, +qi: D.F64, +j: U32, +i: U32, +m: U32, +lap: U32) -> Both:
  (c, Z{+cr, +ci}) = r
  quad.v(Array.get(Z, ws, U32.add(j, m)), c, b0r, b0i, b1r, b1i, D.add(cr, qr), D.add(ci, qi), D.sub(cr, qr), D.sub(ci, qi), j, i, m, lap)

def quad.a(ws: Array<Z>, r: Array<Z> & Z, +pr: D.F64, +pi: D.F64, +qr: D.F64, +qi: D.F64, +j: U32, +i: U32, +m: U32, +lap: U32) -> Both:
  (c, Z{+ar, +ai}) = r
  quad.c(ws, Array.get(Z, c, U32.add(i, U32.add(m, m))), D.add(ar, pr), D.add(ai, pi), D.sub(ar, pr), D.sub(ai, pi), qr, qi, j, i, m, lap)

def quad.e(ws: Array<Z>, r: Array<Z> & Z, +ur: D.F64, +ui: D.F64, +pr: D.F64, +pi: D.F64, +j: U32, +i: U32, +m: U32, +lap: U32) -> Both:
  (c, Z{+er, +ei}) = r
  quad.a(ws, Array.get(Z, c, i), pr, pi, D.sub(D.mul(ur, er), D.mul(ui, ei)), D.add(D.mul(ur, ei), D.mul(ui, er)), j, i, m, lap)

def quad.b(ws: Array<Z>, r: Array<Z> & Z, +ur: D.F64, +ui: D.F64, +j: U32, +i: U32, +m: U32, +lap: U32) -> Both:
  (c, Z{+br, +bi}) = r
  quad.e(ws, Array.get(Z, c, U32.add(i, U32.add(m, U32.add(m, m)))), ur, ui, D.sub(D.mul(ur, br), D.mul(ui, bi)), D.add(D.mul(ur, bi), D.mul(ui, br)), j, i, m, lap)

def quad.u(r: Array<Z> & Z, c: Array<Z>, +j: U32, +i: U32, +m: U32, +lap: U32) -> Both:
  (ws, Z{+ur, +ui}) = r
  quad.b(ws, Array.get(Z, c, U32.add(i, m)), ur, ui, j, i, m, lap)

# the group t's four butterflies
def quad.at(ws: Array<Z>, c: Array<Z>, +t: U32, +m: U32, +lap: U32) -> Both:
  +k = U32.and(t, U32.sub(m, 1))
  +i = U32.sub(U32.shl(U32.shl(t)), U32.add(k, U32.add(k, k)))
  +j = U32.add(m, k)
  quad.u(Array.get(Z, ws, j), c, j, i, m, lap)

# n: the groups left, t the next
def quad(n: Nat, +t: U32, +m: U32, +lap: U32, st: Both) -> Both:
  match n st:
    case 0n st:
      st
    case 1n+p Both{ws, c}:
      quad(p, U32.add(t, 1), m, lap, quad.at(ws, c, t, m, lap))

# n pairs of stages from the half sizes m and 2m out, on the sz cells
def pairs(n: Nat, +m: U32, +sz: U32, st: Both) -> Both:
  match n:
    case 0n:
      st
    case 1n+p:
      pairs(p, U32.shl(U32.shl(m)), sz, quad(U32.to_nat(U32.shr(U32.shr(sz))), 0, m, sz, st))

# 1 when the stages are an odd number
def odd(+d: Nat) -> U32:
  U32.and(U32.from_nat(d), 1)

# The stage of half size 1 alone when the stages are an odd number (o),
# then the pairs. (Every pass goes over all the cells: with a cell's words
# together and the roots read, going chunk by chunk first, as the four
# arrays of words needed past 2048 cells, changes no time up to 65,536
# cells, the passes being bound by the arithmetic and not by the caches.)
def passes(+d: Nat, +sz: U32, +o: U32, st: Both) -> Both:
  pairs(U32.to_nat(U32.shr(U32.sub(U32.from_nat(d), o))), U32.add(1, o), sz, first(U32.is_eq(o, 1), sz, st))

def cells.of(st: Both) -> Cells:
  Both{ws, c} = st
  Cells{True{}, c}

def staged(+p: Plan, c: Cells) -> Cells:
  match c:
    case Cells{True{}, zs}:
      cells.of(passes(depth(p), size(p), odd(depth(p)), Both{roots(p), zs}))
    case Cells{False{}, zs}:
      Cells{False{}, zs}

# the transform of xs, in its cells
def transform(+p: Plan, xs: List<&2, Z>) -> Cells:
  staged(p, cells(p, xs))

# ---- out of the cells ----

# the cells below i onto acc, the last first (n: how many)
def dump(n: Nat, +i: U32, r: Array<Z> & Z, acc: List<&2, Z>) -> List<&2, Z>:
  match n:
    case 0n:
      acc
    case 1n+p:
      (c, z) = r
      +j = U32.sub(i, 1)
      dump(p, j, Array.get(Z, c, j), z <> acc)

def listed(+sz: U32, c: Cells) -> Maybe<&2, List<&2, Z>>:
  match c:
    case Cells{True{}, zs}:
      +l = U32.sub(sz, 1)
      Some{dump(U32.to_nat(sz), l, Array.get(Z, zs, l), [])}
    case Cells{False{}, zs}:
      None{}

# the same, as leaves
def leaves(n: Nat, +i: U32, r: Array<Z> & Z, acc: List<&2, Bins>) -> List<&2, Bins>:
  match n:
    case 0n:
      acc
    case 1n+p:
      (c, z) = r
      +j = U32.sub(i, 1)
      leaves(p, j, Array.get(Z, c, j), Bin{z} <> acc)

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
    case Cells{True{}, zs}:
      +l = U32.sub(sz, 1)
      joined(d, leaves(U32.to_nat(sz), l, Array.get(Z, zs, l), []))
    case Cells{False{}, zs}:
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
      l = product(a, c)
      r = product(b, d)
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
def times(n: Nat, +i: U32, +r: U32, +d: Nat, +top: U32, x: Array<Z> & Z, y: Array<Z> & Z, o: Array<Z>) -> Cells:
  match n:
    case 0n:
      Cells{True{}, o}
    case 1n+p:
      (a, Z{+xr, +xi}) = x
      (b, Z{+yr, +yi}) = y
      +zr = D.sub(D.mul(xr, yr), D.mul(xi, yi))
      +zi = D.add(D.mul(xr, yi), D.mul(xi, yr))
      +j = U32.add(i, 1)
      times(p, j, rev.after(d, r, top), d, top, Array.get(Z, a, j), Array.get(Z, b, j), Array.set(Z, o, r, Z{zr, zi}))

def spectral(+d: Nat, +sz: U32, x: Cells, y: Cells) -> Cells:
  match x y:
    case Cells{True{}, a} Cells{True{}, b}:
      times(U32.to_nat(sz), 0, 0, d, U32.shr(sz), Array.get(Z, a, 0), Array.get(Z, b, 0), blank(d))
    case Cells{u, a} Cells{v, b}:
      Cells{False{}, a}

# Circular convolution times N. Callers can keep a spectrum from run
# and use product / flatten / inverse directly for repeated use.
def convolve(+forward: Plan, +backward: Plan, xs: List<&2, Z>, ys: List<&2, Z>) -> Maybe<&2, List<&2, Z>>:
  a = transform(forward, xs)
  b = transform(forward, ys)
  listed(size(forward), staged(backward, spectral(depth(forward), size(forward), a, b)))

# ---- a caller's cells ----

# For a caller that makes its terms one by one and reads the answer's one
# by one: blank(d) is 2^d cells of zeros to write the terms in, the term i
# at cell i (Array.set(Z, zs, i, z)); the Cells these answer hold the
# answer's term k at cell k (Array.get(Z, zs, k)), ok false when the array
# given was not of the plan's 2^d cells (the cells then are not the
# answer). The numbers are apply's and convolve's on the lists of the same
# terms.

# the cells i and r change places (i below r)
def swap.b(r: Array<Z> & Z, a: Z, +i: U32, +j: U32) -> Array<Z>:
  (zs, b) = r
  Array.set(Z, Array.set(Z, zs, i, b), j, a)

def swap.a(r: Array<Z> & Z, +i: U32, +j: U32, +lap: U32) -> Array<Z>:
  (zs, a) = r
  swap.b(Array.get(Z, zs, j), a, U32.add(i, lap), U32.add(j, lap))

def swap(lower: Bool, zs: Array<Z>, +i: U32, +r: U32, +lap: U32) -> Array<Z>:
  match lower:
    case True{}:
      swap.a(Array.get(Z, zs, i), i, r, lap)
    case False{}:
      zs

# every term to its bit-reversed cell, in place (n: the cells left, i the
# next, r its bit-reversed index)
def permute(n: Nat, +i: U32, +r: U32, +d: Nat, +top: U32, +lap: U32, zs: Array<Z>) -> Array<Z>:
  match n:
    case 0n:
      zs
    case 1n+p:
      permute(p, U32.add(i, 1), rev.after(d, r, top), d, top, lap, swap(U32.is_lt(i, r), zs, i, r, lap))

def turned(fits: Bool, +p: Plan, zs: Array<Z>) -> Cells:
  match fits:
    case True{}:
      staged(p, Cells{True{}, permute(U32.to_nat(size(p)), 0, 0, depth(p), U32.shr(size(p)), size(p), zs)})
    case False{}:
      Cells{False{}, zs}

def sized(+p: Plan, r: Array<Z> & U32) -> Cells:
  (zs, n) = r
  turned(U32.is_eq(n, size(p)), p, zs)

# the transform of the terms in zs (apply's numbers)
def apply.cells(+p: Plan, zs: Array<Z>) -> Cells:
  sized(p, Array.size(Z, zs))

# the transform by p of the products x[i] y[i] of two answers' terms
# (inverse(p, the products' list)'s numbers)
def apply.product(+p: Plan, x: Cells, y: Cells) -> Cells:
  staged(p, spectral(depth(p), size(p), x, y))

# an answer's terms as run's tree, for a caller that reads them out of
# order or from many places at once (run's numbers; Invalid when ok is
# false)
def bins(+p: Plan, c: Cells) -> Bins:
  tree(depth(p), size(p), c)

# convolve's numbers
def convolve.cells(+forward: Plan, +backward: Plan, xs: Array<Z>, ys: Array<Z>) -> Cells:
  a = apply.cells(forward, xs)
  b = apply.cells(forward, ys)
  apply.product(backward, a, b)

# a list's terms in cells, the term i at cell i (left: the cells not filled)
def fill(xs: List<&2, Z>, left: Nat, +i: U32, zs: Array<Z>) -> Cells:
  match xs left:
    case Nil{} 0n:
      Cells{True{}, zs}
    case Con{z, t} 1n+p:
      fill(t, p, U32.add(i, 1), Array.set(Z, zs, i, z))
    case _ _:
      Cells{False{}, zs}

# the terms of xs as an answer's (for apply.product with a list kept)
def filled(+p: Plan, xs: List<&2, Z>) -> Cells:
  fill(xs, U32.to_nat(size(p)), 0, blank(depth(p)))
