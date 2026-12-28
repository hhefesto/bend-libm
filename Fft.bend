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
# Parallel: convolve's two forward transforms (independent: each has its
# own cells and its own roots); and, from 4096 cells on, the transform
# itself, worked in rows ("rows" below: the same butterflies and roots,
# so the same numbers, in arrays of their own for the threads to share).
# A pass still reads what the pass before wrote, and a stage's roots are
# a chain, each from the one before: two stages' chains go side by side
# in one loop, a root of each a turn.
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

# Two stages' roots at once, n of each (a's from the cell ka on, b's from
# kb on): the two chains do not wait for each other, so a turn works a
# step of both in little more than the time of one. Answers a's next root.
def roots.two(n: Nat, +ka: U32, +kb: U32, +air: D.F64, +aii: D.F64, +bir: D.F64, +bii: D.F64, +ar: D.F64, +ai: D.F64, +br: D.F64, +bi: D.F64, ws: Array<Z>) -> Array<Z> & Z:
  match n:
    case 0n:
      (ws, Z{ar, ai})
    case 1n+p:
      +nar = D.add(D.sub(D.mul(ar, air), D.mul(ai, aii)), ar)
      +nai = D.add(D.add(D.mul(ar, aii), D.mul(ai, air)), ai)
      +nbr = D.add(D.sub(D.mul(br, bir), D.mul(bi, bii)), br)
      +nbi = D.add(D.add(D.mul(br, bii), D.mul(bi, bir)), bi)
      roots.two(p, U32.add(ka, 1), U32.add(kb, 1), air, aii, bir, bii, nar, nai, nbr, nbi, Array.set(Z, Array.set(Z, ws, ka, Z{ar, ai}), kb, Z{br, bi}))

# The outermost stage's roots (a) beside the other stages', these one
# stage after the other (p: the next of them, m its half size; ka: a's
# next cell; r: the array and a's next root).
def roots.rest(+p: Plan, +m: U32, +ka: U32, +air: D.F64, +aii: D.F64, r: Array<Z> & Z) -> Array<Z> & Z:
  match p:
    case Scalar{}:
      r
    case Radix{+bir, +bii, +q}:
      (ws, Z{+ar, +ai}) = r
      roots.rest(q, U32.shr(m), U32.add(ka, m), air, aii, roots.two(U32.to_nat(m), ka, m, air, aii, bir, bii, ar, ai, D.one(), D.zero(False{}), ws))

def roots.last(r: Array<Z> & Z, +k: U32) -> Array<Z>:
  (ws, z) = r
  Array.set(Z, ws, k, z)

# Every stage's; m: this plan's half size. The other stages have one root
# fewer than the outermost between them: its last is written alone.
def roots.of(+p: Plan, +m: U32, ws: Array<Z>) -> Array<Z>:
  match p:
    case Scalar{}:
      ws
    case Radix{+ir, +ii, +q}:
      roots.last(roots.rest(q, U32.shr(m), m, ir, ii, (ws, Z{D.one(), D.zero(False{})})), U32.sub(U32.add(m, m), 1))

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

# ---- terms in their own order ----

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

# ---- rows ----

# A large transform is worked in R rows (R = 4^h), so that threads can
# share it: an array has one owner, so each piece of work has arrays of
# its own. The row b holds the terms b S to (b + 1) S - 1 in their order,
# S a row's cells; a term's cell in the transform is its index
# bit-reversed, so a row is the cells with the same low bits, the column
# a = b bit-reversed: the cells a, a + R, a + 2R, ...
#
# The stages of half size below R join cells of different rows at the
# same place in each, with one root for the whole of two rows. They go
# first, with nothing moved, two stages a pass over four rows (three
# roots, the same at every place); every place being on its own, the rows
# are cut in K chunks of C cells and a chunk's R tiles (a tile: a chunk of
# one row, an array) are one piece of work.
#
# The other stages stay inside a row: its tiles' cells go to their
# bit-reversed places in one array and it runs the passes above with a
# table of its own, the stage of half size R m having there, at m + q,
# the root a + R q of its chain. A row is one piece of work. Last the
# rows' cells go into one array, the cell i of the column a at a + R i,
# four arrays into one at a time.
#
# The butterflies are those of the passes above, each with its operands
# and its root; a stage's roots are still one chain from 1, dealt to the
# rows' tables as it goes.
#
# Side by side, always as two halves of the same work, each halved again
# (README.md has what the threads make of other shapes): the K chunks,
# and beside them the two halves of the rows' tables (the outermost
# stage's roots, and all the others'); then the R rows, and the
# four-into-one arrays of each level but the last. One after the other:
# the terms into tiles, the tiles' handing from chunks to rows, the last
# four arrays into one, since the array given and the array answered have
# one owner each; and a stage's roots, each made from the one before (the
# outermost stage's are half of them all: no thread shortens that chain).

type Four is Type:
  Four{a: Array<Z>, b: Array<Z>, c: Array<Z>, d: Array<Z>}

# the terms; with factors, the terms are x's times y's (else y is not read)
type Source is Type:
  Source{x: Array<Z>, y: Array<Z>}

type Trio is Type:
  Trio{x: Array<Z>, y: Array<Z>, o: Array<Z>}

type Five is Type:
  Five{a: Array<Z>, b: Array<Z>, c: Array<Z>, d: Array<Z>, o: Array<Z>}

# a pass's roots: the stage m's k, the stage 2m's k and k + m
type Three is Data:
  Three{u: Z, v: Z, x: Z}

# arrays one after the other
type Tiles is Type:
  End{}
  Tile{a: Array<Z>, rest: Tiles}

# lists of arrays one after the other: a chunk's tiles by row, or a row's
# table (two halves) and tiles by chunk
type Groups is Type:
  Over{}
  Group{ts: Tiles, rest: Groups}

type Quads is Type:
  Quads{a: Tiles, b: Tiles, c: Tiles, d: Tiles}

# how a transform is worked: in one array, or in 4^rows rows cut in
# 2^chunks chunks
type Split is Data:
  Whole{}
  Tiled{rows: Nat, chunks: Nat}

# By depth, as measured (README.md): in one array below 4096 cells, where
# threads gain little and one thread would lose; 4 rows at 4096, 16 from
# 8192 on, in 4 chunks.
def split.of(+d: Nat) -> Split:
  Bool.pick(Split, Nat.is_lt(d, 12n), Whole{}, Bool.pick(Split, Nat.is_lt(d, 13n), Tiled{1n, 2n}, Tiled{2n, 2n}))

# s for a transform of depth d: a row has two cells at least, a tile one
def split.fit(s: Split, +d: Nat) -> Split:
  match s:
    case Whole{}:
      Whole{}
    case Tiled{+h, +k}:
      +e = Nat.sub(d, Nat.add(h, h))
      Bool.pick(Split, Nat.is_eq(h, 0n), Whole{}, Bool.pick(Split, Nat.is_eq(e, 0n), Whole{}, Tiled{h, Bool.pick(Nat, Nat.is_lt(k, e), k, e)}))

# n cells of src from i on, into dst from j on
def take.b(r: Array<Z> & Z, dst: Array<Z>, +j: U32) -> Array<Z> & Array<Z>:
  (src, z) = r
  (src, Array.set(Z, dst, j, z))

def take(n: Nat, +i: U32, +j: U32, st: Array<Z> & Array<Z>) -> Array<Z> & Array<Z>:
  match n:
    case 0n:
      st
    case 1n+k:
      (src, dst) = st
      take(k, U32.add(i, 1), U32.add(j, 1), take.b(Array.get(Z, src, i), dst, j))

# the products x[i] y[i] of n cells from i on, into o from j on (times'
# operands in times' order)
def mult.y(r: Array<Z> & Z, x: Array<Z>, o: Array<Z>, +xr: D.F64, +xi: D.F64, +j: U32) -> Trio:
  (y, Z{+yr, +yi}) = r
  Trio{x, y, Array.set(Z, o, j, Z{D.sub(D.mul(xr, yr), D.mul(xi, yi)), D.add(D.mul(xr, yi), D.mul(xi, yr))})}

def mult.x(r: Array<Z> & Z, y: Array<Z>, o: Array<Z>, +i: U32, +j: U32) -> Trio:
  (x, Z{+xr, +xi}) = r
  mult.y(Array.get(Z, y, i), x, o, xr, xi, j)

def mult(n: Nat, +i: U32, +j: U32, st: Trio) -> Trio:
  match n st:
    case 0n st:
      st
    case 1n+k Trio{x, y, o}:
      mult(k, U32.add(i, 1), U32.add(j, 1), mult.x(Array.get(Z, x, i), y, o, i, j))

def row.one(r: Array<Z> & Array<Z>, y: Array<Z>) -> Source & Array<Z>:
  (x, o) = r
  (Source{x, y}, o)

def row.two(t: Trio) -> Source & Array<Z>:
  Trio{x, y, o} = t
  (Source{x, y}, o)

# a row: the sz terms from off on (e: a row's depth)
def row(+factors: Bool, s: Source, +off: U32, +e: Nat, +sz: U32) -> Source & Array<Z>:
  match factors s:
    case False{} Source{x, y}:
      row.one(take(U32.to_nat(sz), off, 0, (x, blank(e))), y)
    case True{} Source{x, y}:
      row.two(mult(U32.to_nat(sz), off, 0, Trio{x, y, blank(e)}))

# -- lists of arrays --

def tiles.front(a: Array<Z>, r: Tiles & Tiles) -> Tiles & Tiles:
  (x, y) = r
  (Tile{a, x}, y)

# the first n of ts, and the others
def tiles.cut(n: Nat, ts: Tiles) -> Tiles & Tiles:
  match n ts:
    case 0n ts:
      (End{}, ts)
    case 1n+k End{}:
      (End{}, End{})
    case 1n+k Tile{a, r}:
      tiles.front(a, tiles.cut(k, r))

def tiles.join(xs: Tiles, ys: Tiles) -> Tiles:
  match xs:
    case End{}:
      ys
    case Tile{a, r}:
      Tile{a, tiles.join(r, ys)}

def groups.front(g: Tiles, r: Groups & Groups) -> Groups & Groups:
  (x, y) = r
  (Group{g, x}, y)

def groups.cut(n: Nat, gs: Groups) -> Groups & Groups:
  match n gs:
    case 0n gs:
      (Over{}, gs)
    case 1n+k Over{}:
      (Over{}, Over{})
    case 1n+k Group{g, r}:
      groups.front(g, groups.cut(k, r))

def groups.join(xs: Groups, ys: Groups) -> Groups:
  match xs:
    case Over{}:
      ys
    case Group{g, r}:
      Group{g, groups.join(r, ys)}

# half of 2^p, and 1 of 1
def half.of(p: Nat) -> Nat:
  Nat.pow(2n, Nat.sub(p, 1n))


# -- the terms into tiles --

def tile.on(r: Source & Array<Z>, ts: Tiles) -> Source & Tiles:
  (s, a) = r
  (s, Tile{a, ts})

# n tiles of c cells (2^t), the last first: the terms from off on, then
# from off - step on, ...
def tiles.of(n: Nat, +factors: Bool, st: Source & Tiles, +off: U32, +step: U32, +t: Nat, +c: U32) -> Source & Tiles:
  match n:
    case 0n:
      st
    case 1n+k:
      (s, ts) = st
      tiles.of(k, factors, tile.on(row(factors, s, off, t, c), ts), U32.sub(off, step), step, t, c)

def only.tiles(r: Source & Tiles) -> Tiles:
  (s, ts) = r
  ts

def group.on(r: Source & Tiles, gs: Groups) -> Source & Groups:
  (s, ts) = r
  (s, Group{ts, gs})

# n chunks, the last first, each its tiles by row (off: the chunk's first
# cell in a row; last: the last row's first term; sz: a row's cells)
def groups.of(n: Nat, +factors: Bool, st: Source & Groups, +off: U32, +rows: Nat, +last: U32, +sz: U32, +t: Nat, +c: U32) -> Source & Groups:
  match n:
    case 0n:
      st
    case 1n+k:
      (s, gs) = st
      groups.of(k, factors, group.on(tiles.of(rows, factors, (s, End{}), U32.add(last, off), sz, t, c), gs), U32.sub(off, c), rows, last, sz, t, c)

def only.groups(r: Source & Groups) -> Groups:
  (s, gs) = r
  gs


# -- a pass over four arrays --

# The arrays a, b, c, d are the cells i, i + m, i + 2m, i + 3m of a group of
# quad's, a group at each place of the arrays: quad's butterflies with the
# roots u, v and x, which are the same at every place.
def rows.c(r: Array<Z> & Z, a: Array<Z>, b: Array<Z>, d: Array<Z>, +b0r: D.F64, +b0i: D.F64, +b1r: D.F64, +b1i: D.F64, +qr: D.F64, +qi: D.F64, +vr: D.F64, +vi: D.F64, +xr: D.F64, +xi: D.F64, +j: U32) -> Four:
  (c, Z{+cr, +ci}) = r
  +b2r = D.add(cr, qr)
  +b2i = D.add(ci, qi)
  +b3r = D.sub(cr, qr)
  +b3i = D.sub(ci, qi)
  +fr = D.sub(D.mul(vr, b2r), D.mul(vi, b2i))
  +fi = D.add(D.mul(vr, b2i), D.mul(vi, b2r))
  +gr = D.sub(D.mul(xr, b3r), D.mul(xi, b3i))
  +gi = D.add(D.mul(xr, b3i), D.mul(xi, b3r))
  Four{Array.set(Z, a, j, Z{D.add(b0r, fr), D.add(b0i, fi)}), Array.set(Z, b, j, Z{D.add(b1r, gr), D.add(b1i, gi)}), Array.set(Z, c, j, Z{D.sub(b0r, fr), D.sub(b0i, fi)}), Array.set(Z, d, j, Z{D.sub(b1r, gr), D.sub(b1i, gi)})}

def rows.a(r: Array<Z> & Z, b: Array<Z>, c: Array<Z>, d: Array<Z>, +pr: D.F64, +pi: D.F64, +qr: D.F64, +qi: D.F64, +vr: D.F64, +vi: D.F64, +xr: D.F64, +xi: D.F64, +i: U32, +j: U32) -> Four:
  (a, Z{+ar, +ai}) = r
  rows.c(Array.get(Z, c, i), a, b, d, D.add(ar, pr), D.add(ai, pi), D.sub(ar, pr), D.sub(ai, pi), qr, qi, vr, vi, xr, xi, j)

def rows.d(r: Array<Z> & Z, a: Array<Z>, b: Array<Z>, c: Array<Z>, +ur: D.F64, +ui: D.F64, +pr: D.F64, +pi: D.F64, +vr: D.F64, +vi: D.F64, +xr: D.F64, +xi: D.F64, +i: U32, +j: U32) -> Four:
  (d, Z{+er, +ei}) = r
  rows.a(Array.get(Z, a, i), b, c, d, pr, pi, D.sub(D.mul(ur, er), D.mul(ui, ei)), D.add(D.mul(ur, ei), D.mul(ui, er)), vr, vi, xr, xi, i, j)

def rows.b(r: Array<Z> & Z, a: Array<Z>, c: Array<Z>, d: Array<Z>, +ur: D.F64, +ui: D.F64, +vr: D.F64, +vi: D.F64, +xr: D.F64, +xi: D.F64, +i: U32, +j: U32) -> Four:
  (b, Z{+br, +bi}) = r
  rows.d(Array.get(Z, d, i), a, b, c, ur, ui, D.sub(D.mul(ur, br), D.mul(ui, bi)), D.add(D.mul(ur, bi), D.mul(ui, br)), vr, vi, xr, xi, i, j)

# n: the places left, i the next
def rows(n: Nat, +i: U32, +lap: U32, +ur: D.F64, +ui: D.F64, +vr: D.F64, +vi: D.F64, +xr: D.F64, +xi: D.F64, f: Four) -> Four:
  match n f:
    case 0n f:
      f
    case 1n+k Four{a, b, c, d}:
      rows(k, U32.add(i, 1), lap, ur, ui, vr, vi, xr, xi, rows.b(Array.get(Z, b, i), a, c, d, ur, ui, vr, vi, xr, xi, i, U32.add(i, lap)))

def rows.all(+sz: U32, k: Three, f: Four) -> Four:
  Three{Z{+ur, +ui}, Z{+vr, +vi}, Z{+xr, +xi}} = k
  rows(U32.to_nat(sz), 0, sz, ur, ui, vr, vi, xr, xi, f)

# the roots of the stages below R as a list, the stage m's at m to 2m - 1
# (a list can be read from every pass at once)
def firsts.of(+sz: U32, ws: Array<Z>) -> List<&2, Z>:
  +l = U32.sub(sz, 1)
  dump(U32.to_nat(sz), l, Array.get(Z, ws, l), [])

def root.at(+ws: List<&2, Z>, i: Nat) -> Z:
  Maybe.default(&2, Z, List.get(&2, Z, ws, i), zero())

# the pass of the stages m and 2m: its roots for the columns k (j = m + k)
def three.of(+ws: List<&2, Z>, +j: Nat, +m: Nat) -> Three:
  Three{root.at(ws, j), root.at(ws, Nat.add(j, m)), root.at(ws, Nat.add(j, Nat.add(m, m)))}

# -- the stages below R, over a chunk's tiles --

def quads.on(f: Four, q: Quads) -> Quads:
  Four{a, b, c, d} = f
  Quads{x, y, z, w} = q
  Quads{Tile{a, x}, Tile{b, y}, Tile{c, z}, Tile{d, w}}

# a pass over four lists' tiles, a tile of each at a time
def quads.pass(+sz: U32, +k: Three, q: Quads) -> Quads:
  match q:
    case Quads{Tile{a, x}, Tile{b, y}, Tile{c, z}, Tile{d, w}}:
      quads.on(rows.all(sz, k, Four{a, b, c, d}), quads.pass(sz, k, Quads{x, y, z, w}))
    case Quads{x, y, z, w}:
      Quads{End{}, End{}, End{}, End{}}

def cut.d(r: Tiles & Tiles, a: Tiles, b: Tiles) -> Quads:
  (c, d) = r
  Quads{a, b, c, d}

def cut.c(r: Tiles & Tiles, a: Tiles, +n: Nat) -> Quads:
  (b, rest) = r
  cut.d(tiles.cut(n, rest), a, b)

def cut.b(r: Tiles & Tiles, +n: Nat) -> Quads:
  (a, rest) = r
  cut.c(tiles.cut(n, rest), a, n)

# a list of 4n as four of n
def quarters(+n: Nat, ts: Tiles) -> Quads:
  cut.b(tiles.cut(n, ts), n)

# Rows in their order are the columns bit-reversed: of a list's quarters
# the first is the cells i of a pass, the third the cells i + m, the
# second i + 2m, the fourth i + 3m.
def seg.pass(+sz: U32, +k: Three, q: Quads) -> Quads:
  Quads{a, b, c, d} = q
  quads.pass(sz, k, Quads{a, c, b, d})

def seg.join(q: Quads, tail: Tiles) -> Tiles:
  Quads{a, c, b, d} = q
  tiles.join(a, tiles.join(b, tiles.join(c, tiles.join(d, tail))))

# The roots of every pass, in the order they are used. The pass of the
# stages m = 2^l and 2m takes the list of tiles as m segments; the
# segment g is the columns k = g bit-reversed (below m), its roots m + k
# of the stage m, 2m + k and 3m + k of the stage 2m.
def threes.level(n: Nat, +k: U32, +l: Nat, +top: U32, +m: Nat, +ws: List<&2, Z>, tail: List<&2, Three>) -> List<&2, Three>:
  match n:
    case 0n:
      tail
    case 1n+p:
      three.of(ws, Nat.add(m, U32.to_nat(k)), m) <> threes.level(p, rev.after(l, k, top), l, top, m, ws, tail)

# (h: the passes left, l: the stages before them)
def threes(h: Nat, +l: Nat, +ws: List<&2, Z>) -> List<&2, Three>:
  match h:
    case 0n:
      []
    case 1n+p:
      +m = Nat.pow(2n, l)
      threes.level(m, 0, l, U32.shr(U32.from_nat(m)), m, ws, threes(p, Nat.add(2n, l), ws))

def threes.drop(n: Nat, ks: List<&2, Three>) -> List<&2, Three>:
  match n ks:
    case 0n ks:
      ks
    case 1n+p Nil{}:
      []
    case 1n+p Con{k, t}:
      threes.drop(p, t)

# A pass's segments one after the other, of 4q tiles each (after: the
# segments after this one; ks: its roots, then the others'; r: its
# tiles, and the others').
def segs(after: Nat, ks: List<&2, Three>, r: Tiles & Tiles, +q: Nat, +len: Nat, +sz: U32) -> Tiles:
  match after ks:
    case 0n Con{k, t}:
      (seg, rest) = r
      seg.join(seg.pass(sz, k, quarters(q, seg)), rest)
    case 1n+p Con{k, t}:
      (seg, rest) = r
      seg.join(seg.pass(sz, k, quarters(q, seg)), segs(p, t, tiles.cut(len, rest), q, len, sz))
    case after Nil{}:
      (seg, rest) = r
      tiles.join(seg, rest)

# all the stages below R = 4^h, the first two first (m: this pass's
# segments; ks: its roots and the next passes')
def cross(h: Nat, +m: Nat, +sz: U32, +ks: List<&2, Three>, ts: Tiles) -> Tiles:
  match h:
    case 0n:
      ts
    case 1n++p:
      +len = Nat.pow(4n, Nat.add(1n, p))
      cross(p, Nat.add(Nat.add(m, m), Nat.add(m, m)), sz, threes.drop(m, ks), segs(Nat.sub(m, 1n), ks, tiles.cut(len, ts), Nat.pow(4n, p), len, sz))

# a chunk: the first of gs
def group.cross(gs: Groups, +h: Nat, +sz: U32, +ks: List<&2, Three>) -> Groups:
  match gs:
    case Over{}:
      Over{}
    case Group{ts, rest}:
      Group{cross(h, 1n, sz, ks, ts), rest}

# 2^d chunks side by side, two halves at a time (r: the halves)
def chunks.run(d: Nat, r: Groups & Groups, +h: Nat, +sz: U32, +ks: List<&2, Three>) -> Groups:
  match d:
    case 0n:
      (x, y) = r
      group.cross(x, h, sz, ks)
    case 1n++p:
      (x, y) = r
      a b = chunks.run(p, groups.cut(half.of(p), x), h, sz, ks) chunks.run(p, groups.cut(half.of(p), y), h, sz, ks)
      groups.join(a, b)

# -- the rows' tables --

# The stage of half size R m: its roots one after the other from 1, each
# written as it is made (the roots' recurrence), the root k to the table
# of the column k mod R, at m + k div R. All the tables are one array, the
# row b's at b S on: r is the column's row times S (the columns in order
# are the rows bit-reversed), slot is m + k div R.
def deal.col(n: Nat, +r: U32, +slot: U32, +c: Nat, +top: U32, +ir: D.F64, +ii: D.F64, +wr: D.F64, +wi: D.F64, t: Array<Z>) -> Array<Z> & Z:
  match n:
    case 0n:
      (t, Z{wr, wi})
    case 1n+k:
      +nr = D.add(D.sub(D.mul(wr, ir), D.mul(wi, ii)), wr)
      +ni = D.add(D.add(D.mul(wr, ii), D.mul(wi, ir)), wi)
      deal.col(k, rev.after(c, r, top), slot, c, top, ir, ii, nr, ni, Array.set(Z, t, U32.add(r, slot), Z{wr, wi}))

# n: the roots left, R at a time; q: k div R
def deal(n: Nat, +q: U32, +m: U32, +cols: Nat, +c: Nat, +top: U32, +ir: D.F64, +ii: D.F64, r: Array<Z> & Z) -> Array<Z>:
  match n:
    case 0n:
      (t, w) = r
      t
    case 1n+k:
      (t, Z{+wr, +wi}) = r
      deal(k, U32.add(q, 1), m, cols, c, top, ir, ii, deal.col(cols, 0, U32.add(m, q), c, top, ir, ii, wr, wi, t))

# two stages' next roots
type Twin is Data:
  Twin{a: Z, b: Z}

# Two stages' roots at once, as roots.two: a column's root of each a turn
# (sa, sb: their slots).
def deal.pair(n: Nat, +r: U32, +sa: U32, +sb: U32, +c: Nat, +top: U32, +air: D.F64, +aii: D.F64, +bir: D.F64, +bii: D.F64, +ar: D.F64, +ai: D.F64, +br: D.F64, +bi: D.F64, t: Array<Z>) -> Array<Z> & Twin:
  match n:
    case 0n:
      (t, Twin{Z{ar, ai}, Z{br, bi}})
    case 1n+k:
      +nar = D.add(D.sub(D.mul(ar, air), D.mul(ai, aii)), ar)
      +nai = D.add(D.add(D.mul(ar, aii), D.mul(ai, air)), ai)
      +nbr = D.add(D.sub(D.mul(br, bir), D.mul(bi, bii)), br)
      +nbi = D.add(D.add(D.mul(br, bii), D.mul(bi, bir)), bi)
      deal.pair(k, rev.after(c, r, top), sa, sb, c, top, air, aii, bir, bii, nar, nai, nbr, nbi, Array.set(Z, Array.set(Z, t, U32.add(r, sa), Z{ar, ai}), U32.add(r, sb), Z{br, bi}))

# n: the slots left of the stage b, R roots of each stage at a time
def deal.two(n: Nat, +sa: U32, +sb: U32, +cols: Nat, +c: Nat, +top: U32, +air: D.F64, +aii: D.F64, +bir: D.F64, +bii: D.F64, r: Array<Z> & Twin) -> Array<Z> & Twin:
  match n:
    case 0n:
      r
    case 1n+k:
      (t, Twin{Z{+ar, +ai}, Z{+br, +bi}}) = r
      deal.two(k, U32.add(sa, 1), U32.add(sb, 1), cols, c, top, air, aii, bir, bii, deal.pair(cols, 0, sa, sb, c, top, air, aii, bir, bii, ar, ai, br, bi, t))

# the stage b from its first root
def fresh(r: Array<Z> & Twin) -> Array<Z> & Twin:
  (t, Twin{a, b}) = r
  (t, Twin{a, Z{D.one(), D.zero(False{})}})

# The outermost stage's roots (a) beside the e stages' after it, these
# one stage after the other (p: the next of them, m its half size over R;
# sa: a's next slot).
def deal.rest(e: Nat, +p: Plan, +m: U32, +sa: U32, +cols: Nat, +c: Nat, +top: U32, +air: D.F64, +aii: D.F64, r: Array<Z> & Twin) -> Array<Z> & Twin:
  match e p:
    case 0n p:
      r
    case 1n+k Scalar{}:
      r
    case 1n+k Radix{+bir, +bii, +q}:
      deal.rest(k, q, U32.shr(m), U32.add(sa, m), cols, c, top, air, aii, deal.two(U32.to_nat(m), sa, m, cols, c, top, air, aii, bir, bii, fresh(r)))

def pair.first(r: Array<Z> & Twin) -> Array<Z> & Z:
  (t, Twin{a, b}) = r
  (t, a)

# The tables of the R rows of S cells in one array (hs: S/2; e1: a row's
# stages less the outermost; top: R S/2): the other stages have R roots
# fewer than the outermost between them, its last R are dealt alone.
def tables(+p: Plan, +e1: Nat, +hs: U32, +cols: Nat, +c: Nat, +top: U32) -> Array<Z>:
  match p:
    case Scalar{}:
      blank(0n)
    case Radix{+ir, +ii, +q}:
      deal(1n, 0, U32.sub(U32.add(hs, hs), 1), cols, c, top, ir, ii, pair.first(deal.rest(e1, q, U32.shr(hs), hs, cols, c, top, ir, ii, (blank(Nat.add(c, 1n+e1)), Twin{Z{D.one(), D.zero(False{})}, Z{D.one(), D.zero(False{})}}))))

# the plan e stages in: that of the stages below R
def below(e: Nat, +p: Plan) -> Plan:
  match e p:
    case 0n p:
      p
    case 1n+k Radix{ir, ii, +q}:
      below(k, q)
    case 1n+k Scalar{}:
      Scalar{}

# The rows' tables in two halves, side by side: the outermost stage's
# roots (the slots S/2 to S - 1 of a row's table), one chain, and the
# other stages' (the slots below S/2), two chains at a time; each half an
# array of R S/2 cells as it is dealt, then cut in the rows' tiles. (hs:
# S/2, 2^th; top: R S/4; last: the last row's first cell, (R - 1) S/2.)
def table.top(+p: Plan, +c: Nat, +rows: Nat, +hs: U32, +th: Nat, +top: U32, +last: U32) -> Tiles:
  match p:
    case Radix{+ir, +ii, +q}:
      only.tiles(tiles.of(rows, False{}, (Source{deal(U32.to_nat(hs), 0, 0, rows, c, top, ir, ii, (blank(Nat.add(c, th)), Z{D.one(), D.zero(False{})})), blank(0n)}, End{}), last, hs, th, hs))
    case Scalar{}:
      End{}

# (a row of two cells has no other stage: its tiles stay blank)
def table.low(th: Nat, +p: Plan, +c: Nat, +rows: Nat, +hs: U32, +top: U32, +last: U32) -> Tiles:
  match th:
    case 0n:
      only.tiles(tiles.of(rows, False{}, (Source{blank(c), blank(0n)}, End{}), last, hs, 0n, hs))
    case 1n++k:
      only.tiles(tiles.of(rows, False{}, (Source{tables(below(1n, p), k, U32.shr(hs), rows, c, top), blank(0n)}, End{}), last, hs, 1n+k, hs))

def tables.two(+p: Plan, +c: Nat, +rows: Nat, +hs: U32, +th: Nat, +top: U32, +last: U32) -> Tiles & Tiles:
  a b = table.low(th, p, c, rows, hs, top, last) table.top(p, c, rows, hs, th, top, last)
  (a, b)


# -- a row's own stages --

def both.cells(st: Both) -> Array<Z>:
  Both{ws, c} = st
  c

def second(r: Array<Z> & Array<Z>) -> Array<Z>:
  (a, b) = r
  b

# a tile's n cells from i on to their bit-reversed places in the row, r
# the first's
def gather.tile(n: Nat, +i: U32, +r: U32, +e: Nat, +top: U32, st: Array<Z> & Array<Z>) -> Array<Z> & Array<Z>:
  match n:
    case 0n:
      st
    case 1n+k:
      (src, dst) = st
      gather.tile(k, U32.add(i, 1), rev.after(e, r, top), e, top, take.b(Array.get(Z, src, i), dst, r))

# The same, four cells at a time: with i a multiple of 4 and r its place,
# the places of i + 1, i + 2 and i + 3 are r + S/2, r + S/4 and
# r + S/4 + S/2, and that of i + 4 comes after r counting from S/8 down.
def four.d(r: Array<Z> & Z, dst: Array<Z>, +j: U32) -> Array<Z> & Array<Z>:
  (src, z) = r
  (src, Array.set(Z, dst, j, z))

def four.c(r: Array<Z> & Z, dst: Array<Z>, +i: U32, +j: U32, +top: U32) -> Array<Z> & Array<Z>:
  (src, z) = r
  four.d(Array.get(Z, src, U32.add(i, 3)), Array.set(Z, dst, j, z), U32.add(j, top))

def four.b(r: Array<Z> & Z, dst: Array<Z>, +i: U32, +r0: U32, +top: U32) -> Array<Z> & Array<Z>:
  (src, z) = r
  four.c(Array.get(Z, src, U32.add(i, 2)), Array.set(Z, dst, U32.add(r0, top), z), i, U32.add(r0, U32.shr(top)), top)

def four.a(r: Array<Z> & Z, dst: Array<Z>, +i: U32, +r0: U32, +top: U32) -> Array<Z> & Array<Z>:
  (src, z) = r
  four.b(Array.get(Z, src, U32.add(i, 1)), Array.set(Z, dst, r0, z), i, r0, top)

# (n: the fours left; e2: the row's depth less 2; t4: S/8)
def gather.four(n: Nat, +i: U32, +r: U32, +e2: Nat, +top: U32, +t4: U32, st: Array<Z> & Array<Z>) -> Array<Z> & Array<Z>:
  match n:
    case 0n:
      st
    case 1n+k:
      (src, dst) = st
      gather.four(k, U32.add(i, 4), rev.after(e2, r, t4), e2, top, t4, four.a(Array.get(Z, src, i), dst, i, r, top))

# a tile of csz cells, by fours when it has four
def gather.any(small: Bool, +csz: U32, +r: U32, +e: Nat, +top: U32, st: Array<Z> & Array<Z>) -> Array<Z> & Array<Z>:
  match small:
    case True{}:
      gather.tile(U32.to_nat(csz), 0, r, e, top, st)
    case False{}:
      gather.four(U32.to_nat(U32.shr(U32.shr(csz))), 0, r, Nat.sub(e, 2n), top, U32.shr(U32.shr(top)), st)

# a row's tiles by chunk, csz cells each, into the row (rc: the chunk's
# index bit-reversed, the place of its first cell; kk: the chunks' depth)
def gather(ts: Tiles, +rc: U32, +kk: Nat, +ktop: U32, +csz: U32, +e: Nat, +top: U32, row: Array<Z>) -> Array<Z>:
  match ts:
    case End{}:
      row
    case Tile{a, rest}:
      gather(rest, rev.after(kk, rc, ktop), kk, ktop, csz, e, top, second(gather.any(U32.is_lt(csz, 4), csz, rc, e, top, (a, row))))

# Its cells to their bit-reversed places, then the passes with its table:
# the table's two halves as one array (low: the slots below S/2).
def row.run(ts: Tiles, low: Array<Z>, top: Array<Z>, +e: Nat, +sz: U32, +o: U32, +kk: Nat, +csz: U32) -> Array<Z>:
  both.cells(passes(e, sz, o, Both{ANode{low, top}, gather(ts, 0, kk, U32.shr(U32.from_nat(Nat.pow(2n, kk))), csz, e, U32.shr(sz), blank(e))}))

# a row: the first of gs, its table's halves and then its tiles
def row.job(gs: Groups, +e: Nat, +sz: U32, +o: U32, +kk: Nat, +csz: U32) -> Tiles:
  match gs:
    case Group{Tile{low, Tile{top, ts}}, rest}:
      Tile{row.run(ts, low, top, e, sz, o, kk, csz), End{}}
    case gs:
      End{}

# -- the rows into one array --

# o[4 i], o[4 i + 1], o[4 i + 2], o[4 i + 3] = a[i], b[i], c[i], d[i]
def zip.d(r: Array<Z> & Z, a: Array<Z>, b: Array<Z>, c: Array<Z>, o: Array<Z>, x: Z, y: Z, z: Z, +j: U32) -> Five:
  (d, w) = r
  Five{a, b, c, d, Array.set(Z, Array.set(Z, Array.set(Z, Array.set(Z, o, j, x), U32.add(j, 1), y), U32.add(j, 2), z), U32.add(j, 3), w)}

def zip.c(r: Array<Z> & Z, a: Array<Z>, b: Array<Z>, d: Array<Z>, o: Array<Z>, x: Z, y: Z, +i: U32, +j: U32) -> Five:
  (c, z) = r
  zip.d(Array.get(Z, d, i), a, b, c, o, x, y, z, j)

def zip.b(r: Array<Z> & Z, a: Array<Z>, c: Array<Z>, d: Array<Z>, o: Array<Z>, x: Z, +i: U32, +j: U32) -> Five:
  (b, y) = r
  zip.c(Array.get(Z, c, i), a, b, d, o, x, y, i, j)

def zip.a(r: Array<Z> & Z, b: Array<Z>, c: Array<Z>, d: Array<Z>, o: Array<Z>, +i: U32, +j: U32) -> Five:
  (a, x) = r
  zip.b(Array.get(Z, b, i), a, c, d, o, x, i, j)

def zip(n: Nat, +i: U32, st: Five) -> Five:
  match n st:
    case 0n st:
      st
    case 1n+k Five{a, b, c, d, o}:
      zip(k, U32.add(i, 1), zip.a(Array.get(Z, a, i), b, c, d, o, i, U32.shl(U32.shl(i))))

def five.o(st: Five) -> Array<Z>:
  Five{a, b, c, d, o} = st
  o

# four arrays of sz cells (2^e) as one, a cell of each in turn
def zipped(+e: Nat, +sz: U32, a: Array<Z>, b: Array<Z>, c: Array<Z>, d: Array<Z>) -> Array<Z>:
  five.o(zip(U32.to_nat(sz), 0, Five{a, b, c, d, blank(2n+e)}))

# Two halves' answers as one. A half of an odd number of levels answers
# two arrays, the two quarters of its rows; the quarters 0, 1, 2, 3 are
# the columns 0, 2, 1, 3 of the four, so the two halves' are one array, a
# cell of each quarter in that order (eq, szq: a quarter's depth and
# cells). A half of an even number answers one, and the two go on as two.
def merged(even: Bool, a: Tiles, b: Tiles, +eq: Nat, +szq: U32) -> Tiles:
  match even a b:
    case True{} Tile{a0, Tile{a1, End{}}} Tile{b0, Tile{b1, End{}}}:
      Tile{zipped(eq, szq, a0, b0, a1, b1), End{}}
    case False{} a b:
      tiles.join(a, b)
    case even a b:
      End{}

# 2^d rows side by side, two halves at a time (r: the halves), each on
# its own stages; then into one array, four at a time
def rows.run(d: Nat, r: Groups & Groups, +e: Nat, +sz: U32, +o: U32, +kk: Nat, +csz: U32) -> Tiles:
  match d:
    case 0n:
      (x, y) = r
      row.job(x, e, sz, o, kk, csz)
    case 1n++p:
      (x, y) = r
      a b = rows.run(p, groups.cut(half.of(p), x), e, sz, o, kk, csz) rows.run(p, groups.cut(half.of(p), y), e, sz, o, kk, csz)
      merged(U32.is_eq(odd(p), 1), a, b, Nat.sub(Nat.add(e, p), 1n), U32.mul(sz, U32.from_nat(half.of(p))))

# -- from chunks to rows --

def heads.on(a: Array<Z>, r: Tiles, x: Tiles & Groups) -> Tiles & Groups:
  (h, g) = x
  (Tile{a, h}, Group{r, g})

# the first tile of every chunk, and the chunks without it
def heads(gs: Groups) -> Tiles & Groups:
  match gs:
    case Group{Tile{a, r}, rest}:
      heads.on(a, r, heads(rest))
    case gs:
      (End{}, Over{})

# the n rows, each its table's halves and then its tiles by chunk (r: the
# row's tiles, and the chunks without them)
def jobs(n: Nat, low: Tiles, top: Tiles, r: Tiles & Groups) -> Groups:
  match n low top:
    case 1n+k Tile{l, ls} Tile{t, ts}:
      (h, g) = r
      Group{Tile{l, Tile{t, h}}, jobs(k, ls, ts, heads(g))}
    case n low top:
      Over{}

def only.array(ts: Tiles) -> Array<Z>:
  match ts:
    case Tile{a, rest}:
      a
    case End{}:
      blank(0n)

# -- a transform by its split --

def tiled.done(tb: Tiles & Tiles, gs: Groups, +c: Nat, +rows: Nat, +e: Nat, +sz: U32, +o: U32, +kk: Nat, +csz: U32) -> Array<Z>:
  (low, top) = tb
  only.array(rows.run(c, groups.cut(half.of(c), jobs(rows, low, top, heads(gs))), e, sz, o, kk, csz))

# The transform in 4^h rows of 2^kk chunks (a row of two cells at least,
# a chunk of one): the terms of s in their order, or the products of its
# terms. The tables' two halves beside the terms into tiles and the
# chunks' passes; then the rows.
def tiled.go(+p: Plan, +h: Nat, +kk: Nat, +factors: Bool, s: Source) -> Array<Z>:
  +c = Nat.add(h, h)
  +e = Nat.sub(depth(p), c)
  +sz = size(below(c, p))
  +csz = size(below(Nat.add(c, kk), p))
  +rows = Nat.pow(4n, h)
  +hs = U32.shr(sz)
  +q = below(e, p)
  +ks = threes(h, 0n, firsts.of(size(q), roots(q)))
  tb gs = tables.two(p, c, rows, hs, Nat.sub(e, 1n), U32.shr(U32.shr(size(p))), U32.sub(U32.shr(size(p)), hs)) chunks.run(kk, groups.cut(half.of(kk), only.groups(groups.of(Nat.pow(2n, kk), factors, (s, Over{}), U32.sub(sz, csz), rows, U32.sub(size(p), sz), sz, Nat.sub(e, kk), csz))), h, csz, ks)
  tiled.done(tb, gs, c, rows, e, sz, odd(e), kk, csz)

# the transform of the terms in zs (2^depth cells, the term i at i)
def natural(s: Split, +p: Plan, zs: Array<Z>) -> Cells:
  match s:
    case Whole{}:
      staged(p, Cells{True{}, permute(U32.to_nat(size(p)), 0, 0, depth(p), U32.shr(size(p)), size(p), zs)})
    case Tiled{h, k}:
      Cells{True{}, tiled.go(p, h, k, False{}, Source{zs, blank(0n)})}

def natural.ok(s: Split, +p: Plan, c: Cells) -> Cells:
  match c:
    case Cells{True{}, zs}:
      natural(s, p, zs)
    case Cells{False{}, zs}:
      Cells{False{}, zs}

# the transform of the products x[i] y[i] of two answers' terms
def multiplied(s: Split, +p: Plan, x: Cells, y: Cells) -> Cells:
  match s x y:
    case Whole{} x y:
      staged(p, spectral(depth(p), size(p), x, y))
    case Tiled{h, k} Cells{True{}, a} Cells{True{}, b}:
      Cells{True{}, tiled.go(p, h, k, True{}, Source{a, b})}
    case s Cells{u, a} Cells{v, b}:
      Cells{False{}, a}

# the transform of a list's terms
def transform.by(s: Split, +p: Plan, xs: List<&2, Z>) -> Cells:
  match s:
    case Whole{}:
      staged(p, cells(p, xs))
    case Tiled{h, k}:
      natural.ok(Tiled{h, k}, p, filled(p, xs))

# the transform of xs, in its cells
def transform(+p: Plan, xs: List<&2, Z>) -> Cells:
  transform.by(split.of(depth(p)), p, xs)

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


# ---- convolution ----

# Circular convolution times N. Callers can keep a spectrum from run
# and use product / flatten / inverse directly for repeated use.
def convolve(+forward: Plan, +backward: Plan, xs: List<&2, Z>, ys: List<&2, Z>) -> Maybe<&2, List<&2, Z>>:
  a b = transform(forward, xs) transform(forward, ys)
  listed(size(forward), multiplied(split.of(depth(backward)), backward, a, b))

# ---- a caller's cells ----

# For a caller that makes its terms one by one and reads the answer's one
# by one: blank(d) is 2^d cells of zeros to write the terms in, the term i
# at cell i (Array.set(Z, zs, i, z)); the Cells these answer hold the
# answer's term k at cell k (Array.get(Z, zs, k)), ok false when the array
# given was not of the plan's 2^d cells (the cells then are not the
# answer). The numbers are apply's and convolve's on the lists of the same
# terms.

def turned(fits: Bool, s: Split, +p: Plan, zs: Array<Z>) -> Cells:
  match fits:
    case True{}:
      natural(s, p, zs)
    case False{}:
      Cells{False{}, zs}

def sized(s: Split, +p: Plan, r: Array<Z> & U32) -> Cells:
  (zs, n) = r
  turned(U32.is_eq(n, size(p)), s, p, zs)

# the transform of the terms in zs (apply's numbers)
def apply.cells(+p: Plan, zs: Array<Z>) -> Cells:
  sized(split.of(depth(p)), p, Array.size(Z, zs))

# the transform by p of the products x[i] y[i] of two answers' terms
# (inverse(p, the products' list)'s numbers)
def apply.product(+p: Plan, x: Cells, y: Cells) -> Cells:
  multiplied(split.of(depth(p)), p, x, y)

# an answer's terms as run's tree, for a caller that reads them out of
# order or from many places at once (run's numbers; Invalid when ok is
# false)
def bins(+p: Plan, c: Cells) -> Bins:
  tree(depth(p), size(p), c)

# convolve's numbers
def convolve.cells(+forward: Plan, +backward: Plan, xs: Array<Z>, ys: Array<Z>) -> Cells:
  a b = apply.cells(forward, xs) apply.cells(forward, ys)
  apply.product(backward, a, b)

# apply.cells and apply.product worked as s says, whatever the size (in
# one array when a row would have no cell): the same numbers; for a test,
# or a caller that knows its threads
def apply.cells.by(s: Split, +p: Plan, zs: Array<Z>) -> Cells:
  sized(split.fit(s, depth(p)), p, Array.size(Z, zs))

def apply.product.by(s: Split, +p: Plan, x: Cells, y: Cells) -> Cells:
  multiplied(split.fit(s, depth(p)), p, x, y)
