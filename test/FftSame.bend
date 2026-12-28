import Base
import ../Fft.bend as F
import ./FftOld.bend as O
import ../../bend-collections/src/math/f64.bend as D

# Fft.bend against the list and tree transform it replaced (FftOld.bend),
# bit for bit: apply both ways, run then flatten, convolve, at depths 0 to
# 14 on drawn doubles (signs, 64 binades) and on doubles half of which are
# zeros of either sign, and the wrong lengths (an odd
# depth has the pass of one stage before its passes of two, an even one
# has not); then the same for a caller's cells, against the old lists,
# these also tiled (4, 16 and 64 rows) whatever the depth; and terms that
# are all zeros of drawn signs, at every depth.

def next(+s: U32) -> U32:
  U32.add(U32.mul(s, 1664525), 1013904223)

def draw(+s: U32) -> D.F64:
  +a = next(s)
  +b = next(a)
  +c = next(b)
  D.of_bits(U32.add(U32.and(a, 2148532223), U32.mul(U32.add(992, U32.and(U32.div(c, 65536), 63)), 1048576)), b)

def zs(n: Nat, +s: U32) -> List<&2, F.Z>:
  match n:
    case 0n:
      []
    case 1n+p:
      F.Z{draw(s), draw(U32.add(s, 77))} <> zs(p, next(next(next(next(s)))))

# A part that is +0 one time in four and -0 one in four (the top two bits
# after s), else drawn: a signal's padding and a real signal's imaginary
# parts are zeros, and a zero's sign tells w = (1, +0) from (1, -0), and
# x - 0 y from x.
def part(+s: U32) -> D.F64:
  +k = U32.div(next(s), 1073741824)
  Bool.pick(D.F64, U32.is_lt(k, 2), D.zero(U32.is_eq(k, 1)), draw(s))

def zs.holes(n: Nat, +s: U32) -> List<&2, F.Z>:
  match n:
    case 0n:
      []
    case 1n+p:
      F.Z{part(s), part(U32.add(s, 77))} <> zs.holes(p, next(next(next(next(s)))))

def old(xs: List<&2, F.Z>) -> List<&2, O.Z>:
  match xs:
    case Nil{}:
      []
    case Con{F.Z{a, b}, t}:
      O.Z{a, b} <> old(t)

def bits(+x: D.F64, +y: D.F64) -> Bool:
  Bool.and(U32.is_eq(D.word_hi(x), D.word_hi(y)), U32.is_eq(D.word_lo(x), D.word_lo(y)))

def eq(a: List<&2, F.Z>, b: List<&2, O.Z>) -> Bool:
  match a b:
    case Nil{} Nil{}:
      True{}
    case Con{F.Z{+x, +y}, xs} Con{O.Z{+u, +v}, ys}:
      Bool.and(Bool.and(bits(x, u), bits(y, v)), eq(xs, ys))
    case _ _:
      False{}

def same(a: Maybe<&2, List<&2, F.Z>>, b: Maybe<&2, List<&2, O.Z>>) -> Bool:
  match a b:
    case None{} None{}:
      True{}
    case Some{xs} Some{ys}:
      eq(xs, ys)
    case _ _:
      False{}

def tau() -> D.F64:
  D.of_bits(1075388923, 1413754140)

def on(+d: Nat, +xs: List<&2, F.Z>, +ys: List<&2, F.Z>) -> Bool:
  +f = F.plan(d, tau())
  +b = F.plan(d, D.neg(tau()))
  +g = O.plan(d, tau())
  +c = O.plan(d, D.neg(tau()))
  r1 = same(F.apply(f, xs), O.apply(g, old(xs)))
  r2 = same(F.apply(b, ys), O.apply(c, old(ys)))
  r3 = same(F.flatten(F.run(f, ys), Some{[]}), O.flatten(O.run(g, old(ys)), Some{[]}))
  r4 = same(F.convolve(f, b, xs, ys), O.convolve(g, c, old(xs), old(ys)))
  r5 = same(F.inverse(b, F.flatten(F.product(F.run(f, xs), F.run(f, ys)), Some{[]})), O.inverse(c, O.flatten(O.product(O.run(g, old(xs)), O.run(g, old(ys))), Some{[]})))
  Bool.and(Bool.and(Bool.and(r1, r2), Bool.and(r3, r4)), r5)

# on drawn terms and on terms with zeros of both signs
def at(+d: Nat, +n: Nat, +s: U32) -> Bool:
  a b = on(d, zs(n, s), zs(n, U32.add(s, 12345))) on(d, zs.holes(n, U32.add(s, 31)), zs.holes(n, U32.add(s, 12376)))
  Bool.and(a, b)

def none(a: Maybe<&2, List<&2, F.Z>>) -> Bool:
  match a:
    case None{}:
      True{}
    case Some{xs}:
      False{}

def wrong(+d: Nat, +n: Nat) -> Bool:
  +f = F.plan(d, tau())
  +b = F.plan(d, D.neg(tau()))
  Bool.and(none(F.apply(f, zs(n, 5))), Bool.and(none(F.convolve(f, b, zs(n, 6), zs(n, 7))), none(F.flatten(F.run(f, zs(n, 8)), Some{[]}))))

def depths(d: Nat, +s: U32) -> Bool:
  match d:
    case 0n:
      at(0n, 1n, s)
    case 1n++p:
      +n = Nat.pow(2n, 1n+p)
      Bool.and(Bool.and(at(1n+p, n, s), at(1n+p, n, U32.add(s, 99))), Bool.and(Bool.and(wrong(1n+p, Nat.sub(n, 1n)), wrong(1n+p, Nat.add(n, 1n))), Bool.and(wrong(1n+p, 0n), depths(p, next(s)))))

# ---- a caller's cells (apply.cells, convolve.cells, apply.product, filled, bins) ----

# the terms of xs in the cells from i on
def arr.go(xs: List<&2, F.Z>, +i: U32, zs: Array<F.Z>) -> Array<F.Z>:
  match xs:
    case Nil{}:
      zs
    case Con{z, t}:
      arr.go(t, U32.add(i, 1), Array.set(F.Z, zs, i, z))

def arr(+d: Nat, xs: List<&2, F.Z>) -> Array<F.Z>:
  arr.go(xs, 0, F.blank(d))

# the cells from i on against the old terms (n: the cells left; the cell i
# in hand)
def eq.cells(n: Nat, b: List<&2, O.Z>, +i: U32, r: Array<F.Z> & F.Z) -> Bool:
  match n b:
    case 0n Nil{}:
      True{}
    case 1n+p Con{O.Z{+u, +v}, ys}:
      (zs, F.Z{+x, +y}) = r
      Bool.and(Bool.and(bits(x, u), bits(y, v)), eq.cells(p, ys, U32.add(i, 1), Array.get(F.Z, zs, U32.add(i, 1))))
    case _ _:
      False{}

def same.cells(+n: Nat, a: F.Cells, b: Maybe<&2, List<&2, O.Z>>) -> Bool:
  match a b:
    case F.Cells{True{}, zs} Some{ys}:
      eq.cells(n, ys, 0, Array.get(F.Z, zs, 0))
    case F.Cells{False{}, zs} None{}:
      True{}
    case _ _:
      False{}

def old.mul(xs: List<&2, O.Z>, ys: List<&2, O.Z>) -> List<&2, O.Z>:
  match xs ys:
    case Con{x, xt} Con{y, yt}:
      O.mul(x, y) <> old.mul(xt, yt)
    case _ _:
      []

def old.times(xs: List<&2, O.Z>, ys: Maybe<&2, List<&2, O.Z>>) -> Maybe<&2, List<&2, O.Z>>:
  match ys:
    case None{}:
      None{}
    case Some{zs}:
      Some{old.mul(xs, zs)}

# tiled, whatever the depth: 4, 16 and 64 rows, in 1 chunk to as many as
# a row has cells (from 4096 cells on the calls above are tiled too, by
# Fft's own choice)
def rows(+d: Nat, +n: Nat, +xs: List<&2, F.Z>, +ys: List<&2, F.Z>) -> Bool:
  +f = F.plan(d, tau())
  +b = F.plan(d, D.neg(tau()))
  +g = O.plan(d, tau())
  +c = O.plan(d, D.neg(tau()))
  r1 = same.cells(n, F.apply.cells.by(F.Tiled{1n, 0n}, f, arr(d, xs)), O.apply(g, old(xs)))
  r2 = same.cells(n, F.apply.cells.by(F.Tiled{2n, 0n}, b, arr(d, ys)), O.apply(c, old(ys)))
  r3 = same.cells(n, F.apply.product.by(F.Tiled{1n, 1n}, b, F.apply.cells.by(F.Tiled{2n, 2n}, f, arr(d, xs)), F.apply.cells.by(F.Tiled{1n, 3n}, f, arr(d, ys))), O.inverse(c, O.flatten(O.product(O.run(g, old(xs)), O.run(g, old(ys))), Some{[]})))
  r4 = same.cells(n, F.apply.product.by(F.Tiled{2n, 4n}, f, F.filled(f, xs), F.apply.cells.by(F.Tiled{3n, 1n}, b, arr(d, ys))), O.inverse(g, old.times(old(xs), O.apply(c, old(ys)))))
  r5 = same.cells(n, F.apply.cells.by(F.Tiled{3n, 2n}, f, arr(d, xs)), O.apply(g, old(xs)))
  r6 = same.cells(n, F.apply.cells.by(F.Tiled{2n, 20n}, b, arr(d, ys)), O.apply(c, old(ys)))
  r7 = same.cells(n, F.apply.cells.by(F.Tiled{1n, 20n}, f, arr(d, ys)), O.apply(g, old(ys)))
  r8 = same.cells(n, F.apply.product.by(F.Tiled{3n, 0n}, b, F.apply.cells.by(F.Tiled{0n, 3n}, f, arr(d, xs)), F.apply.cells.by(F.Tiled{3n, 20n}, f, arr(d, ys))), O.inverse(c, O.flatten(O.product(O.run(g, old(xs)), O.run(g, old(ys))), Some{[]})))
  Bool.and(Bool.and(Bool.and(r1, r2), Bool.and(r3, r4)), Bool.and(Bool.and(r5, r6), Bool.and(r7, r8)))

def on.cells(+d: Nat, +n: Nat, +xs: List<&2, F.Z>, +ys: List<&2, F.Z>) -> Bool:
  +f = F.plan(d, tau())
  +b = F.plan(d, D.neg(tau()))
  +g = O.plan(d, tau())
  +c = O.plan(d, D.neg(tau()))
  r1 = same.cells(n, F.apply.cells(f, arr(d, xs)), O.apply(g, old(xs)))
  r2 = same.cells(n, F.apply.cells(b, arr(d, ys)), O.apply(c, old(ys)))
  r3 = same.cells(n, F.convolve.cells(f, b, arr(d, xs), arr(d, ys)), O.convolve(g, c, old(xs), old(ys)))
  r4 = same.cells(n, F.apply.product(b, F.apply.cells(f, arr(d, xs)), F.apply.cells(f, arr(d, ys))), O.inverse(c, O.flatten(O.product(O.run(g, old(xs)), O.run(g, old(ys))), Some{[]})))
  r5 = same.cells(n, F.apply.product(f, F.filled(f, xs), F.apply.cells(b, arr(d, ys))), O.inverse(g, old.times(old(xs), O.apply(c, old(ys)))))
  r6 = same(F.flatten(F.bins(b, F.convolve.cells(f, b, arr(d, xs), arr(d, ys))), Some{[]}), O.flatten(O.run(c, Maybe.default(&2, List<&2, O.Z>, O.flatten(O.product(O.run(g, old(xs)), O.run(g, old(ys))), Some{[]}), [])), Some{[]}))
  Bool.and(Bool.and(Bool.and(r1, r2), Bool.and(r3, r4)), Bool.and(Bool.and(r5, r6), rows(d, n, xs, ys)))

def at.cells(+d: Nat, +n: Nat, +s: U32) -> Bool:
  a b = on.cells(d, n, zs(n, s), zs(n, U32.add(s, 4321))) on.cells(d, n, zs.holes(n, U32.add(s, 31)), zs.holes(n, U32.add(s, 4352)))
  Bool.and(a, b)

def refused(a: F.Cells) -> Bool:
  match a:
    case F.Cells{True{}, zs}:
      False{}
    case F.Cells{False{}, zs}:
      True{}

# an array of 2^e cells where the plan's are 2^d, a list of n terms
def wrong.cells(+d: Nat, +e: Nat, +n: Nat) -> Bool:
  +f = F.plan(d, tau())
  +b = F.plan(d, D.neg(tau()))
  r1 = refused(F.apply.cells(f, F.blank(e)))
  r2 = Bool.and(refused(F.convolve.cells(f, b, F.blank(e), F.blank(d))), refused(F.convolve.cells(f, b, F.blank(d), F.blank(e))))
  r3 = Bool.and(refused(F.filled(f, zs(n, 9))), refused(F.apply.product(b, F.filled(f, zs(n, 10)), F.apply.cells(f, F.blank(d)))))
  r4 = refused(F.apply.product(b, F.apply.cells(f, F.blank(d)), F.apply.cells(f, F.blank(e))))
  r5 = none(F.flatten(F.bins(f, F.apply.cells(f, F.blank(e))), Some{[]}))
  r6 = Bool.and(refused(F.apply.cells.by(F.Tiled{1n, 1n}, f, F.blank(e))), refused(F.apply.cells.by(F.Tiled{2n, 2n}, f, F.blank(e))))
  r7 = Bool.and(refused(F.apply.product.by(F.Tiled{1n, 1n}, b, F.filled(f, zs(n, 11)), F.apply.cells(f, F.blank(d)))), refused(F.apply.product.by(F.Tiled{2n, 2n}, b, F.apply.cells(f, F.blank(d)), F.apply.cells(f, F.blank(e)))))
  Bool.and(Bool.and(r1, r2), Bool.and(Bool.and(r3, r4), Bool.and(r5, Bool.and(r6, r7))))

def depths.cells(d: Nat, +s: U32) -> Bool:
  match d:
    case 0n:
      Bool.and(at.cells(0n, 1n, s), wrong.cells(0n, 1n, 2n))
    case 1n++p:
      +n = Nat.pow(2n, 1n+p)
      Bool.and(Bool.and(at.cells(1n+p, n, s), at.cells(1n+p, n, U32.add(s, 99))), Bool.and(Bool.and(wrong.cells(1n+p, p, Nat.sub(n, 1n)), wrong.cells(1n+p, 2n+p, Nat.add(n, 1n))), depths.cells(p, next(s))))

# ---- zeros at the small depths ----

# A zero's sign reaches an answer only where every term met on the way is
# a zero, so where the terms are few: k more draws of terms with zeros at
# a depth, lists and cells.
def more(k: Nat, +d: Nat, +n: Nat, +s: U32) -> Bool:
  match k:
    case 0n:
      True{}
    case 1n+p:
      a b = on(d, zs.holes(n, s), zs.holes(n, U32.add(s, 555))) on.cells(d, n, zs.holes(n, U32.add(s, 7)), zs.holes(n, U32.add(s, 562)))
      Bool.and(Bool.and(a, b), more(p, d, n, next(s)))

# the depths 0 to d, 60 draws each
def small(d: Nat, +s: U32) -> Bool:
  match d:
    case 0n:
      more(60n, 0n, 1n, s)
    case 1n++p:
      a b = more(60n, 1n+p, Nat.pow(2n, 1n+p), s) small(p, next(next(s)))
      Bool.and(a, b)

# ---- nothing but zeros ----

# Where every term is a zero, every number on the way is one, and an
# answer's signs are what the signs of the zeros in the roots and the
# order of each sum made them: at every depth, lists and cells. A sum of
# zeros is -0 only when both are, and a +0 hides what came before it, so
# drawn signs tell little (they did not tell a stage's first root (1, -0)
# from (1, +0) in a row's table); the signs here go by the index: the
# real part -0 where the index has none of a's bits, the imaginary part
# -0 where it has all of b's (a = 0: every real part; b = 1: every other
# imaginary part, which does tell it).
def zs.signs(n: Nat, +i: U32, +a: U32, +b: U32) -> List<&2, F.Z>:
  match n:
    case 0n:
      []
    case 1n+p:
      F.Z{D.zero(U32.is_zero(U32.and(i, a))), D.zero(U32.is_eq(U32.and(i, b), b))} <> zs.signs(p, U32.add(i, 1), a, b)

# (s: the other list's masks are drawn)
def nothing.at(+d: Nat, +n: Nat, +a: U32, +b: U32, +s: U32) -> Bool:
  x y = on(d, zs.signs(n, 0, a, b), zs.signs(n, 0, U32.div(next(s), 65536), U32.div(next(next(s)), 65536))) on.cells(d, n, zs.signs(n, 0, a, b), zs.signs(n, 0, U32.div(next(s), 65536), U32.div(next(next(s)), 65536)))
  Bool.and(x, y)

# the depths 0 to d
def nothing(d: Nat, +s: U32) -> Bool:
  match d:
    case 0n:
      Bool.and(nothing.at(0n, 1n, 0, 1, s), nothing.at(0n, 1n, 1, 0, next(s)))
    case 1n++p:
      +n = Nat.pow(2n, 1n+p)
      x y = nothing.at(1n+p, n, 0, 1, s) nothing.at(1n+p, n, U32.div(next(s), 65536), 2, U32.add(s, 99))
      Bool.and(Bool.and(x, y), nothing(p, next(next(s))))

def word(ok: Bool, name: String) -> String:
  match ok:
    case True{}:
      ""
    case False{}:
      " [" ++ name ++ "]"

def said(all: Bool, failed: String) -> IO(Unit):
  match all:
    case True{}:
      IO.print("Fft: the old transform's bits at depths 0 to 14 (apply, run, convolve, product; a caller's cells: apply.cells, convolve.cells, apply.product, filled, bins; tiled in 4, 16 and 64 rows), zeros of either sign, terms all zeros, wrong lengths and sizes refused")
    case False{}:
      IO.die(Unit, 1, "Fft differs from FftOld:" ++ failed)

# (the four parts are independent: side by side)
def main() -> IO(Unit):
  +lists = depths(14n, 2026)
  +cells = depths.cells(14n, 4052)
  +zeros = small(6n, 777)
  +nulls = nothing(14n, 31337)
  said(Bool.and(Bool.and(lists, cells), Bool.and(zeros, nulls)), word(lists, "lists") ++ word(cells, "a caller's cells") ++ word(zeros, "zeros at the small depths") ++ word(nulls, "terms all zeros"))
