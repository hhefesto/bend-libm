import Base
import ../Fft.bend as F
import ./FftOld.bend as O
import ../../bend-collections/src/math/f64.bend as D

# Fft.bend against the list and tree transform it replaced (FftOld.bend),
# bit for bit: apply both ways, run then flatten, convolve, at depths 0 to
# 14 on drawn doubles (signs, 64 binades), and the wrong lengths (from depth
# 12 a transform goes chunk by chunk: three stages over eight chunks at 14).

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

def at(+d: Nat, +n: Nat, +s: U32) -> Bool:
  +xs = zs(n, s)
  +ys = zs(n, U32.add(s, 12345))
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

def main() -> IO(Unit):
  Bool.pick(IO(Unit), depths(14n, 2026), IO.print("Fft: the old transform's bits at depths 0 to 14 (apply, run, convolve, product), wrong lengths refused"), IO.die(Unit, 1, "Fft differs from FftOld"))
