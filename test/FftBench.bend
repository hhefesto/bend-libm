import Base
import ../Fft.bend as F
import ./FftOld.bend as O
import ../../bend-collections/src/math/f64.bend as D

# 200 convolutions of 4096 terms (plans made each time, as the callers do):
# one argument, Fft.bend; none, the list and tree transform (FftOld); two, only the terms drawn.

def next(+s: U32) -> U32:
  U32.add(U32.mul(s, 1664525), 1013904223)

def draw(+s: U32) -> D.F64:
  +a = next(s)
  +b = next(a)
  D.of_bits(U32.add(U32.and(a, 2148532223), 1072693248), b)

def zs(n: Nat, +s: U32) -> List<&2, F.Z>:
  match n:
    case 0n:
      []
    case 1n+p:
      F.Z{draw(s), draw(U32.add(s, 77))} <> zs(p, next(next(next(s))))

def old(xs: List<&2, F.Z>) -> List<&2, O.Z>:
  match xs:
    case Nil{}:
      []
    case Con{F.Z{a, b}, t}:
      O.Z{a, b} <> old(t)

def tau() -> D.F64:
  D.of_bits(1075388923, 1413754140)

def first(a: Maybe<&2, List<&2, F.Z>>) -> U32:
  match a:
    case Some{Con{F.Z{+x, y}, t}}:
      D.word_lo(x)
    case _:
      0

def firsto(a: Maybe<&2, List<&2, O.Z>>) -> U32:
  match a:
    case Some{Con{O.Z{+x, y}, t}}:
      D.word_lo(x)
    case _:
      0

def new.go(r: Nat, +s: U32, +acc: U32) -> U32:
  match r:
    case 0n:
      acc
    case 1n+p:
      new.go(p, next(s), U32.add(acc, first(F.convolve(F.plan(12n, tau()), F.plan(12n, D.neg(tau())), zs(4096n, s), zs(4096n, U32.add(s, 5))))))

def old.go(r: Nat, +s: U32, +acc: U32) -> U32:
  match r:
    case 0n:
      acc
    case 1n+p:
      old.go(p, next(s), U32.add(acc, firsto(O.convolve(O.plan(12n, tau()), O.plan(12n, D.neg(tau())), old(zs(4096n, s)), old(zs(4096n, U32.add(s, 5)))))))

def gen.go(r: Nat, +s: U32, +acc: U32) -> U32:
  match r:
    case 0n:
      acc
    case 1n+p:
      gen.go(p, next(s), U32.add(acc, U32.add(first(Some{zs(4096n, s)}), first(Some{zs(4096n, U32.add(s, 5))}))))

def pick(n: Nat) -> U32:
  match n:
    case 1n:
      old.go(200n, 1, 0)
    case 2n:
      new.go(200n, 1, 0)
    case _:
      gen.go(200n, 1, 0)

def main() -> IO(Unit):
  do IO<Unit>:
    as : List<String> <- IO.args()
    IO.print(U32.show(pick(List.length(&1, String, as))))
