import Base
import ../Fft.bend as F
import ../../bend-collections/src/math/f64.bend as D

# K transforms of 2^d cells in place, on the same cells, all zero (a value
# would grow to NaN: only the time is of interest)

def zs(n: Nat, +s: U32) -> List<&2, F.Z>:
  match n:
    case 0n:
      []
    case 1n+p:
      F.Z{D.zero(False{}), D.zero(False{})} <> zs(p, s)

def tau() -> D.F64:
  D.of_bits(1075388923, 1413754140)

def loop(k: Nat, +p: F.Plan, c: F.Cells) -> F.Cells:
  match k:
    case 0n:
      c
    case 1n+q:
      loop(q, p, F.staged(p, c))

def snd(r: Array<U32> & U32) -> U32:
  (a, x) = r
  x

def word(c: F.Cells) -> U32:
  match c:
    case F.Cells{ok, a, b, cc, e}:
      snd(a[1])

def run(+d: U32, +k: U32) -> U32:
  +p = F.plan(U32.to_nat(d), tau())
  word(loop(U32.to_nat(k), p, F.cells(p, zs(U32.to_nat(F.size(p)), 1))))

def args2(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> args2(t)

# the arguments' count n (the program's name is one) picks the depth,
# 6 + n; 2^(22 - depth) transforms: 2^21 depth butterflies in all
def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +d : U32 = U32.add(6, U32.from_nat(List.length(&1, String, args)))
    IO.print(U32.show(d) ++ " " ++ U32.show(run(d, U32.shln(1, U32.to_nat(U32.sub(22, d))))))
