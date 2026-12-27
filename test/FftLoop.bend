import Base
import ../Fft.bend as F
import ../../bend-collections/src/math/f64.bend as D

# K transforms of 2^d cells in place, on the same cells, all zero (a value
# would grow to NaN: only the time is of interest): the roots made and the
# stages run each time, no list in or out.
#   fft-loop DEPTH [K]     K: 2^(22 - DEPTH) when not given, which is
#                          2^21 DEPTH butterflies in all

def zs(n: Nat) -> List<&2, F.Z>:
  match n:
    case 0n:
      []
    case 1n+p:
      F.zero() <> zs(p)

def tau() -> D.F64:
  D.of_bits(1075388923, 1413754140)

def loop(k: Nat, +p: F.Plan, c: F.Cells) -> F.Cells:
  match k:
    case 0n:
      c
    case 1n+q:
      loop(q, p, F.staged(p, c))

def snd(r: Array<F.Z> & F.Z) -> U32:
  (a, F.Z{x, y}) = r
  D.word_hi(x)

def word(c: F.Cells) -> U32:
  match c:
    case F.Cells{ok, zs}:
      snd(Array.get(F.Z, zs, 1))

def run(+d: U32, +k: U32) -> U32:
  +p = F.plan(U32.to_nat(d), tau())
  word(loop(U32.to_nat(k), p, F.cells(p, zs(U32.to_nat(F.size(p))))))

def args2(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> args2(t)

def arg(+args: List<&2, String>, n: Nat) -> Maybe<&2, U32>:
  U32.read(Maybe.default(&2, String, List.get(&2, String, args, n), ""))

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    +d : U32 = Maybe.default(&2, U32, arg(a, 1n), 12)
    +k : U32 = Maybe.default(&2, U32, arg(a, 2n), U32.shln(1, U32.to_nat(U32.sub(22, d))))
    IO.print(U32.show(d) ++ " " ++ U32.show(k) ++ " " ++ U32.show(run(d, k)))
