import Base
import ../Fft.bend as F
import ../../bend-collections/src/math/f64.bend as D

# K transforms of 2^d cells one after the other, on the same cells, all
# zero (a value would grow to NaN: only the time is of interest), no list
# in or out.
#   fft-loop DEPTH [K [MODE [H KK]]] [+RTS --threads N]
#   K: 2^(22 - DEPTH) when 0 or not given: 2^21 DEPTH butterflies in all
#   MODE 0: the stages in place (the cells taken as bit-reversed), the roots
#           made each time
#        1: apply.cells, worked as Fft chooses by the size
#        2: apply.cells.by in one array
#        3: apply.cells.by in 4^H rows of 2^KK chunks
#        5: convolve.cells (three transforms and the products a turn)
#        6: apply.product, as Fft chooses
#        7: apply.product.by in 4^H rows of 2^KK chunks (H 0: one array)

def tau() -> D.F64:
  D.of_bits(1075388923, 1413754140)

def cells.of(c: F.Cells) -> Array<F.Z>:
  match c:
    case F.Cells{ok, zs}:
      zs

def once(+mode: U32, +d: Nat, +p: F.Plan, +b: F.Plan, +s: F.Split, zs: Array<F.Z>) -> Array<F.Z>:
  match mode:
    case 0:
      cells.of(F.staged(p, F.Cells{True{}, zs}))
    case 1:
      cells.of(F.apply.cells(p, zs))
    case 2:
      cells.of(F.apply.cells.by(F.Whole{}, p, zs))
    case 5:
      cells.of(F.convolve.cells(p, b, zs, F.blank(d)))
    case 6:
      cells.of(F.apply.product(p, F.Cells{True{}, zs}, F.Cells{True{}, F.blank(d)}))
    case 7:
      cells.of(F.apply.product.by(s, p, F.Cells{True{}, zs}, F.Cells{True{}, F.blank(d)}))
    case _:
      cells.of(F.apply.cells.by(s, p, zs))

def loop(k: Nat, +mode: U32, +d: Nat, +p: F.Plan, +b: F.Plan, +s: F.Split, zs: Array<F.Z>) -> Array<F.Z>:
  match k:
    case 0n:
      zs
    case 1n+q:
      loop(q, mode, d, p, b, s, once(mode, d, p, b, s, zs))

def snd(r: Array<F.Z> & F.Z) -> U32:
  (a, F.Z{x, y}) = r
  D.word_hi(x)

def run(+d: Nat, +k: U32, +mode: U32, +s: F.Split) -> U32:
  snd(Array.get(F.Z, loop(U32.to_nat(k), mode, d, F.plan(d, tau()), F.plan(d, D.neg(tau())), s, F.blank(d)), 1))

def args2(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> args2(t)

def arg(+args: List<&2, String>, n: Nat) -> U32:
  Maybe.default(&2, U32, U32.read(Maybe.default(&2, String, List.get(&2, String, args, n), "")), 0)

def turns(+k: U32, +d: U32) -> U32:
  Bool.pick(U32, U32.is_eq(k, 0), U32.shln(1, U32.to_nat(U32.sub(22, d))), k)

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    +d : U32 = Bool.pick(U32, U32.is_eq(arg(a, 1n), 0), 12, arg(a, 1n))
    +k : U32 = turns(arg(a, 2n), d)
    +m : U32 = arg(a, 3n)
    IO.print(U32.show(d) ++ " " ++ U32.show(k) ++ " " ++ U32.show(m) ++ " " ++ U32.show(run(U32.to_nat(d), k, m, F.Tiled{U32.to_nat(arg(a, 4n)), U32.to_nat(arg(a, 5n))})))
