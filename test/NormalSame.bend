import Base
import ../Linear.bend as L
import ../../bend-collections/src/math/f64.bend as D

# Linear.normal_kernel (four sums a pass, on the columns as flat arrays;
# normal_kernel_lists, the same on the lists, is held to it too) against
# normal_kernel_tree (each entry its own sum), bit for bit: 0 to 11
# columns of 37 drawn doubles, and columns, y and w of unequal lengths.

def next(+s: U32) -> U32:
  U32.add(U32.mul(s, 1664525), 1013904223)

def draw(+s: U32) -> D.F64:
  +a = next(s)
  +b = next(a)
  +c = next(b)
  D.of_bits(U32.add(U32.and(a, 2148532223), U32.mul(U32.add(1008, U32.and(U32.div(c, 65536), 31)), 1048576)), b)

def col(n: Nat, +s: U32) -> List<&2, D.F64>:
  match n:
    case 0n:
      []
    case 1n+p:
      draw(s) <> col(p, next(next(next(next(s)))))

# k columns, the i-th of len + (i mod 3) * ragged points
def cols(k: Nat, +len: Nat, +ragged: Nat, +s: U32) -> List<&2, List<&2, D.F64>>:
  match k:
    case 0n:
      []
    case 1n++p:
      col(Nat.add(len, Nat.mul(ragged, Nat.mod(p, 3n))), s) <> cols(p, len, ragged, U32.add(U32.mul(s, 31), 7))

def bits(+x: D.F64, +y: D.F64) -> Bool:
  Bool.and(U32.is_eq(D.word_hi(x), D.word_hi(y)), U32.is_eq(D.word_lo(x), D.word_lo(y)))

def eq(a: List<&2, D.F64>, b: List<&2, D.F64>) -> Bool:
  match a b:
    case Nil{} Nil{}:
      True{}
    case Con{+x, xs} Con{+y, ys}:
      Bool.and(bits(x, y), eq(xs, ys))
    case _ _:
      False{}

def same(x: L.Normal, y: L.Normal) -> Bool:
  match x y:
    case L.Normal{a, b} L.Normal{c, d}:
      Bool.and(eq(a, c), eq(b, d))

def at(+k: Nat, +len: Nat, +ragged: Nat, +s: U32) -> Bool:
  +cs = cols(k, len, ragged, s)
  +y = col(Nat.add(len, ragged), U32.add(s, 3))
  +w = col(len, U32.add(s, 5))
  Bool.and(same(L.normal_kernel(cs, y, w), L.normal_kernel_tree(cs, y, w)), Bool.or(Bool.not(Nat.is_eq(ragged, 0n)), same(L.normal_kernel_lists(cs, y, w), L.normal_kernel_even(cs, y, w))))

def all(k: Nat, +s: U32) -> Bool:
  match k:
    case 0n:
      at(0n, 37n, 0n, s)
    case 1n++p:
      Bool.and(Bool.and(at(1n+p, 37n, 0n, s), at(1n+p, 20n, 4n, U32.add(s, 11))), Bool.and(at(1n+p, 0n, 1n, s), all(p, next(s))))

def main() -> IO(Unit):
  Bool.pick(IO(Unit), all(11n, 2026), IO.print("normal_kernel: normal_kernel_tree's bits for 0 to 11 columns, even and ragged"), IO.die(Unit, 1, "normal_kernel differs from normal_kernel_tree"))
