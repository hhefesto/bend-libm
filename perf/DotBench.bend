import Base
import ../../bend-collections/src/math/f64.bend as D

# 20,000 dot products of 4096 doubles: no argument, on four flat arrays of
# words (lo and hi of each side); one argument, on two lent lists.

type R is Type:
  R{s: D.F64, a: Array<U32>, b: Array<U32>, c: Array<U32>, e: Array<U32>}

def dot(n: Nat, +i: U32, +acc: D.F64, wl: Array<U32> & U32, wh: Array<U32> & U32, cl: Array<U32> & U32, ch: Array<U32> & U32) -> R:
  match n:
    case 0n:
      (a, xl) = wl
      (b, xh) = wh
      (c, yl) = cl
      (e, yh) = ch
      R{acc, a, b, c, e}
    case 1n+p:
      (a, +xl) = wl
      (b, +xh) = wh
      (c, +yl) = cl
      (e, +yh) = ch
      +j = U32.add(i, 1)
      dot(p, j, D.add(acc, D.mul(D.of_bits(xh, xl), D.of_bits(yh, yl))), a[j], b[j], c[j], e[j])

def rep(r: Nat, x: R, +tot: D.F64) -> D.F64:
  match r x:
    case 0n R{s, a, b, c, e}:
      D.add(tot, s)
    case 1n+p R{s, a, b, c, e}:
      rep(p, dot(4096n, 0, D.of_bits(0, 0), a[0], b[0], c[0], e[0]), D.add(tot, s))

def ldot(+u: List<&2, D.F64>, +v: List<&2, D.F64>, +acc: D.F64) -> D.F64:
  match u v:
    case Con{x, tu} Con{y, tv}:
      ldot(tu, tv, D.add(acc, D.mul(x, y)))
    case _ _:
      acc

def lrep(r: Nat, +u: List<&2, D.F64>, +v: List<&2, D.F64>, +tot: D.F64) -> D.F64:
  match r:
    case 0n:
      tot
    case 1n+p:
      lrep(p, u, v, D.add(tot, ldot(u, v, D.of_bits(0, 0))))

def lrun(+u: List<&2, D.F64>, +v: List<&2, D.F64>) -> D.F64:
  +s = lrep(20000n, u, v, D.of_bits(0, 0))
  _ = u
  _ = v
  s

def pick(n: Nat) -> D.F64:
  match n:
    case 1n:
      rep(20000n, R{D.of_bits(0, 0), [0 : U32^12n], [1072693248 : U32^12n], [0 : U32^12n], [1073741824 : U32^12n]}, D.of_bits(0, 0))
    case _:
      lrun(List.replicate(D.F64, 4096n, D.of_bits(1072693248, 0)), List.replicate(D.F64, 4096n, D.of_bits(1073741824, 0)))

def shown(+s: D.F64) -> String:
  U32.show(U32.add(D.word_hi(s), D.word_lo(s)))

def main() -> IO(Unit):
  do IO<Unit>:
    as : List<String> <- IO.args()
    IO.print(shown(pick(List.length(&1, String, as))))
