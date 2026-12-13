import Base
import ../Fft.bend as F
import ../../bend-collections/src/math/f64.bend as D

# A unit impulse delayed by one bin: for N=4 its positive-sign
# transform is [1, i, -1, -i]. Check phase, not just round trips.
def near(a: D.F64, b: D.F64) -> Bool:
  D.lt(D.abs(D.sub(a, b)), D.of_bits(1027604480, 0)) # 2^-43

def same(a: F.Z, b: F.Z) -> Bool:
  F.Z{x, y} = a
  F.Z{u, v} = b
  near(x, u) && near(y, v)

def eq(a: List<&2, F.Z>, b: List<&2, F.Z>) -> Bool:
  match a b:
    case Nil{} Nil{}:
      True{}
    case Con{x, xs} Con{y, ys}:
      same(x, y) && eq(xs, ys)
    case _ _:
      False{}

def check(a: Maybe<&2, List<&2, F.Z>>, b: List<&2, F.Z>) -> Bool:
  match a:
    case None{}:
      False{}
    case Some{xs}:
      eq(xs, b)

def rejected(a: Maybe<&2, List<&2, F.Z>>) -> Bool:
  match a:
    case None{}:
      True{}
    case Some{xs}:
      False{}

def test() -> Bool:
  +tau = D.of_bits(1075388923, 1413754136)
  +f = F.plan(2n, tau)
  +b = F.plan(2n, D.neg(tau))
  +z = D.zero(False{})
  +o = F.zero()
  +r : F.Z = F.Z{D.one(), z}
  +i : F.Z = F.Z{z, D.one()}
  +nr : F.Z = F.Z{D.neg(D.one()), z}
  +ni : F.Z = F.Z{z, D.neg(D.one())}
  +delayed : List<&2, F.Z> = [o, r, o, o]
  +four : F.Z = F.Z{D.of_nat(4n), z}
  a = check(F.apply(f, delayed), [r, i, nr, ni])
  c = check(F.apply(b, delayed), [r, ni, nr, i])
  d = check(F.convolve(f, b, delayed, delayed), [o, o, four, o])
  e = rejected(F.apply(f, [r, r, r])) && rejected(F.apply(f, [r, r, r, r, r]))
  g = check(F.apply(F.plan(0n, tau), [ni]), [ni]) && rejected(F.apply(f, []))
  a && c && d && e && g

def main() -> IO(Unit):
  Bool.pick(IO(Unit), test(), IO.print("FFT: signs, delayed convolution, scalar and lengths OK"), IO.die(Unit, 1, "FFT test failed"))
