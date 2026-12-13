import Base
import ../Spline.bend as S
import ../../bend-collections/src/math/f64.bend as D

def rejected(s: Maybe<&2, S.Spline>) -> Bool:
  match s:
    case None{}:
      True{}
    case Some{v}:
      False{}

def point(u: Nat, v: Nat) -> S.Sample:
  S.Sample{D.of_nat(u), D.of_nat(v)}

def close(x: D.F64, y: D.F64) -> Bool:
  D.lt(D.abs(D.sub(x, y)), D.of_bits(1027604480, 0))

# Clamped x^3, five intervals of unequal size, including queries at
# internal knots, the high end and outside (last cubic extended).
def cube(s: Maybe<&2, S.Spline>) -> Bool:
  match s:
    case None{}:
      False{}
    case Some{+v}:
      a = close(S.at(v, S.half()), D.of_bits(1069547520, 0))
      b = close(S.at(v, D.of_nat(2n)), D.of_nat(8n))
      c = close(S.at(v, D.of_nat(3n)), D.of_nat(27n))
      d = close(S.at(v, D.of_nat(6n)), D.of_nat(216n))
      e = close(S.at(v, D.of_nat(7n)), D.of_nat(343n))
      a && b && c && d && e

def natural(s: Maybe<&2, S.Spline>) -> Bool:
  match s:
    case None{}:
      False{}
    case Some{+v}:
      a = close(S.at(v, S.half()), D.div(D.of_nat(11n), D.of_nat(16n)))
      b = close(S.at(v, D.of_nat(2n)), S.zero())
      a && b

def test() -> Bool:
  +a = point(0n, 0n)
  +b = point(1n, 1n)
  +c = point(2n, 0n)
  xs : List<&2, S.Sample> = [a, b, point(2n, 8n), point(4n, 64n), point(5n, 125n), point(6n, 216n)]
  +n : S.End = S.Natural{}
  left right = cube(S.fit(xs, S.Slope{S.zero()}, S.Slope{D.of_nat(108n)})) natural(S.fit([a, b, c], n, n))
  bad = rejected(S.fit([], n, n)) && rejected(S.fit([a], n, n)) && rejected(S.fit([a, b, b], n, n)) && rejected(S.fit([a, c, b], n, n))
  exceptional = rejected(S.fit([a, b], S.Slope{D.of_bits(2146435072, 0)}, n))
  left && right && bad && exceptional

def main() -> IO(Unit):
  Bool.pick(IO(Unit), test(), IO.print("Spline: clamped cubic, natural arch and invalid data OK"), IO.die(Unit, 1, "Spline test failed"))
