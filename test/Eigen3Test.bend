import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Fft.bend as F
import ../Complex3.bend as C
import ../Eigen3.bend as E
import ../QR3.bend as Q
import ../Build.bend as B

# Eigen3.bend and QR3.bend against Eigen (test/eigen3.cpp, the same draws):
#
#   bend test/Eigen3Test.bend -o t && ./t <count> <seed> [scalar] > bend.txt
#   g++ -O0 -ffp-contract=off -march=x86-64 [-DEIGEN_DONT_VECTORIZE] test/eigen3.cpp -o e && ./e <count> <seed> > eigen.txt
#   cmp bend.txt eigen.txt
#
# A case is a drawn complex 3x3 matrix, each entry of one of four scales
# (8, 1, 1/8, 1/64). Kinds 0 to 3 leave it as drawn; 4 keeps the real
# parts; 5 the upper triangle; 6 makes the off-diagonal entries real and
# the matrix symmetric (a Hamiltonian's shape); 7 makes the last row the
# first again (rank 2). A line is the case, the kind, the eigenvalues and
# the eigenvectors (by rows) of ComplexEigenSolver, then the solution of
# colPivHouseholderQr().solve(b), b = (1, 0, 0) for the even kinds and
# drawn for the odd ones, as bits ("none" where the answer is not
# finite).

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def draws(n: Nat, +s: U32) -> List<&2, U32>:
  match n:
    case 0n:
      []
    case 1n+p:
      +t = next(s)
      t <> draws(p, t)

# (r - 2^31) * scale
def num(r: U32, scale: D.F64) -> D.F64:
  D.mul(D.sub(D.of_u32(r), D.of_bits(1105199104, 0)), scale)

# 2^-e
def pow2(e: U32) -> D.F64:
  D.of_bits(U32.shln(U32.sub(1023, e), 20n), 0)

def zero() -> D.F64:
  D.zero(False{})

# the first 18 numbers by their entry's scale, the rest by 2^-31
def nums(rs: List<&2, U32>, +sel: U32, +k: Nat) -> List<&2, D.F64>:
  match rs:
    case Nil{}:
      []
    case Con{r, t}:
      +e = Bool.pick(U32, Nat.is_lt(k, 18n), U32.add(28, U32.mul(3, U32.and(U32.shrn(sel, Nat.mul(2n, Nat.div(k, 2n))), 3))), 31)
      num(r, pow2(e)) <> nums(t, sel, Nat.add(k, 1n))

def at(xs: List<&2, D.F64>, k: Nat) -> D.F64:
  Maybe.default(&2, D.F64, List.get(&2, D.F64, xs, k), zero())

def z(+xs: List<&2, D.F64>, +e: Nat) -> F.Z:
  F.Z{at(xs, Nat.mul(2n, e)), at(xs, Nat.add(Nat.mul(2n, e), 1n))}

def row(+xs: List<&2, D.F64>, +r: Nat) -> C.V:
  C.V{z(xs, Nat.mul(3n, r)), z(xs, Nat.add(Nat.mul(3n, r), 1n)), z(xs, Nat.add(Nat.mul(3n, r), 2n))}

def re(a: F.Z) -> F.Z:
  F.Z{x, y} = a
  F.Z{x, zero()}

def re.row(v: C.V) -> C.V:
  C.V{x, y, z} = v
  C.V{re(x), re(y), re(z)}

def reals(m: C.M) -> C.M:
  C.M{a, b, c} = m
  C.M{re.row(a), re.row(b), re.row(c)}

def upper(m: C.M) -> C.M:
  C.M{a, C.V{d, e, f}, C.V{g, h, i}} = m
  C.M{a, C.V{F.zero(), e, f}, C.V{F.zero(), F.zero(), i}}

def symmetric(m: C.M) -> C.M:
  C.M{C.V{a, +b, +c}, C.V{d, e, +f}, C.V{g, h, i}} = m
  C.M{C.V{a, re(b), re(c)}, C.V{re(b), e, re(f)}, C.V{re(c), re(f), i}}

def twice(m: C.M) -> C.M:
  C.M{+a, b, c} = m
  C.M{a, b, a}

def shaped(+k: U32, +m: C.M) -> C.M:
  Bool.pick(C.M, U32.is_eq(k, 4), reals(m), Bool.pick(C.M, U32.is_eq(k, 5), upper(m), Bool.pick(C.M, U32.is_eq(k, 6), symmetric(m), Bool.pick(C.M, U32.is_eq(k, 7), twice(m), m))))

def zb(a: F.Z) -> String:
  F.Z{x, y} = a
  " " ++ H.bits(x) ++ " " ++ H.bits(y)

def vb(v: C.V) -> String:
  C.V{x, y, z} = v
  zb(x) ++ zb(y) ++ zb(z)

def mb(m: C.M) -> String:
  C.M{a, b, c} = m
  vb(a) ++ vb(b) ++ vb(c)

def eig.line(m: Maybe<&2, E.Basis>) -> String:
  match m:
    case None{}:
      " none"
    case Some{b}:
      E.Basis{values, vectors} = b
      vb(values) ++ mb(vectors)

def sol.line(m: Maybe<&2, C.V>) -> String:
  match m:
    case None{}:
      " none"
    case Some{v}:
      vb(v)

def rhs(+k: U32, +xs: List<&2, D.F64>) -> C.V:
  Bool.pick(C.V, U32.is_eq(U32.mod(k, 2), 1), C.V{z(xs, 9n), z(xs, 10n), z(xs, 11n)}, C.V{C.one(), F.zero(), F.zero()})

def case.on(+k: U32, +m: C.M, xs: List<&2, D.F64>, +how: B.Build) -> String:
  U32.show(k) ++ eig.line(E.eigen(m, how)) ++ sol.line(Q.solve(m, rhs(k, xs), how))

def case.at(+k: U32, +xs: List<&2, D.F64>, how: B.Build) -> String:
  case.on(k, shaped(k, C.M{row(xs, 0n), row(xs, 1n), row(xs, 2n)}), xs, how)

# the case of seed s: its line (without the case's number)
def case.of(+s: U32, how: B.Build) -> String:
  +s1 = next(s)
  +sel = next(s1)
  case.at(U32.mod(U32.shrn(s1, 8n), 8), nums(draws(24n, sel), sel, 0n), how)

def run(n: Nat, +i: Nat, +s: U32, +how: B.Build) -> IO(Unit):
  match n:
    case 0n:
      IO.pure(Unit, Unit{})
    case 1n+p:
      do IO<Unit>:
        IO.print(Nat.show(i) ++ " " ++ case.of(s, how))
        run(p, Nat.add(i, 1n), next(next(next(s))), how)

def args2(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> args2(t)

def arg(+args: List<&2, String>, n: Nat) -> String:
  Maybe.default(&2, String, List.get(&2, String, args, n), "")

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    run(U32.to_nat(Maybe.default(&2, U32, U32.read(arg(a, 1n)), 0)), 0n, Maybe.default(&2, U32, U32.read(arg(a, 2n)), 1), Bool.pick(B.Build, String.eq(arg(a, 3n), "scalar"), B.Scalar{}, B.Packets{}))
