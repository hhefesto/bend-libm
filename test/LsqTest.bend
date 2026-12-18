import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Lsq.bend as L
import ../Build.bend as B

# Lsq.bend against Eigen (test/lsq.cpp, the same draws):
#
#   bend test/LsqTest.bend -o l && ./l <count> <seed> [scalar] > bend.txt
#   g++ -O0 -ffp-contract=off -march=x86-64 [-DEIGEN_DONT_VECTORIZE] test/lsq.cpp -o e && ./e <count> <seed> > eigen.txt
#   cmp bend.txt eigen.txt
#
# A case is n rows (4 to 33). Kinds 0 to 7 are the regression's matrix
# [1 x x^2] and fit(xs, ys): a grid from 0; a spectrum's energies less
# the first; drawn abscissas, wide and within one; one abscissa (rank 1;
# or all zero, or one value then zeros, where a reflector's tail is zero,
# or a grid whose squares are subnormal); two abscissas (rank 2; half of
# them 1 and -1, the three columns of one norm); an exact quadratic; a
# grid of a step from 2^-20 down to 2^-60 (the pivots drop to 2 and 1).
# One of these in eight has y zero and one a constant y. Kinds 8 to 11
# are three drawn columns of drawn scales and solve(y): free (8, 9), the
# third the first plus 2^-30 of the second (10), the third the first
# again and at times the second twice the first (11). A line is the
# case, n, the kind, the nonzero pivots, the three reflectors' tau, R's
# upper triangle by rows, then the coefficients, the standard deviation
# and the mean (kinds 0 to 7) or the solution (8 to 11), as bits.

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

def step(sel: U32) -> D.F64:
  match sel:
    case 0:
      D.of_bits(1068079513, 2576980378)
    case 1:
      D.of_bits(1069128089, 2576980378)
    case 2:
      D.of_bits(1070596096, 0)
    case _:
      D.one()

# kind 4's abscissa: one value; zero; one value then zeros (the first
# reflector's tail is zero: tau 0); a grid whose squares are subnormal
def x.one(v: U32, +i: Nat, +a: D.F64) -> D.F64:
  match v:
    case 0:
      a
    case 1:
      D.zero(False{})
    case 2:
      Bool.pick(D.F64, Nat.is_eq(i, 0n), a, D.zero(False{}))
    case _:
      D.mul(D.of_nat(i), pow2(520))

def x.at(k: U32, +r: U32, +i: Nat, +a: D.F64, b: D.F64, +sel: U32) -> D.F64:
  match k:
    case 0:
      D.mul(D.of_nat(i), step(U32.and(sel, 3)))
    case 1:
      D.sub(D.add(a, D.mul(D.of_nat(i), step(U32.and(sel, 3)))), a)
    case 2:
      num(r, pow2(20))
    case 3:
      num(r, pow2(31))
    case 4:
      x.one(U32.and(U32.shrn(sel, 3n), 3), i, a)
    case 5:
      Bool.pick(D.F64, U32.is_eq(U32.and(r, 1), 1), a, b)
    case 6:
      D.mul(D.of_nat(i), step(U32.and(sel, 3)))
    case _:
      D.mul(D.of_nat(i), pow2(U32.add(20, U32.mul(10, U32.mod(U32.shrn(sel, 2n), 5)))))

def xs.of(rs: List<&2, U32>, +k: U32, +i: Nat, +a: D.F64, +b: D.F64, +sel: U32) -> List<&2, D.F64>:
  match rs:
    case Nil{}:
      []
    case Con{r, t}:
      x.at(k, r, i, a, b, sel) <> xs.of(t, k, Nat.add(i, 1n), a, b, sel)

def y.at(+k: U32, +flat: U32, r: U32, +x: D.F64, +b: D.F64, +sel: U32) -> D.F64:
  +quad = D.add(D.add(D.of_u32(U32.and(sel, 255)), D.mul(D.of_u32(U32.and(U32.shrn(sel, 8n), 255)), x)), D.mul(D.of_u32(U32.and(U32.shrn(sel, 16n), 255)), D.mul(x, x)))
  Bool.pick(D.F64, U32.is_eq(flat, 0), D.zero(False{}), Bool.pick(D.F64, U32.is_eq(flat, 1), b, Bool.pick(D.F64, U32.is_eq(k, 6), quad, num(r, pow2(16)))))

def ys.of(rs: List<&2, U32>, xs: List<&2, D.F64>, +k: U32, +flat: U32, +b: D.F64, +sel: U32) -> List<&2, D.F64>:
  match rs xs:
    case Con{r, rt} Con{x, xt}:
      y.at(k, flat, r, x, b, sel) <> ys.of(rt, xt, k, flat, b, sel)
    case p q:
      []

def house.line(h: L.House) -> String:
  L.House{beta, tau, ess} = h
  " " ++ H.bits(tau)

def qr.line(f: L.QR) -> String:
  L.QR{t0, t1, pivots, b0, q0, r0, b1, r1, b2, h0, h1, h2} = f
  " " ++ Nat.show(pivots) ++ house.line(h0) ++ house.line(h1) ++ house.line(h2) ++ " " ++ H.bits(b0) ++ " " ++ H.bits(q0) ++ " " ++ H.bits(r0) ++ " " ++ H.bits(b1) ++ " " ++ H.bits(r1) ++ " " ++ H.bits(b2)

def fit.line(m: Maybe<&2, L.Fit>) -> String:
  match m:
    case None{}:
      " none"
    case Some{f}:
      L.Fit{c0, c1, c2, sd, mean} = f
      " " ++ H.bits(c0) ++ " " ++ H.bits(c1) ++ " " ++ H.bits(c2) ++ " " ++ H.bits(sd) ++ " " ++ H.bits(mean)

def line(+xs: List<&2, D.F64>, ys: List<&2, D.F64>, +how: B.Build) -> String:
  qr.line(L.qr(L.ones(xs), xs, L.squares(xs), how)) ++ fit.line(L.fit(xs, ys, how))

# ---- a matrix of three drawn columns (kinds 8 to 11) ----

def nums(rs: List<&2, U32>, +scale: D.F64) -> List<&2, D.F64>:
  match rs:
    case Nil{}:
      []
    case Con{r, t}:
      num(r, scale) <> nums(t, scale)

# a + b * 2^-30
def near(xs: List<&2, D.F64>, ys: List<&2, D.F64>) -> List<&2, D.F64>:
  match xs ys:
    case Con{x, xt} Con{y, yt}:
      D.add(x, D.mul(y, pow2(30))) <> near(xt, yt)
    case p q:
      []

def twice(xs: List<&2, D.F64>) -> List<&2, D.F64>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      D.mul(x, D.of_nat(2n)) <> twice(t)

# the third column: drawn (8, 9); the first plus 2^-30 of the second
# (10); the first again (11)
def third(k: U32, +a: List<&2, D.F64>, b: List<&2, D.F64>, c: List<&2, D.F64>) -> List<&2, D.F64>:
  match k:
    case 8:
      c
    case 9:
      c
    case 10:
      near(a, b)
    case _:
      a

def v3.line(v: L.V3) -> String:
  L.V3{x, y, z} = v
  " " ++ H.bits(x) ++ " " ++ H.bits(y) ++ " " ++ H.bits(z)

def solved(+f: L.QR, ys: List<&2, D.F64>, how: B.Build) -> String:
  qr.line(f) ++ v3.line(L.solve(f, ys, how))

# kind 11 with bit 6 of sel: the second column twice the first (rank 1)
def general(+k: U32, +n: Nat, +s4: U32, +sel: U32, +how: B.Build) -> String:
  +a = nums(draws(n, s4), pow2(U32.add(20, U32.mul(4, U32.and(sel, 3)))))
  +b0 = nums(draws(n, U32.xor(s4, 2654435769)), pow2(U32.add(20, U32.mul(4, U32.and(U32.shrn(sel, 2n), 3)))))
  +b = Bool.pick(List<&2, D.F64>, Bool.and(U32.is_eq(k, 11), U32.is_eq(U32.and(sel, 64), 64)), twice(a), b0)
  +c = third(k, a, b, nums(draws(n, U32.xor(s4, 1013904223)), pow2(U32.add(20, U32.mul(4, U32.and(U32.shrn(sel, 4n), 3))))))
  solved(L.qr(a, b, c, how), nums(draws(n, U32.xor(s4, 123456789)), pow2(16)), how)

def quad.case(+k: U32, +n: Nat, +flat: U32, +s2: U32, +s3: U32, +s4: U32, how: B.Build) -> String:
  +ties = Bool.and(U32.is_eq(k, 5), U32.is_eq(U32.and(s3, 4), 4))
  +a = Bool.pick(D.F64, ties, D.one(), num(s2, pow2(12)))
  +b = Bool.pick(D.F64, ties, D.neg(D.one()), num(s3, pow2(12)))
  +xs = xs.of(draws(n, s4), k, 0n, a, b, s3)
  line(xs, ys.of(draws(n, U32.xor(s4, 2654435769)), xs, k, flat, b, s3), how)

def case.pick(wide: Bool, +k: U32, +n: Nat, +flat: U32, +s2: U32, +s3: U32, +s4: U32, how: B.Build) -> String:
  match wide:
    case True{}:
      general(k, n, s4, s3, how)
    case False{}:
      quad.case(k, n, flat, s2, s3, s4, how)

# the case of seed s: its line (without the case's number)
def case.of(+s: U32, how: B.Build) -> String:
  +s1 = next(s)
  +s2 = next(s1)
  +s3 = next(s2)
  +s4 = next(s3)
  +n = Nat.add(4n, U32.to_nat(U32.mod(s1, 30)))
  +k = U32.mod(U32.shrn(s1, 8n), 12)
  Nat.show(n) ++ " " ++ U32.show(k) ++ case.pick(U32.is_le(8, k), k, n, U32.mod(U32.shrn(s1, 16n), 8), s2, s3, s4, how)

def run(n: Nat, +i: Nat, +s: U32, +how: B.Build) -> IO(Unit):
  match n:
    case 0n:
      IO.pure(Unit, Unit{})
    case 1n+p:
      do IO<Unit>:
        IO.print(Nat.show(i) ++ " " ++ case.of(s, how))
        run(p, Nat.add(i, 1n), next(next(next(next(next(s))))), how)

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
