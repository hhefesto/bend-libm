# Eigen's column-pivoting Householder QR and least squares on a real
# matrix of three columns, as an SSE2 build computes them or one with
# EIGEN_DONT_VECTORIZE.
# Copyright (C) 2008-2010 Gael Guennebaud; 2009-2010 Benoit Jacob.
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
import Base
import ../bend-collections/src/math/f64.bend as D
import ./Build.bend as B

# Eigen's least squares on a real matrix of n rows and three columns, bit
# for bit: X.colPivHouseholderQr().solve(Y) for an
# Eigen::Matrix<double, Dynamic, 3> X, the product X * C and
# squaredNorm(), as Eigen 3.4.90 computes them built for x86-64 with no
# FMA and no fast-math: with SSE2 only (Build.bend's `Packets{}`: two
# doubles a packet) or with EIGEN_DONT_VECTORIZE defined before its headers
# (`Scalar{}`). The two builds give other bits (17457 of 20000 drawn
# cases): every function that sums takes the build, last. What the
# vectorization fixes, beyond the algorithm:
#
#   * a sum of n terms (squaredNorm, dot) goes by packets of two from the
#     first term, two packets at a time: the even packets on one
#     accumulator, the odd ones on another, the two added, then an odd
#     packet left, then low + high, then an odd term left (`psum`);
#   * essential' * bottom, a reflector on a block, is summed column by
#     column in that same order, for a block of two columns as for one
#     (the build does not go through the BLAS-like gemv kernel, whose one
#     accumulator would give other bits: 6817 of 20000 drawn cases);
#   * X * C is a coefficient-based product: by packets of two rows
#     ((x0 c0) + x1 c1) + x2 c2, and for an odd last row
#     x0 c0 + (x1 c1 + x2 c2) (`rows`).
#
# Without it a sum of n terms goes term by term from the first, and every
# row of X * C is x0 c0 + (x1 c1 + x2 c2) (redux unrolled over the three
# coefficients: the first, then the sum of the other two).
#
# n >= 4 (polynomial_regression_2nd_degree refuses n <= 3). The numbers
# are meant finite and far from overflow: a NaN comes out as IEEE's
# canonical one, not with the payload x86 would give (see Sse.bend).


def zero() -> D.F64:
  D.zero(False{})

# NumTraits<double>::epsilon(), 2^-52
def eps() -> D.F64:
  D.of_bits(1018167296, 0)

# sqrt(epsilon), 2^-26
def root.eps() -> D.F64:
  D.of_bits(1045430272, 0)

# std::numeric_limits<double>::min(), 2^-1022
def tiny() -> D.F64:
  D.of_bits(1048576, 0)

# ---- sums in Eigen's order ----

def psum.tail(rest: List<&2, D.F64>, +acc: D.F64) -> D.F64:
  match rest:
    case Nil{}:
      acc
    case Con{x, t}:
      D.add(acc, x)

# two accumulators of packets: (l0, h0) the even packets, (l1, h1) the odd
def psum.loop(w: List<&2, D.F64>, +l0: D.F64, +h0: D.F64, +l1: D.F64, +h1: D.F64) -> D.F64:
  match w:
    case Con{a, Con{b, Con{c, Con{d, x}}}}:
      psum.loop(x, D.add(l0, a), D.add(h0, b), D.add(l1, c), D.add(h1, d))
    case Con{a, Con{b, x}}:
      psum.tail(x, D.add(D.add(D.add(l0, l1), a), D.add(D.add(h0, h1), b)))
    case rest:
      psum.tail(rest, D.add(D.add(l0, l1), D.add(h0, h1)))

def psum.two(u: List<&2, D.F64>, +a: D.F64, +b: D.F64) -> D.F64:
  match u:
    case Con{c, Con{d, w}}:
      psum.loop(w, a, b, c, d)
    case rest:
      psum.tail(rest, D.add(a, b))

# redux's sum of the terms vs (LinearVectorizedTraversal, from the first)
def psum(vs: List<&2, D.F64>) -> D.F64:
  match vs:
    case Nil{}:
      zero()
    case Con{a, Nil{}}:
      a
    case Con{a, Con{b, u}}:
      psum.two(u, a, b)

def ssum.go(ys: List<&2, D.F64>, +acc: D.F64) -> D.F64:
  match ys:
    case Nil{}:
      acc
    case Con{y, t}:
      ssum.go(t, D.add(acc, y))

# redux's sum without packets (DefaultTraversal): term by term
def ssum(vs: List<&2, D.F64>) -> D.F64:
  match vs:
    case Nil{}:
      zero()
    case Con{a, t}:
      ssum.go(t, a)

# the sum of the terms vs as the build does it
def sum(how: B.Build, vs: List<&2, D.F64>) -> D.F64:
  match how:
    case B.Packets{}:
      psum(vs)
    case B.Scalar{}:
      ssum(vs)

def squares(xs: List<&2, D.F64>) -> List<&2, D.F64>:
  match xs:
    case Nil{}:
      []
    case Con{+x, t}:
      D.mul(x, x) <> squares(t)

def prods(xs: List<&2, D.F64>, ys: List<&2, D.F64>) -> List<&2, D.F64>:
  match xs ys:
    case Con{x, xt} Con{y, yt}:
      D.mul(x, y) <> prods(xt, yt)
    case a b:
      []

# squaredNorm()
def norm2(xs: List<&2, D.F64>, how: B.Build) -> D.F64:
  sum(how, squares(xs))

# norm()
def norm(xs: List<&2, D.F64>, how: B.Build) -> D.F64:
  D.sqrt(norm2(xs, how))

# dot()
def dot(xs: List<&2, D.F64>, ys: List<&2, D.F64>, how: B.Build) -> D.F64:
  sum(how, prods(xs, ys))

# ---- a Householder reflector ----

# makeHouseholder's beta, tau and essential part
type House is Data:
  House{beta: D.F64, tau: D.F64, ess: List<&2, D.F64>}

def zeros(xs: List<&2, D.F64>) -> List<&2, D.F64>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      zero() <> zeros(t)

def over(xs: List<&2, D.F64>, +d: D.F64) -> List<&2, D.F64>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      D.div(x, d) <> over(t, d)

def house.of(none: Bool, +c0: D.F64, +tail: List<&2, D.F64>, +tsq: D.F64) -> House:
  match none:
    case True{}:
      House{c0, zero(), zeros(tail)}
    case False{}:
      +root = D.sqrt(D.add(D.mul(c0, c0), tsq))
      +beta = Bool.pick(D.F64, D.le(zero(), c0), D.neg(root), root)
      House{beta, D.div(D.sub(beta, c0), beta), over(tail, D.sub(c0, beta))}

def house.at(+c0: D.F64, +tail: List<&2, D.F64>, +tsq: D.F64) -> House:
  house.of(D.le(tsq, tiny()), c0, tail, tsq)

# makeHouseholderInPlace on a column (its first row and the rest)
def house(col: List<&2, D.F64>, how: B.Build) -> House:
  match col:
    case Nil{}:
      House{zero(), zero(), []}
    case Con{c0, +tail}:
      house.at(c0, tail, norm2(tail, how))

def h.beta(h: House) -> D.F64:
  House{beta, tau, ess} = h
  beta

def h.tau(h: House) -> D.F64:
  House{beta, tau, ess} = h
  tau

def h.ess(h: House) -> List<&2, D.F64>:
  House{beta, tau, ess} = h
  ess

# bottom -= (tau * essential) * tmp
def reflect(bottom: List<&2, D.F64>, ess: List<&2, D.F64>, +tau: D.F64, +tmp: D.F64) -> List<&2, D.F64>:
  match bottom ess:
    case Con{b, bt} Con{e, et}:
      D.sub(b, D.mul(tmp, D.mul(tau, e))) <> reflect(bt, et, tau, tmp)
    case x y:
      []

def apply.on(+c0: D.F64, bottom: List<&2, D.F64>, +ess: List<&2, D.F64>, +tau: D.F64, +sum: D.F64) -> List<&2, D.F64>:
  +tmp = D.add(D.add(zero(), D.mul(D.one(), sum)), c0)
  D.sub(c0, D.mul(tau, tmp)) <> reflect(bottom, ess, tau, tmp)

def apply.go(skip: Bool, +col: List<&2, D.F64>, +ess: List<&2, D.F64>, +tau: D.F64, how: B.Build) -> List<&2, D.F64>:
  match skip:
    case True{}:
      col
    case False{}:
      match col:
        case Nil{}:
          []
        case Con{c0, +bottom}:
          apply.on(c0, bottom, ess, tau, dot(ess, bottom, how))

# applyHouseholderOnTheLeft on one column of a block
def apply(+h: House, col: List<&2, D.F64>, how: B.Build) -> List<&2, D.F64>:
  apply.go(D.eq(h.tau(h), zero()), col, h.ess(h), h.tau(h), how)

# ---- the decomposition ----

# a column from row k on, with its norm as updated and as last computed
type Col is Data:
  Col{v: List<&2, D.F64>, nu: D.F64, nd: D.F64}

def col.of(+v: List<&2, D.F64>, how: B.Build) -> Col:
  +n = norm(v, how)
  Col{v, n, n}

def c.v(c: Col) -> List<&2, D.F64>:
  Col{v, nu, nd} = c
  v

def c.nu(c: Col) -> D.F64:
  Col{v, nu, nd} = c
  nu

def head(xs: List<&2, D.F64>) -> D.F64:
  match xs:
    case Nil{}:
      zero()
    case Con{x, t}:
      x

def tail(xs: List<&2, D.F64>) -> List<&2, D.F64>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      t

def down.pick(redo: Bool, +rest: List<&2, D.F64>, +nu: D.F64, +nd: D.F64, +temp: D.F64, how: B.Build) -> Col:
  match redo:
    case True{}:
      +n = norm(rest, how)
      Col{rest, n, n}
    case False{}:
      Col{rest, D.mul(nu, D.sqrt(temp)), nd}

def down.at(+rest: List<&2, D.F64>, +nu: D.F64, +nd: D.F64, +top: D.F64, how: B.Build) -> Col:
  +r = D.div(D.abs(top), nu)
  +t = D.mul(D.add(D.one(), r), D.sub(D.one(), r))
  +temp = Bool.pick(D.F64, D.lt(t, zero()), zero(), t)
  +q = D.div(nu, nd)
  down.pick(D.le(D.mul(temp, D.mul(q, q)), root.eps()), rest, nu, nd, temp, how)

def down.zero(still: Bool, +rest: List<&2, D.F64>, +nu: D.F64, +nd: D.F64, +top: D.F64, how: B.Build) -> Col:
  match still:
    case True{}:
      Col{rest, nu, nd}
    case False{}:
      down.at(rest, nu, nd, top, how)

# the norm's downdate after a reflector (LAPACK's xGEQPF rule): the column
# as updated (its first row is R's entry), left from the next row on
def down(c: Col, +updated: List<&2, D.F64>, how: B.Build) -> Col:
  Col{v, +nu, nd} = c
  down.zero(D.eq(nu, zero()), tail(updated), nu, nd, head(updated), how)

# where step 0's pivot was: column 0, 1 or 2
type Place is Data:
  P0{}
  P1{}
  P2{}

# the columns of step 0 with the pivot first, and the pivot's place
type Three is Data:
  Three{t: Place, p: Col, q: Col, r: Col}

def three.pick(last: Bool, first: Bool, a: Col, b: Col, c: Col) -> Three:
  match last first:
    case True{} f:
      Three{P2{}, c, b, a}
    case False{} True{}:
      Three{P1{}, b, a, c}
    case False{} False{}:
      Three{P0{}, a, b, c}

# maxCoeff(&index): the first of the greatest
def three(+a: Col, +b: Col, +c: Col) -> Three:
  +first = D.lt(c.nu(a), c.nu(b))
  +best = Bool.pick(D.F64, first, c.nu(b), c.nu(a))
  three.pick(D.lt(best, c.nu(c)), first, a, b, c)

# R's upper triangle (by rows: b0 q0 r0; b1 r1; b2), the reflectors, the
# transpositions of steps 0 and 1 and the nonzero pivots
type QR is Data:
  QR{t0: Place, t1: Bool, pivots: Nat, b0: D.F64, q0: D.F64, r0: D.F64, b1: D.F64, r1: D.F64, b2: D.F64, h0: House, h1: House, h2: House}

def pivots.at(+before: Nat, +k: Nat, small: Bool) -> Nat:
  Bool.pick(Nat, Bool.and(Nat.is_eq(before, 3n), small), k, before)

def step2(+t0: Place, +t1: Bool, +piv: Nat, +th: D.F64, +n: Nat, +q0: D.F64, +r0: D.F64, +h0: House, +h1: House, +r1: D.F64, r: Col, how: B.Build) -> QR:
  Col{+v, +nu, nd} = r
  +p2 = pivots.at(piv, 2n, D.lt(D.mul(nu, nu), D.mul(th, D.of_nat(Nat.sub(n, 2n)))))
  +h2 = house(v, how)
  QR{t0, t1, p2, h.beta(h0), q0, r0, h.beta(h1), r1, h.beta(h2), h0, h1, h2}

def step1.on(+t0: Place, +t1: Bool, +piv: Nat, +th: D.F64, +n: Nat, +q0: D.F64, +r0: D.F64, +h0: House, +q: Col, +r: Col, +how: B.Build) -> QR:
  +p1 = pivots.at(piv, 1n, D.lt(D.mul(c.nu(q), c.nu(q)), D.mul(th, D.of_nat(Nat.sub(n, 1n)))))
  +h1 = house(c.v(q), how)
  +ru = apply(h1, c.v(r), how)
  step2(t0, t1, p1, th, n, q0, r0, h0, h1, head(ru), down(r, ru, how), how)

# step 1 on the two columns left (each from row 1 on; q0 and r0 their
# entries of row 0, swapped with them)
def step1(swap: Bool, +t0: Place, +piv: Nat, +th: D.F64, +n: Nat, +q0: D.F64, +r0: D.F64, +h0: House, +q: Col, +r: Col, how: B.Build) -> QR:
  match swap:
    case False{}:
      step1.on(t0, False{}, piv, th, n, q0, r0, h0, q, r, how)
    case True{}:
      step1.on(t0, True{}, piv, th, n, r0, q0, h0, r, q, how)

def step0(s: Three, +th: D.F64, +n: Nat, +how: B.Build) -> QR:
  Three{+t, +p, +q, +r} = s
  +p0 = pivots.at(3n, 0n, D.lt(D.mul(c.nu(p), c.nu(p)), D.mul(th, D.of_nat(n))))
  +h0 = house(c.v(p), how)
  +qu = apply(h0, c.v(q), how)
  +ru = apply(h0, c.v(r), how)
  +q1 = down(q, qu, how)
  +r1 = down(r, ru, how)
  step1(D.lt(c.nu(q1), c.nu(r1)), t, p0, th, n, head(qu), head(ru), h0, q1, r1, how)

def max3(+a: D.F64, +b: D.F64, +c: D.F64) -> D.F64:
  +m = Bool.pick(D.F64, D.lt(a, b), b, a)
  Bool.pick(D.F64, D.lt(m, c), c, m)

def qr.cols(+a: Col, +b: Col, +c: Col, +n: Nat, how: B.Build) -> QR:
  +m = D.mul(max3(c.nu(a), c.nu(b), c.nu(c)), eps())
  step0(three(a, b, c), D.div(D.mul(m, m), D.of_nat(n)), n, how)

# ColPivHouseholderQR of the matrix whose columns are a, b and c (n rows
# each, n >= 4)
def qr(+a: List<&2, D.F64>, b: List<&2, D.F64>, c: List<&2, D.F64>, +how: B.Build) -> QR:
  qr.cols(col.of(a, how), col.of(b, how), col.of(c, how), List.length(&2, D.F64, a), how)

# ---- the solution ----

type V3 is Data:
  V3{x: D.F64, y: D.F64, z: D.F64}

# the triangular solve's row: c /= d unless c is exactly zero
def tri(+c: D.F64, d: D.F64) -> D.F64:
  Bool.pick(D.F64, D.eq(c, zero()), c, D.div(c, d))

# c -= x * r, skipped with its row when the row's value before the
# division, was, was exactly zero
def tri.sub(+c: D.F64, +was: D.F64, x: D.F64, r: D.F64) -> D.F64:
  Bool.pick(D.F64, D.eq(was, zero()), c, D.sub(c, D.mul(x, r)))

# dst.row(perm(i)) = c.row(i): x, y, z the solution in the pivots' order
def place(t0: Place, swap: Bool, +x: D.F64, +y: D.F64, +z: D.F64) -> V3:
  match t0 swap:
    case P0{} False{}:
      V3{x, y, z}
    case P0{} True{}:
      V3{x, z, y}
    case P1{} False{}:
      V3{y, x, z}
    case P1{} True{}:
      V3{z, x, y}
    case P2{} False{}:
      V3{z, y, x}
    case P2{} True{}:
      V3{y, z, x}

def solve.three(f: QR, +c0: D.F64, +c1: D.F64, +c2: D.F64) -> V3:
  QR{t0, t1, pivots, b0, q0, r0, b1, r1, b2, h0, h1, h2} = f
  +z = tri(c2, b2)
  +m = tri.sub(c1, c2, z, r1)
  +y = tri(m, b1)
  place(t0, t1, tri(tri.sub(tri.sub(c0, c2, z, r0), m, y, q0), b0), y, z)

def solve.two(f: QR, +c0: D.F64, +c1: D.F64) -> V3:
  QR{t0, t1, pivots, b0, q0, r0, b1, r1, b2, h0, h1, h2} = f
  +y = tri(c1, b1)
  place(t0, t1, tri(tri.sub(c0, c1, y, q0), b0), y, zero())

def solve.one(f: QR, c0: D.F64) -> V3:
  QR{t0, t1, pivots, b0, q0, r0, b1, r1, b2, h0, h1, h2} = f
  place(t0, t1, tri(c0, b0), zero(), zero())

def f.pivots(f: QR) -> Nat:
  QR{t0, t1, pivots, b0, q0, r0, b1, r1, b2, h0, h1, h2} = f
  pivots

def f.h0(f: QR) -> House:
  QR{t0, t1, pivots, b0, q0, r0, b1, r1, b2, h0, h1, h2} = f
  h0

def f.h1(f: QR) -> House:
  QR{t0, t1, pivots, b0, q0, r0, b1, r1, b2, h0, h1, h2} = f
  h1

def f.h2(f: QR) -> House:
  QR{t0, t1, pivots, b0, q0, r0, b1, r1, b2, h0, h1, h2} = f
  h2

# two reflectors applied (u, w: the vector after each), a third or not
def solve.more(p: Nat, +f: QR, +u: List<&2, D.F64>, +w: List<&2, D.F64>, how: B.Build) -> V3:
  match p:
    case 0n:
      solve.two(f, head(u), head(w))
    case 1n+k:
      solve.three(f, head(u), head(w), head(apply(f.h2(f), tail(w), how)))

def solve.some(p: Nat, +f: QR, +u: List<&2, D.F64>, +how: B.Build) -> V3:
  match p:
    case 0n:
      solve.one(f, head(u))
    case 1n+k:
      solve.more(k, f, u, apply(f.h1(f), tail(u), how), how)

def solve.rank(p: Nat, +f: QR, y: List<&2, D.F64>, +how: B.Build) -> V3:
  match p:
    case 0n:
      V3{zero(), zero(), zero()}
    case 1n+k:
      solve.some(k, f, apply(f.h0(f), y, how), how)

# solve(y): the basic solution on the nonzero pivots, zero elsewhere
def solve(+f: QR, y: List<&2, D.F64>, how: B.Build) -> V3:
  solve.rank(f.pivots(f), f, y, how)

# ---- the regression ----

def ones(xs: List<&2, D.F64>) -> List<&2, D.F64>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      D.one() <> ones(t)

# X * C by rows, [1 x x^2] the row: two rows at a time by packets, an odd
# last one by the coefficient
def rows.packets(xs: List<&2, D.F64>, +c0: D.F64, +c1: D.F64, +c2: D.F64) -> List<&2, D.F64>:
  match xs:
    case Nil{}:
      []
    case Con{+x, Nil{}}:
      [D.add(D.mul(D.one(), c0), D.add(D.mul(x, c1), D.mul(D.mul(x, x), c2)))]
    case Con{+x, Con{+y, t}}:
      D.add(D.add(D.mul(D.one(), c0), D.mul(x, c1)), D.mul(D.mul(x, x), c2)) <> D.add(D.add(D.mul(D.one(), c0), D.mul(y, c1)), D.mul(D.mul(y, y), c2)) <> rows.packets(t, c0, c1, c2)

# every row by the coefficient
def rows.scalar(xs: List<&2, D.F64>, +c0: D.F64, +c1: D.F64, +c2: D.F64) -> List<&2, D.F64>:
  match xs:
    case Nil{}:
      []
    case Con{+x, t}:
      D.add(D.mul(D.one(), c0), D.add(D.mul(x, c1), D.mul(D.mul(x, x), c2))) <> rows.scalar(t, c0, c1, c2)

# X * C as the build does it
def rows(how: B.Build, xs: List<&2, D.F64>, c0: D.F64, c1: D.F64, c2: D.F64) -> List<&2, D.F64>:
  match how:
    case B.Packets{}:
      rows.packets(xs, c0, c1, c2)
    case B.Scalar{}:
      rows.scalar(xs, c0, c1, c2)

def minus(ys: List<&2, D.F64>, ps: List<&2, D.F64>) -> List<&2, D.F64>:
  match ys ps:
    case Con{y, yt} Con{p, pt}:
      D.sub(y, p) <> minus(yt, pt)
    case a b:
      []

def total(ys: List<&2, D.F64>, +acc: D.F64) -> D.F64:
  match ys:
    case Nil{}:
      acc
    case Con{y, t}:
      total(t, D.add(acc, y))

# polynomial_regression_2nd_degree's answers: y = c0 + c1 x + c2 x^2, the
# fit's standard deviation sqrt(sse / (n - 3)) and the mean of y
type Fit is Data:
  Fit{c0: D.F64, c1: D.F64, c2: D.F64, sd: D.F64, mean: D.F64}

def fit.of(c: V3, +xs: List<&2, D.F64>, +ys: List<&2, D.F64>, +n: Nat, +how: B.Build) -> Fit:
  V3{+c0, +c1, +c2} = c
  +sse = norm2(minus(ys, rows(how, xs, c0, c1, c2)), how)
  Fit{c0, c1, c2, D.sqrt(D.div(sse, D.of_nat(Nat.sub(n, 3n)))), D.div(total(ys, zero()), D.of_nat(n))}

def fit.go(few: Bool, +xs: List<&2, D.F64>, +ys: List<&2, D.F64>, +n: Nat, +how: B.Build) -> Maybe<&2, Fit>:
  match few:
    case True{}:
      None{}
    case False{}:
      Some{fit.of(solve(qr(ones(xs), xs, squares(xs), how), ys, how), xs, ys, n, how)}

# the quadratic through n points (xs and ys, n each); None when n <= 3
def fit(+xs: List<&2, D.F64>, ys: List<&2, D.F64>, how: B.Build) -> Maybe<&2, Fit>:
  fit.go(Nat.is_le(List.length(&2, D.F64, xs), 3n), xs, ys, List.length(&2, D.F64, xs), how)
