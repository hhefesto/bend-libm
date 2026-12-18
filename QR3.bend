# Fixed-size specialization of Eigen's complex Householder, Schur and QR algorithms.
# Copyright (C) 2008-2009 Gael Guennebaud; 2009 Claire Maurice;
# 2009-2010 Benoit Jacob; 2010,2012 Jitse Niesen.
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
import Base
import ./Fft.bend as F
import ./Complex3.bend as C
import ../bend-collections/src/math/f64.bend as D
import ./Build.bend as B


# Column-pivoted QR: A P = Q R. Keep the three reflectors and the
# upper triangle, not Q. solve(A,b) returns P R^-1 Q* b for full rank.
# If a pivot falls below the scaled threshold, solve the leading block
# only, setting trailing permuted coordinates to zero (basic solution).
type Pivot is Data:
  First{}
  Middle{}
  End{}

type QR is Data:
  QR{p: Pivot, swap: Bool, r: C.M, left: C.House, mid: C.House, end: C.House, rank: Nat}

def apply.at(h: C.House, a: C.V, skip: Bool) -> C.V:
  C.House{b, +t, +u, +v} = h
  C.V{+x, +y, +z} = a
  match skip:
    case True{}:
      C.V{x, y, z}
    case False{}:
      +m = F.add(F.add(F.mul(C.conj(u), y), F.mul(C.conj(v), z)), x)
      s = F.sub(x, F.mul(t, m))
      r = F.sub(y, F.mul(F.mul(t, u), m))
      C.V{s, r, F.sub(z, F.mul(F.mul(t, v), m))}

def apply(+h: C.House, a: C.V) -> C.V:
  apply.at(h, a, C.is_zero(C.tau(h)))

def full(a: C.V, how: B.Build) -> C.House:
  C.V{x, y, z} = a
  C.house(x, y, z, how)

def tail(a: C.V, how: B.Build) -> C.House:
  C.V{x, y, z} = a
  C.house(y, z, F.zero(), how)

def single(a: C.V, how: B.Build) -> C.House:
  C.V{x, y, z} = a
  C.house(z, F.zero(), F.zero(), how)

def norm(v: C.V) -> D.F64:
  D.sqrt(C.norm2(v))

def update(+k: D.F64, +t: D.F64, remaining: D.F64, redo: Bool) -> D.F64:
  match redo:
    case True{}:
      D.sqrt(remaining)
    case False{}:
      D.mul(k, D.sqrt(t))

def shrink(+x: D.F64) -> D.F64:
  D.mul(D.add(D.one(), x), D.sub(D.one(), x))

def norm.tail(+k: D.F64, a: C.V) -> D.F64:
  C.V{x, y, z} = a
  +t = shrink(D.div(C.mag(x), k))
  small = D.is_zero(k) || D.le(t, D.sqrt(C.eps()))
  update(k, t, D.add(C.n2(y), C.n2(z)), small)

def rank(+n: D.F64, tail: D.F64, last: D.F64) -> Nat:
  +threshold = D.div(C.sq(D.mul(n, C.eps())), D.of_nat(3n))
  two = D.lt(C.sq(tail), D.mul(threshold, D.of_nat(2n)))
  three = D.lt(C.sq(last), threshold)
  Bool.pick(Nat, D.is_zero(n), 0n, Bool.pick(Nat, two, 1n, Bool.pick(Nat, three, 2n, 3n)))

def packed(p: Pivot, swap: Bool, +a: C.House, +b: C.House, +c: C.House, col: C.V, end: C.V, n: D.F64, m: D.F64) -> QR:
  C.V{xy, q, r} = col
  C.V{xz, yz, +z} = end
  x : C.V = C.V{C.diag(a), xy, xz}
  y : C.V = C.V{F.zero(), C.diag(b), yz}
  w : C.V = C.V{F.zero(), F.zero(), C.diag(c)}
  QR{p, swap, C.M{x, y, w}, a, b, c, rank(n, m, C.mag(z))}

def second(p: Pivot, swap: Bool, h: C.House, +v: C.V, w: C.V, n: D.F64, m: D.F64, +how: B.Build) -> QR:
  +g = tail(v, how)
  +end = C.last2(g, w)
  packed(p, swap, h, g, single(end, how), v, end, n, m)

def select(p: Pivot, h: C.House, v: C.V, w: C.V, n: D.F64, m: D.F64, k: D.F64, swap: Bool, how: B.Build) -> QR:
  match swap:
    case True{}:
      second(p, True{}, h, w, v, n, k, how)
    case False{}:
      second(p, False{}, h, v, w, n, m, how)

def start(p: Pivot, u: C.V, +v: C.V, +w: C.V, n: D.F64, +how: B.Build) -> QR:
  +h = full(u, how)
  +a = apply(h, v)
  +b = apply(h, w)
  +m = norm.tail(norm(v), a)
  +k = norm.tail(norm(w), b)
  select(p, h, a, b, n, m, k, D.lt(m, k), how)

def pivot(a: C.V, b: C.V, c: C.V, x: D.F64, y: D.F64, z: D.F64, mid: Bool, end: Bool, how: B.Build) -> QR:
  match mid end:
    case _ True{}:
      start(End{}, c, b, a, z, how)
    case True{} False{}:
      start(Middle{}, b, a, c, y, how)
    case False{} False{}:
      start(First{}, a, b, c, x, how)

def factor.cols(cols: C.M, how: B.Build) -> QR:
  C.M{+a, +b, +c} = cols
  +x = norm(a)
  +y = norm(b)
  +z = norm(c)
  pivot(a, b, c, x, y, z, D.lt(x, y), D.lt(x, z) && D.lt(y, z), how)

def factor(m: C.M, how: B.Build) -> QR:
  factor.cols(C.tr(m), how)

def transform(q: QR, v: C.V) -> C.V:
  QR{p, s, r, a, b, c, n} = q
  C.last(c, C.last2(b, apply(a, v)))

def undo(p: Pivot, x: F.Z, y: F.Z, z: F.Z) -> C.V:
  match p:
    case First{}:
      C.V{x, y, z}
    case Middle{}:
      C.V{y, x, z}
    case End{}:
      C.V{z, y, x}

def restore(p: Pivot, swap: Bool, v: C.V) -> C.V:
  match swap v:
    case False{} C.V{x, y, z}:
      undo(p, x, y, z)
    case True{} C.V{x, y, z}:
      undo(p, x, z, y)

def divide(x: F.Z, b: F.Z, skip: Bool, dropped: Bool) -> F.Z:
  match skip dropped:
    case _ True{}:
      F.zero()
    case True{} False{}:
      x
    case False{} False{}:
      C.div(x, b)

def subtract(x: F.Z, +y: F.Z, k: F.Z, skip: Bool) -> F.Z:
  match skip:
    case True{}:
      x
    case False{}:
      F.sub(x, F.mul(y, k))

def triangular(r: C.M, v: C.V, +n: Nat) -> C.V:
  C.M{C.V{a, b, c}, C.V{d, e, f}, C.V{g, h, i}} = r
  C.V{x, y, +z} = v
  +w = divide(z, i, C.is_zero(z), Nat.is_lt(n, 3n))
  +t = subtract(y, w, f, C.is_zero(w))
  +u = divide(t, e, C.is_zero(t), Nat.is_lt(n, 2n))
  q = subtract(x, w, c, C.is_zero(w))
  +s = subtract(q, u, b, C.is_zero(u))
  C.V{divide(s, a, C.is_zero(s), Nat.is_eq(n, 0n)), u, w}

def back(q: QR, v: C.V) -> C.V:
  QR{p, s, r, a, b, c, n} = q
  restore(p, s, triangular(r, v, n))

def result(+q: QR, v: C.V) -> C.V:
  back(q, transform(q, v))

def checked(+v: C.V) -> Maybe<&2, C.V>:
  Bool.pick(Maybe<&2, C.V>, C.valid(v), Some{v}, None{})

def solve.at(m: C.M, v: C.V, ok: Bool, how: B.Build) -> Maybe<&2, C.V>:
  match ok:
    case False{}:
      None{}
    case True{}:
      checked(result(factor(m, how), v))

def solve(+m: C.M, +v: C.V, how: B.Build) -> Maybe<&2, C.V>:
  solve.at(m, v, C.safe(m) && C.valid(v), how)
