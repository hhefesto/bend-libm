# Fixed-size specialization of Eigen's complex Householder, Schur and QR algorithms.
# Copyright (C) 2008-2009 Gael Guennebaud; 2009 Claire Maurice;
# 2009-2010 Benoit Jacob; 2010,2012 Jitse Niesen.
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.
import Base
import ./Fft.bend as F
import ./Hypot.bend as H
import ../bend-collections/src/math/f64.bend as D
import ./Build.bend as B

# Fixed-size complex algebra for ordinary-scale finite inputs.
# M contains ROWS. tr is the transpose, not the Hermitian adjoint.
# House{b,t,u,v} means H = I - t w w*, w = (1,u,v).
# H x = (b,0,0) with real b. A length-2 transformation uses v=0.
type V is Data:
  V{x: F.Z, y: F.Z, z: F.Z}

type M is Data:
  M{a: V, b: V, c: V}

def tr(a: M) -> M:
  M{V{u, v, w}, V{x, y, z}, V{p, q, r}} = a
  M{V{u, x, p}, V{v, y, q}, V{w, z, r}}

def zero() -> D.F64:
  D.zero(False{})

def eps() -> D.F64:
  D.of_bits(1018167296, 0)

def tiny() -> D.F64:
  D.of_bits(1048576, 0)

def real(a: D.F64) -> F.Z:
  F.Z{a, zero()}

def one() -> F.Z:
  real(D.one())

def re(a: F.Z) -> D.F64:
  F.Z{x, y} = a
  x

def neg(a: F.Z) -> F.Z:
  F.Z{x, y} = a
  F.Z{D.neg(x), D.neg(y)}

def conj(a: F.Z) -> F.Z:
  F.Z{x, y} = a
  F.Z{x, D.neg(y)}

def is_zero(a: F.Z) -> Bool:
  F.Z{x, y} = a
  D.is_zero(x) && D.is_zero(y)

def finite(a: F.Z) -> Bool:
  F.Z{x, y} = a
  D.is_finite(x) && D.is_finite(y)

def valid(a: V) -> Bool:
  V{x, y, z} = a
  finite(x) && finite(y) && finite(z)

def good(a: M) -> Bool:
  M{x, y, z} = a
  valid(x) && valid(y) && valid(z)

def sq(+x: D.F64) -> D.F64:
  D.mul(x, x)

def n2(a: F.Z) -> D.F64:
  F.Z{x, y} = a
  D.add(sq(x), sq(y))

def n1(a: F.Z) -> D.F64:
  F.Z{x, y} = a
  D.add(D.abs(x), D.abs(y))

def mag(a: F.Z) -> D.F64:
  F.Z{x, y} = a
  H.hypot(x, y)

def scale(a: F.Z, +k: D.F64) -> F.Z:
  F.Z{x, y} = a
  F.Z{D.mul(x, k), D.mul(y, k)}

def over(a: F.Z, +k: D.F64) -> F.Z:
  F.Z{x, y} = a
  F.Z{D.div(x, k), D.div(y, k)}

# Scalar division, keeping the quotient of the smaller component by the
# larger in [-1,1]. Only used with nonzero denominators.
def ratio(+a: D.F64, +b: D.F64, +c: D.F64, +d: D.F64, imag: Bool) -> F.Z:
  match imag:
    case False{}:
      +r = D.div(d, c)
      +den = D.add(c, D.mul(d, r))
      F.Z{D.div(D.add(a, D.mul(b, r)), den), D.div(D.sub(b, D.mul(a, r)), den)}
    case True{}:
      +r = D.div(c, d)
      +den = D.add(d, D.mul(c, r))
      F.Z{D.div(D.add(D.mul(a, r), b), den), D.div(D.sub(D.mul(b, r), a), den)}

def div(x: F.Z, y: F.Z) -> F.Z:
  F.Z{a, b} = x
  F.Z{+c, +d} = y
  ratio(a, b, c, d, D.lt(D.abs(c), D.abs(d)))

# Eigen's packed complex division (pdiv_complex).
def packet(x: F.Z, y: F.Z) -> F.Z:
  F.Z{+a, +b} = y
  +k = Bool.pick(D.F64, D.lt(D.abs(a), D.abs(b)), D.abs(b), D.abs(a))
  +z = over(F.Z{a, b}, k)
  over(over(F.mul(x, conj(z)), n2(z)), k)

def root.at(+x: D.F64, +y: D.F64, axis: Bool, negx: Bool) -> F.Z:
  match axis negx:
    case True{} False{}:
      F.Z{D.sqrt(D.abs(x)), y}
    case True{} True{}:
      F.Z{zero(), D.copysign(D.sqrt(D.abs(x)), y)}
    case False{} False{}:
      +r = D.sqrt(D.div(D.add(H.hypot(x, y), x), H.two()))
      F.Z{r, D.div(y, D.mul(H.two(), r))}
    case False{} True{}:
      +r = D.sqrt(D.div(D.sub(H.hypot(x, y), x), H.two()))
      F.Z{D.div(D.abs(y), D.mul(H.two(), r)), D.copysign(r, y)}

def root(z: F.Z) -> F.Z:
  F.Z{+x, +y} = z
  root.at(x, y, D.is_zero(y), D.lt(x, zero()))

type House is Data:
  House{beta: F.Z, tau: F.Z, u: F.Z, v: F.Z}

def coefficient(x: F.Z, +beta: D.F64) -> F.Z:
  F.Z{a, b} = x
  # A real minus a complex negates even a signed zero imaginary part.
  conj(over(F.Z{D.sub(beta, a), D.neg(b)}, beta))

# a reflector's tail over c0 - beta: by packets, or std::complex's division
def quot(how: B.Build, x: F.Z, y: F.Z) -> F.Z:
  match how:
    case B.Packets{}:
      packet(x, y)
    case B.Scalar{}:
      div(x, y)

def reflect(+x: F.Z, y: F.Z, z: F.Z, tail: D.F64, skip: Bool, +how: B.Build) -> House:
  match skip:
    case True{}:
      House{real(re(x)), F.zero(), F.zero(), F.zero()}
    case False{}:
      +r = D.sqrt(D.add(n2(x), tail))
      +beta = Bool.pick(D.F64, D.lt(re(x), zero()), r, D.neg(r))
      +den = F.sub(x, real(beta))
      tau = coefficient(x, beta)
      House{real(beta), tau, quot(how, y, den), quot(how, z, den)}

def house(+x: F.Z, +y: F.Z, +z: F.Z, how: B.Build) -> House:
  F.Z{a, b} = x
  +tail = D.add(n2(y), n2(z))
  reflect(x, y, z, tail, D.le(tail, tiny()) && D.le(sq(b), tiny()), how)

def diag(h: House) -> F.Z:
  House{b, t, u, v} = h
  b

def tau(h: House) -> F.Z:
  House{b, t, u, v} = h
  t

def at2(h: House, a: V, skip: Bool) -> V:
  House{b, +t, +u, v} = h
  V{x, +y, +z} = a
  match skip:
    case True{}:
      V{x, y, z}
    case False{}:
      +m = F.add(F.mul(conj(u), z), y)
      V{x, F.sub(y, F.mul(t, m)), F.sub(z, F.mul(F.mul(t, u), m))}

def last2(+h: House, a: V) -> V:
  at2(h, a, is_zero(tau(h)))

def last(h: House, a: V) -> V:
  V{x, y, z} = a
  V{x, y, F.mul(z, F.sub(one(), tau(h)))}

def norm2(a: V) -> D.F64:
  V{x, y, z} = a
  D.add(n2(x), D.add(n2(y), n2(z)))

def safe(m: M) -> Bool:
  M{a, b, c} = m
  D.is_finite(D.add(norm2(a), D.add(norm2(b), norm2(c))))

# a row of a product of fixed size: with packets term by term, without
# them the first term and the sum of the other two (redux unrolled)
def sum3(how: B.Build, a: F.Z, b: F.Z, c: F.Z) -> F.Z:
  match how:
    case B.Packets{}:
      F.add(F.add(a, b), c)
    case B.Scalar{}:
      F.add(a, F.add(b, c))

def dot(a: V, b: V, how: B.Build) -> F.Z:
  V{x, y, z} = a
  V{u, v, w} = b
  sum3(how, F.mul(x, u), F.mul(y, v), F.mul(z, w))

def product(m: M, +v: V, +how: B.Build) -> V:
  M{a, b, c} = m
  V{dot(a, v, how), dot(b, v, how), dot(c, v, how)}

# a over the real k as Eigen divides a matrix by a real scalar: by the
# complex (k, 0). The quotient's parts are a's over k; a zero part takes
# its sign from the other part too (std::complex's division and
# pdiv_complex agree here).
def over.real(a: F.Z, k: D.F64) -> F.Z:
  div(a, real(k))
