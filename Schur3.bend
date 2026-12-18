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

# Meaning: A = U T U* with U unitary, T upper triangular, up to
# roundoff. Two Householders give a Hessenberg form. An implicit QR
# step preserves similarity and eliminates its own bulge. Deflation
# splits the problem at a negligible subdiagonal. Bound QR at 90 steps.
type State is Data:
  Form{t: C.M, u: C.M}

def adj(h: C.House) -> C.House:
  C.House{b, t, u, v} = h
  C.House{b, C.conj(t), u, v}

def right2(a: C.V, h: C.House, skip: Bool) -> C.V:
  C.V{x, +y, +z} = a
  C.House{b, +t, +u, v} = h
  match skip:
    case True{}:
      C.V{x, y, z}
    case False{}:
      m = F.add(F.mul(z, u), y)
      +r = F.mul(C.conj(t), m)
      C.V{x, F.sub(y, r), F.sub(z, F.mul(r, C.conj(u)))}

def right(m: C.M, +h: C.House) -> C.M:
  C.M{a, b, c} = m
  +skip = C.is_zero(C.tau(h))
  C.M{right2(a, h, skip), right2(b, h, skip), right2(c, h, skip)}

def hess.end(m: C.M, h: C.House, how: B.Build) -> State:
  C.M{a, b, C.V{x, +y, z}} = m
  +k = C.house(y, F.zero(), F.zero(), how)
  l : C.V = C.V{F.zero(), C.diag(k), F.mul(z, F.sub(C.one(), C.tau(k)))}
  +g = adj(k)
  t : C.M = C.M{C.last(g, a), C.last(g, b), C.last(g, l)}
  +f = adj(h)
  e1 : C.V = C.V{C.one(), F.zero(), F.zero()}
  e2 : C.V = C.V{F.zero(), C.one(), F.zero()}
  e3 : C.V = C.V{F.zero(), F.zero(), C.one()}
  u = C.tr(C.M{e1, C.last2(f, e2), C.last2(f, C.last(g, e3))})
  Form{t, u}

def hess.cols(m: C.M, +how: B.Build) -> State:
  C.M{C.V{x, y, z}, b, c} = m
  +h = C.house(y, z, F.zero(), how)
  first : C.V = C.V{x, C.diag(h), F.zero()}
  l = C.tr(C.M{first, C.last2(h, b), C.last2(h, c)})
  hess.end(right(l, h), h, how)

def hess(m: C.M, how: B.Build) -> State:
  hess.cols(C.tr(m), how)

# G = [ c conj(s); -s conj(c) ]. G* annihilates q.
type Rot is Data:
  Rot{c: F.Z, s: F.Z, r: F.Z}

def signed(+x: D.F64, p: F.Z) -> D.F64:
  Bool.pick(D.F64, D.lt(C.re(p), C.zero()), D.neg(x), x)

def turn(+p: F.Z, +q: F.Z, +k: D.F64, bigger: Bool) -> Rot:
  match bigger:
    case True{}:
      +ps = C.over(p, k)
      +qs = C.over(q, k)
      +p2 = C.n2(ps)
      q2 = C.n2(qs)
      +u = signed(D.sqrt(D.add(D.one(), D.div(q2, p2))), p)
      +c = C.over(C.one(), u)
      s = F.mul(F.mul(C.neg(qs), C.conj(ps)), C.over(c, p2))
      Rot{c, s, C.scale(p, u)}
    case False{}:
      p2 = C.n2(C.over(p, k))
      q2 = C.n2(C.over(q, k))
      +u = signed(D.mul(k, D.sqrt(D.add(p2, q2))), p)
      +v = C.mag(p)
      +unit = C.over(p, v)
      Rot{C.real(D.div(v, u)), F.mul(C.neg(C.conj(unit)), C.over(q, u)), C.scale(unit, u)}

def givens.at(+p: F.Z, +q: F.Z, zq: Bool, zp: Bool) -> Rot:
  match zq zp:
    case True{} _:
      +c = C.real(signed(D.one(), p))
      Rot{c, F.zero(), F.mul(c, p)}
    case False{} True{}:
      +r = C.mag(q)
      Rot{F.zero(), C.over(C.neg(q), r), C.real(r)}
    case False{} False{}:
      +a = C.n1(p)
      +b = C.n1(q)
      +big = D.le(b, a)
      turn(p, q, Bool.pick(D.F64, big, a, b), big)

def givens(+p: F.Z, +q: F.Z) -> Rot:
  givens.at(p, q, C.is_zero(q), C.is_zero(p))

def leftrot(g: Rot) -> Rot:
  Rot{c, s, r} = g
  Rot{C.conj(c), C.neg(s), r}

def rightrot(g: Rot) -> Rot:
  Rot{c, s, r} = g
  Rot{c, C.neg(C.conj(s)), r}

def plane(g: Rot, +x: F.Z, +y: F.Z) -> F.Z & F.Z:
  Rot{+c, +s, r} = g
  (F.add(F.mul(c, x), F.mul(C.conj(s), y)), F.add(F.mul(C.neg(s), x), F.mul(C.conj(c), y)))

def top.at(v: F.Z & F.Z, z: F.Z) -> C.V:
  (p, q) = v
  C.V{p, q, z}

def top(g: Rot, a: C.V) -> C.V:
  C.V{x, y, z} = a
  top.at(plane(g, x, y), z)

def bot.at(v: F.Z & F.Z, x: F.Z) -> C.V:
  (p, q) = v
  C.V{x, p, q}

def bot(g: Rot, a: C.V) -> C.V:
  C.V{x, y, z} = a
  bot.at(plane(g, y, z), x)

def upper(+g: Rot, m: C.M) -> C.M:
  C.M{a, b, c} = m
  C.M{top(g, a), top(g, b), top(g, c)}

def lower(+g: Rot, m: C.M) -> C.M:
  C.M{a, b, c} = m
  C.M{bot(g, a), bot(g, b), bot(g, c)}

def trail(+g: Rot, cols: C.M, u: C.M) -> State:
  C.M{a, b, c} = cols
  +l = leftrot(g)
  +r = rightrot(g)
  v = C.tr(C.M{a, bot(l, b), bot(l, c)})
  Form{lower(r, v), lower(r, u)}

def result(g: Rot) -> F.Z:
  Rot{k, s, r} = g
  r

def chase(cols: C.M, u: C.M) -> State:
  C.M{C.V{x, y, z}, b, c} = cols
  +g = givens(y, z)
  trail(g, C.M{C.V{x, result(g), F.zero()}, b, c}, u)

def finish.lead(l: C.M, +r: Rot, v: C.M, full: Bool) -> State:
  match l full:
    case C.M{a, b, c} False{}:
      Form{C.M{top(r, a), top(r, b), c}, v}
    case _ True{}:
      chase(C.tr(upper(r, l)), v)

def lead(+g: Rot, t: C.M, u: C.M, full: Bool) -> State:
  finish.lead(C.tr(upper(leftrot(g), C.tr(t))), rightrot(g), upper(rightrot(g), u), full)

# Shift from the trailing 2x2. Correct the smaller root with the
# determinant before choosing the root closest to the last diagonal.
def choose(+x: F.Z, +y: F.Z, +d: F.Z, k: D.F64) -> F.Z:
  close = D.lt(C.n1(F.sub(x, d)), C.n1(F.sub(y, d)))
  C.scale(Bool.pick(F.Z, close, x, y), k)

def stable(+x: F.Z, +y: F.Z, det: F.Z, d: F.Z, k: D.F64, first: Bool, zero: Bool) -> F.Z:
  match first zero:
    case True{} _:
      choose(x, C.div(det, x), d, k)
    case False{} True{}:
      choose(x, y, d, k)
    case False{} False{}:
      choose(C.div(det, y), y, d, k)

def roots(+a: F.Z, b: F.Z, c: F.Z, +d: F.Z, k: D.F64) -> F.Z:
  +prod = F.mul(b, c)
  +v = F.sub(a, d)
  +disc = C.root(F.add(F.mul(v, v), C.scale(prod, D.of_nat(4n))))
  det = F.sub(F.mul(a, d), prod)
  +trace = F.add(a, d)
  +x = C.over(F.add(trace, disc), D.of_nat(2n))
  +y = C.over(F.sub(trace, disc), D.of_nat(2n))
  stable(x, y, det, d, k, D.lt(C.n1(y), C.n1(x)), C.is_zero(y))

def shift(+a: F.Z, +b: F.Z, +c: F.Z, +d: F.Z, prior: F.Z, exceptional: Bool) -> F.Z:
  match exceptional:
    case True{}:
      C.real(D.add(D.abs(C.re(c)), D.abs(C.re(prior))))
    case False{}:
      +k = D.add(D.add(C.mag(a), C.mag(c)), D.add(C.mag(b), C.mag(d)))
      roots(C.over.real(a, k), C.over.real(b, k), C.over.real(c, k), C.over.real(d, k), k)

def negligible(a: F.Z, b: F.Z, c: F.Z) -> Bool:
  D.le(C.n1(c), D.mul(D.add(C.n1(a), C.n1(b)), C.eps()))

def step(+t: C.M, u: C.M, +exc: Bool, bottom: Bool, split: Bool) -> State:
  C.M{C.V{+a, b, c}, C.V{+d, +e, f}, C.V{g, +h, i}} = t
  match bottom split:
    case True{} _:
      mu = shift(a, b, d, e, F.zero(), exc)
      lead(givens(F.sub(a, mu), d), C.M{C.V{a, b, c}, C.V{d, e, f}, C.V{F.zero(), F.zero(), i}}, u, False{})
    case False{} True{}:
      mu = shift(e, f, h, i, F.zero(), exc)
      cols : C.M = C.M{C.V{a, F.zero(), F.zero()}, C.V{b, e, h}, C.V{c, f, i}}
      trail(givens(F.sub(e, mu), h), cols, u)
    case False{} False{}:
      mu = shift(e, f, h, i, d, exc)
      lead(givens(F.sub(a, mu), d), t, u, True{})

def done(m: C.M, u: C.M) -> Maybe<&2, State>:
  C.M{a, C.V{d, e, f}, C.V{g, h, i}} = m
  t : C.M = C.M{a, C.V{F.zero(), e, f}, C.V{F.zero(), F.zero(), i}}
  Some{Form{t, u}}

type Flags is Data:
  Flags{bottom: Bool, split: Bool}

def small(m: C.M) -> Flags:
  C.M{C.V{a, b, c}, C.V{d, +e, f}, C.V{g, h, i}} = m
  Flags{negligible(e, i, h), negligible(a, e, d)}

def flags(s: State) -> Flags:
  Form{t, u} = s
  small(t)

def iterate(fuel: Nat, iter: Nat, was: Bool, s: State, pair: Flags) -> Maybe<&2, State>:
  match fuel s pair:
    case 0n Form{t, u} Flags{a, b}:
      Bool.pick(Maybe<&2, State>, a && b, done(t, u), None{})
    case 1n++n Form{t, u} Flags{+a, +b}:
      match a b:
        case True{} True{}:
          done(t, u)
        case _ _:
          +j : Nat = 1n+Bool.pick(Nat, a && Bool.not(was), 0n, iter)
          exc = Nat.is_eq(j, 10n) || Nat.is_eq(j, 20n)
          +v = step(t, u, exc, a, b)
          iterate(n, j, a, v, flags(v))

def schur(a: C.M, how: B.Build) -> Maybe<&2, State>:
  +s = hess(a, how)
  iterate(90n, 0n, False{}, s, flags(s))
