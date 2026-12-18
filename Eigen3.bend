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

import ./Schur3.bend as S
import ./Build.bend as B

# Columns V satisfy A V = V diag(lambda), normalized and jointly
# sorted by increasing |lambda|. A repeated value need not have a full
# basis of eigenvectors. As in Eigen, perturb an exactly zero divisor
# in the triangular backsolve by eps * ||T|| rather than dividing by it.
type Basis is Data:
  Basis{values: C.V, vectors: C.M}

type Pairing is Data:
  Entry{lambda: F.Z, column: C.V}

def value(a: Pairing) -> F.Z:
  Entry{x, v} = a
  x

def column(a: Pairing) -> C.V:
  Entry{x, v} = a
  v

def before(a: Pairing, b: Pairing) -> Bool:
  D.lt(C.mag(value(a)), C.mag(value(b)))

def basis(+a: Pairing, +b: Pairing, +c: Pairing) -> Basis:
  vals : C.V = C.V{value(a), value(b), value(c)}
  Basis{vals, C.tr(C.M{column(a), column(b), column(c)})}

def order2(a: Pairing, b: Pairing, c: Pairing, swap: Bool) -> Basis:
  match swap:
    case True{}:
      basis(a, c, b)
    case False{}:
      basis(a, b, c)

def order(+a: Pairing, +b: Pairing, +c: Pairing, mid: Bool, end: Bool) -> Basis:
  match mid end:
    case _ True{}:
      order2(c, b, a, before(a, b))
    case True{} False{}:
      order2(b, a, c, before(c, a))
    case False{} False{}:
      order2(a, b, c, before(c, b))

def sort(+a: Pairing, +b: Pairing, +c: Pairing) -> Basis:
  order(a, b, c, before(b, a), before(c, a) && before(c, b))

def unit.at(v: C.V, +norm: D.F64, positive: Bool) -> C.V:
  C.V{x, y, z} = v
  match positive:
    case True{}:
      C.V{C.over.real(x, norm), C.over.real(y, norm), C.over.real(z, norm)}
    case False{}:
      C.V{x, y, z}

def unit(+v: C.V) -> C.V:
  +n = C.norm2(v)
  unit.at(v, D.sqrt(n), D.lt(C.zero(), n))

def gap(+z: F.Z, eps: D.F64) -> F.Z:
  Bool.pick(F.Z, C.is_zero(z), C.real(eps), z)

def safety(m: C.M) -> D.F64:
  C.M{C.V{a, b, c}, C.V{d, e, f}, C.V{g, h, i}} = m
  l = D.add(D.add(C.n2(a), C.n2(d)), D.add(C.n2(g), C.n2(b)))
  r = D.add(D.add(C.n2(e), C.n2(h)), D.add(C.n2(c), D.add(C.n2(f), C.n2(i))))
  +n = D.sqrt(D.add(l, r))
  D.mul(C.eps(), Bool.pick(D.F64, D.lt(n, C.tiny()), C.tiny(), n))

def vectors(s: S.State, +how: B.Build) -> Basis:
  S.Form{+t, +u} = s
  C.M{C.V{+a, +b, c}, C.V{d, +e, f}, C.V{g, h, +i}} = t
  +eps = safety(t)
  x = C.div(C.neg(b), gap(F.sub(a, e), eps))
  +z = C.div(C.neg(f), gap(F.sub(e, i), eps))
  y = C.div(F.sub(C.neg(c), F.mul(b, z)), gap(F.sub(a, i), eps))
  v1 = C.product(u, C.V{C.one(), F.zero(), F.zero()}, how)
  v2 = C.product(u, C.V{x, C.one(), F.zero()}, how)
  v3 = C.product(u, C.V{y, z, C.one()}, how)
  sort(Entry{a, unit(v1)}, Entry{e, unit(v2)}, Entry{i, unit(v3)})

def check(+b: Basis) -> Maybe<&2, Basis>:
  Basis{v, m} = b
  Bool.pick(Maybe<&2, Basis>, C.valid(v) && C.good(m), Some{b}, None{})

def finish(s: Maybe<&2, S.State>, how: B.Build) -> Maybe<&2, Basis>:
  match s:
    case None{}:
      None{}
    case Some{a}:
      check(vectors(a, how))

def run(m: C.M, ok: Bool, +how: B.Build) -> Maybe<&2, Basis>:
  match ok:
    case False{}:
      None{}
    case True{}:
      finish(S.schur(m, how), how)

def eigen(+m: C.M, how: B.Build) -> Maybe<&2, Basis>:
  run(m, C.safe(m), how)
