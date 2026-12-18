import Base
import ../Complex3.bend as C
import ../Eigen3.bend as E
import ../QR3.bend as Q
import ../Fft.bend as F
import ../../bend-collections/src/math/f64.bend as D
import ../Build.bend as B

law transpose_twice:
  for m: C.M
  {C.tr(C.tr(m)) == m : C.M}

def transpose_twice(m):
  C.M{C.V{a,b,c}, C.V{d,e,f}, C.V{g,h,i}} = m
  {==}

law restore_cycle:
  for x: F.Z
  for y: F.Z
  for z: F.Z
  {Q.restore(Q.Middle{}, True{}, C.V{y,z,x}) == C.V{x,y,z} : C.V}

def restore_cycle(x,y,z):
  {==}

def num(i: Nat) -> F.Z:
  C.real(D.of_nat(i))

def close(a: F.Z, b: F.Z) -> Bool:
  D.lt(C.mag(F.sub(a,b)), D.of_bits(1030750208, 0)) # 2^-40

def same(a: C.V, b: C.V) -> Bool:
  C.V{x,y,z} = a
  C.V{p,q,r} = b
  close(x,p) && close(y,q) && close(z,r)

def col(+m: C.M, +k: F.Z, +a: C.V) -> Bool:
  C.V{x,y,z} = a
  b : C.V = C.V{F.mul(k,x), F.mul(k,y), F.mul(k,z)}
  close(C.real(C.norm2(a)), C.one()) && same(C.product(m,a,B.Packets{}), b)

def cols(+m: C.M, v: C.V, w: C.M) -> Bool:
  C.V{+a,+b,+c} = v
  C.M{x,y,z} = w
  left right = col(m,a,x) col(m,c,z)
  left && right && col(m,b,y) && D.le(C.mag(a),C.mag(b)) && D.le(C.mag(b),C.mag(c))

def eigen(m: C.M, r: Maybe<&2, E.Basis>) -> Bool:
  match r:
    case None{}:
      False{}
    case Some{E.Basis{v,mx}}:
      cols(m,v,C.tr(mx))

def solution(want: C.V, r: Maybe<&2, C.V>) -> Bool:
  match r:
    case None{}:
      False{}
    case Some{v}:
      same(want,v)

def rejects(r: Maybe<&2, E.Basis>, s: Maybe<&2, C.V>) -> Bool:
  match r s:
    case None{} None{}:
      True{}
    case _ _:
      False{}

def exercise.on(+m: C.M, +x: C.V, +how: B.Build) -> Bool:
  a b = eigen(m,E.eigen(m,how)) solution(x,Q.solve(m,C.product(m,x,how),how))
  a && b

# on both builds
def exercise(+m: C.M, +x: C.V) -> Bool:
  exercise.on(m, x, B.Packets{}) && exercise.on(m, x, B.Scalar{})

def test() -> Bool:
  +i : F.Z = F.Z{C.zero(),D.one()}
  +z = F.zero()
  +o = C.one()
  +v : C.V = C.V{z,z,z}
  +w : C.V = C.V{o,C.neg(i),num(3n)}
  dense : C.M = C.M{C.V{o,num(2n),i},C.V{C.neg(i),i,num(4n)},C.V{num(3n),z,num(5n)}}
  cyclic : C.M = C.M{C.V{z,z,num(8n)}, C.V{i,z,z}, C.V{z,num(3n),z}}
  a b = exercise(dense,w) exercise(cyclic,w)
  +unit : C.V = C.V{o,z,z}
  +equal : C.M = C.M{unit,C.V{z,o,z},C.V{z,z,o}}
  +bad : C.M = C.M{C.V{z,C.real(D.inf(False{})),o},v,v}
  zero = solution(v,Q.solve(C.M{v,v,v},w,B.Packets{})) && solution(v,Q.solve(C.M{v,v,v},w,B.Scalar{}))
  rank1 = solution(unit,Q.solve(C.M{unit,v,v},w,B.Packets{})) && solution(unit,Q.solve(C.M{unit,v,v},w,B.Scalar{}))
  a && b && exercise(equal,w) && zero && rank1 && rejects(E.eigen(bad,B.Packets{}),Q.solve(bad,w,B.Packets{})) && rejects(E.eigen(bad,B.Scalar{}),Q.solve(bad,w,B.Scalar{}))

def main() -> IO(Unit):
  Bool.pick(IO(Unit), test(), IO.print("Eigen3 and QR3 residuals, ordering, pivots, rank and rejection OK"), IO.die(Unit, 1, "Eigen3/QR3 test failed"))
