import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Sin.bend as S

# The list and tree transform Fft.bend was before it ran in place on arrays,
# kept as what FftSame.bend holds the new one to, bit for bit.
#
# Binary64 radix-2 complex DFT, no normalization in either direction.
# For N=2^depth, the meaning in real arithmetic is
#   out[k] = sum_j in[j] exp(i sign 2 pi j k/N).
# Supply the rounded positive full turn to plan; negative reverses sign.
# At each stage generate successive roots by adding w * (exp(i a)-1)
# to w, evaluating cos(a)-1 as -2 sin(a/2)^2. The order of rounding
# along this recurrence matters. Plans share the resulting trees between
# transforms; subtransforms and disjoint butterflies fork in halves.
# apply returns None on any other length. Use a bounded depth.

type Z is Data:
  Z{re: D.F64, im: D.F64}

def zero() -> Z:
  Z{D.zero(False{}), D.zero(False{})}

def add(x: Z, y: Z) -> Z:
  Z{a, b} = x
  Z{c, d} = y
  Z{D.add(a, c), D.add(b, d)}

def sub(x: Z, y: Z) -> Z:
  Z{a, b} = x
  Z{c, d} = y
  Z{D.sub(a, c), D.sub(b, d)}

def mul(x: Z, y: Z) -> Z:
  Z{+a, +b} = x
  Z{+c, +d} = y
  Z{D.sub(D.mul(a, c), D.mul(b, d)), D.add(D.mul(a, d), D.mul(b, c))}

# A complete binary tree in increasing order, with 2^d leaves.
type Bins is Data:
  Bin{z: Z}
  Halves{left: Bins, right: Bins}
  Invalid{}

type Plan is Data:
  Scalar{}
  Radix{roots: Bins, inner: Plan}

def advance(+w: Z, inc: Z) -> Z:
  add(mul(w, inc), w)

type Span is Data:
  Span{tree: Bins, next: Z}

def tree(s: Span) -> Bins:
  Span{b, w} = s
  b

def after(s: Span) -> Z:
  Span{b, w} = s
  w

def merge(a: Bins, s: Span) -> Span:
  Span{b, w} = s
  Span{Halves{a, b}, w}

def roots(d: Nat, +inc: Z, +w: Z) -> Span:
  match d:
    case 0n:
      Span{Bin{w}, advance(w, inc)}
    case 1n++p:
      +a = roots(p, inc, w)
      merge(tree(a), roots(p, inc, after(a)))

def stage(+d: Nat, +angle: D.F64) -> Bins:
  +s = S.sin(D.mul(D.of_bits(1071644672, 0), angle))
  r = D.mul(D.mul(D.neg(D.of_nat(2n)), s), s)
  tree(roots(d, Z{r, S.sin(angle)}, Z{D.one(), D.zero(False{})}))

def plan(d: Nat, +signed.turn: D.F64) -> Plan:
  match d:
    case 0n:
      Scalar{}
    case 1n++p:
      a = D.div(signed.turn, D.of_nat(Nat.pow(2n, 1n+p)))
      outer inner = stage(p, a) plan(p, signed.turn)
      Radix{outer, inner}

# Route adjacent terms into the even and odd transforms. For an odd
# input length, one subproblem receives an extra element and rejects it.
type Sides is Data:
  Sides{even: List<&2, Z>, odd: List<&2, Z>}

def even(s: Sides) -> List<&2, Z>:
  Sides{a, b} = s
  a

def odd(s: Sides) -> List<&2, Z>:
  Sides{a, b} = s
  b

def route(x: Z, s: Sides) -> Sides:
  Sides{a, b} = s
  Sides{x <> b, a}

def split(xs: List<&2, Z>) -> Sides:
  match xs:
    case Nil{}:
      Sides{[], []}
    case Con{x, t}:
      route(x, split(t))

def pair(+a: Z, +t: Z) -> Bins & Bins:
  (Bin{add(a, t)}, Bin{sub(a, t)})

def join(l: Bins & Bins, r: Bins & Bins) -> Bins & Bins:
  (a, b) = l
  (c, d) = r
  (Halves{a, c}, Halves{b, d})

def butterflies(w: Bins, x: Bins, y: Bins) -> Bins & Bins:
  match w x y:
    case Bin{v} Bin{a} Bin{b}:
      pair(a, mul(v, b))
    case Halves{u, v} Halves{a, b} Halves{c, d}:
      l r = butterflies(u, a, c) butterflies(v, b, d)
      join(l, r)
    case _ _ _:
      (Invalid{}, Invalid{})

def both(b: Bins & Bins) -> Bins:
  (x, y) = b
  Halves{x, y}

def run(p: Plan, xs: List<&2, Z>) -> Bins:
  match p:
    case Scalar{}:
      match xs:
        case Con{x, Nil{}}:
          Bin{x}
        case _:
          Invalid{}
    case Radix{w, +q}:
      +s = split(xs)
      a b = run(q, even(s)) run(q, odd(s))
      both(butterflies(w, a, b))

def cons(x: Z, tail: Maybe<&2, List<&2, Z>>) -> Maybe<&2, List<&2, Z>>:
  match tail:
    case None{}:
      None{}
    case Some{xs}:
      Some{x <> xs}

def flatten(t: Bins, tail: Maybe<&2, List<&2, Z>>) -> Maybe<&2, List<&2, Z>>:
  match t:
    case Bin{x}:
      cons(x, tail)
    case Halves{l, r}:
      flatten(l, flatten(r, tail))
    case Invalid{}:
      None{}

def apply(p: Plan, xs: List<&2, Z>) -> Maybe<&2, List<&2, Z>>:
  flatten(run(p, xs), Some{[]})

# Pointwise spectral product. Invalid sizes propagate to flatten.
def product(x: Bins, y: Bins) -> Bins:
  match x y:
    case Bin{a} Bin{b}:
      Bin{mul(a, b)}
    case Halves{a, b} Halves{c, d}:
      l r = product(a, c) product(b, d)
      Halves{l, r}
    case _ _:
      Invalid{}

def inverse(p: Plan, xs: Maybe<&2, List<&2, Z>>) -> Maybe<&2, List<&2, Z>>:
  match xs:
    case None{}:
      None{}
    case Some{ys}:
      apply(p, ys)

# Circular convolution times N. Callers can keep a spectrum from run
# and use product / flatten / inverse directly for repeated use.
def convolve(+forward: Plan, backward: Plan, xs: List<&2, Z>, ys: List<&2, Z>) -> Maybe<&2, List<&2, Z>>:
  a b = run(forward, xs) run(forward, ys)
  inverse(backward, flatten(product(a, b), Some{[]}))
