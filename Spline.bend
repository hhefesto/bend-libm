import Base
import ../bend-collections/src/math/f64.bend as D

# The C2 piecewise cubic interpolating strictly increasing finite samples.
# At either boundary, prescribe a first derivative or zero second derivative.
# In exact arithmetic this determines the spline uniquely. Evaluation extends
# the first/last cubic outside the domain. Round after every F64 operation.
# Fit once, then share the immutable tree between independent queries.

type Sample is Data:
  Sample{x: D.F64, y: D.F64}

type End is Data:
  Natural{}
  Slope{value: D.F64}

def zero() -> D.F64:
  D.zero(False{})

def half() -> D.F64:
  D.of_bits(1071644672, 0)

# 2, 3 and 6 (D.of_nat's bits, read once here)
def two() -> D.F64:
  D.of_bits(1073741824, 0)

def three() -> D.F64:
  D.of_bits(1074266112, 0)

def six() -> D.F64:
  D.of_bits(1075314688, 0)

def x(p: Sample) -> D.F64:
  Sample{u, v} = p
  u

def diff(a: Sample, b: Sample) -> D.F64:
  D.sub(x(b), x(a))

def secant(a: Sample, b: Sample) -> D.F64:
  Sample{u, y} = a
  Sample{v, z} = b
  D.div(D.sub(z, y), D.sub(v, u))

def finite(p: Sample) -> Bool:
  Sample{u, v} = p
  D.is_finite(u) && D.is_finite(v)

def valid(e: End) -> Bool:
  match e:
    case Natural{}:
      True{}
    case Slope{m}:
      D.is_finite(m)

def ordered(xs: List<&2, Sample>, +prev: D.F64) -> Bool:
  match xs:
    case Nil{}:
      True{}
    case Con{+p, t}:
      finite(p) && D.lt(prev, x(p)) && D.is_finite(D.sub(x(p), prev)) && ordered(t, x(p))

# A row eliminated from the left means curvature[i] = a * curvature[i+1] + b.
# Keep completed rows on a stack, then substitute from right to left.
type Row is Data:
  Row{point: Sample, a: D.F64, b: D.F64}

def first(+p: Sample, +q: Sample, e: End) -> Row:
  match e:
    case Natural{}:
      Row{p, zero(), zero()}
    case Slope{m}:
      k = D.div(three(), diff(p, q))
      Row{p, D.neg(half()), D.mul(k, D.sub(secant(p, q), m))}

def advance(row: Row, +q: Sample, +r: Sample) -> Row:
  Row{+p, a, b} = row
  +span = diff(p, r)
  +t = D.div(diff(p, q), span)
  +pivot = D.add(D.mul(t, a), two())
  change = D.sub(secant(q, r), secant(p, q))
  rhs = D.div(D.mul(six(), change), span)
  Row{q, D.div(D.sub(t, D.one()), pivot), D.div(D.sub(rhs, D.mul(t, b)), pivot)}

def close(a: D.F64, b: D.F64, +k: D.F64, rhs: D.F64) -> D.F64:
  D.div(D.sub(rhs, D.mul(k, b)), D.add(D.mul(k, a), D.one()))

def last(row: Row, +q: Sample, e: End) -> D.F64:
  Row{+p, a, b} = row
  match e:
    case Natural{}:
      close(a, b, zero(), zero())
    case Slope{m}:
      k = D.div(three(), diff(p, q))
      close(a, b, half(), D.mul(k, D.sub(m, secant(p, q))))

type Tree is Data:
  Segment{left: Sample, right: Sample, low: D.F64, high: D.F64}
  Branch{start: D.F64, cut: D.F64, left: Tree, right: Tree}

type Spline is Data:
  Spline{height: Nat, root: Tree}

def start(t: Tree) -> D.F64:
  match t:
    case Segment{p, q, a, b}:
      x(p)
    case Branch{lo, cut, l, r}:
      lo

def pair(xs: List<&2, Tree>) -> List<&2, Tree>:
  match xs:
    case Nil{}:
      []
    case Con{a, Nil{}}:
      [a]
    case Con{+a, Con{+b, rest}}:
      Branch{start(a), start(b), a, b} <> pair(rest)

def pack(fuel: Nat, h: Nat, xs: List<&2, Tree>) -> Maybe<&2, Spline>:
  match fuel xs:
    case _ Con{t, Nil{}}:
      Some{Spline{h, t}}
    case 1n+p Con{u, Con{v, rest}}:
      pack(p, 1n+h, pair(u <> v <> rest))
    case _ _:
      None{}

def back(rows: List<&2, Row>, +q: Sample, +b: D.F64, +out: List<&2, Tree>, ok: Bool) -> Maybe<&2, Spline>:
  match rows:
    case Nil{}:
      match ok:
        case False{}:
          None{}
        case True{}:
          pack(List.length(&2, Tree, out), 0n, out)
    case Con{Row{+p, t, v}, rest}:
      +a = D.add(D.mul(t, b), v)
      back(rest, p, a, Segment{p, q, a, b} <> out, ok && D.is_finite(a))

def forward(xs: List<&2, Sample>, +q: Sample, +prev: Row, stack: List<&2, Row>, e: End) -> Maybe<&2, Spline>:
  match xs:
    case Nil{}:
      +b = last(prev, q, e)
      back(prev <> stack, q, b, [], D.is_finite(b))
    case Con{+r, rest}:
      forward(rest, r, advance(prev, q, r), prev <> stack, e)

def fit.valid(p: Sample, +q: Sample, rest: List<&2, Sample>, l: End, r: End, ok: Bool) -> Maybe<&2, Spline>:
  match ok:
    case False{}:
      None{}
    case True{}:
      forward(rest, q, first(p, q, l), [], r)

def fit(xs: List<&2, Sample>, +l: End, +r: End) -> Maybe<&2, Spline>:
  match xs:
    case Con{+p, Con{+q, +rest}}:
      ok = valid(l) && valid(r) && finite(p) && ordered(q <> rest, x(p))
      fit.valid(p, q, rest, l, r, ok)
    case _:
      None{}

def weight(+a: D.F64) -> D.F64:
  D.sub(D.mul(D.mul(a, a), a), a)

# the cubic through (v, y) and (w, z) with curvatures c and d, at u
def cubic.of(+v: D.F64, y: D.F64, +w: D.F64, z: D.F64, c: D.F64, d: D.F64, +u: D.F64) -> D.F64:
  +h = D.sub(w, v)
  +a = D.div(D.sub(w, u), h)
  +b = D.div(D.sub(u, v), h)
  linear = D.add(D.mul(a, y), D.mul(b, z))
  bend = D.add(D.mul(weight(a), c), D.mul(weight(b), d))
  D.add(linear, D.div(D.mul(bend, D.mul(h, h)), six()))

def cubic(p: Sample, q: Sample, c: D.F64, d: D.F64, +u: D.F64) -> D.F64:
  Sample{v, y} = p
  Sample{w, z} = q
  cubic.of(v, y, w, z, c, d, u)

# Down the tree to u's segment, the tree only read: the search is in a
# when left, else in b, so the side is a match and no node is answered
# (Bool.pick(Tree, .., l, r) answered one: both sides counted at every
# level of every lookup).
def seek(h: Nat, left: Bool, +a: Tree, +b: Tree, +u: D.F64) -> D.F64:
  match h left a b:
    case _ True{} Segment{p, q, c, d} _:
      cubic(p, q, c, d, u)
    case _ False{} _ Segment{p, q, c, d}:
      cubic(p, q, c, d, u)
    case 1n+k True{} Branch{lo, cut, l, r} _:
      seek(k, D.lt(u, cut), l, r, u)
    case 1n+k False{} _ Branch{lo, cut, l, r}:
      seek(k, D.lt(u, cut), l, r, u)
    case _ _ _ _:
      D.of_bits(2146959360, 0) # malformed tree, unreachable from fit

def at(+s: Spline, +u: D.F64) -> D.F64:
  match s:
    case Spline{h, t}:
      seek(h, True{}, t, t, u)

# ---- the same spline as a chain of its segments ----
#
# The tree is for queries in any order. A caller whose queries rise (a
# curve taken at a grid's x, one after the other) needs no index: it
# keeps its place among the segments and steps to the right. Chain is
# the segments in x order, each linked to the next, with the curvatures
# fit gives them (the same eliminations and substitutions in the same
# order: the same bits); fit.chain makes it without the tree's branches
# or the list the tree is packed from. u's segment is the last one whose
# left x is not above u, the first when u is under them all: the one
# seek answers (the tree's cuts are the segments' left x, which rise, so
# its search is for that boundary; a NaN is under nothing and ends in
# the last segment either way).
type Chain is Data:
  Tip{}
  Link{left: Sample, right: Sample, low: D.F64, high: D.F64, rest: Chain}

# whether u is under the chain's first left x (no segment: it is)
def chain.above(+c: Chain, +u: D.F64) -> Bool:
  match c:
    case Tip{}:
      True{}
    case Link{Sample{v, y}, q, a, b, rest}:
      D.lt(u, v)

# whether u is under the left x of the segment after the chain's first
# (none after it: it is), so that the first is u's when u is not under it
def chain.next.above(+c: Chain, +u: D.F64) -> Bool:
  match c:
    case Tip{}:
      True{}
    case Link{p, q, a, b, rest}:
      chain.above(rest, u)

def chain.back(rows: List<&2, Row>, +q: Sample, +b: D.F64, out: Chain, ok: Bool) -> Maybe<&2, Chain>:
  match rows:
    case Nil{}:
      match ok:
        case False{}:
          None{}
        case True{}:
          Some{out}
    case Con{Row{+p, t, v}, rest}:
      +a = D.add(D.mul(t, b), v)
      chain.back(rest, p, a, Link{p, q, a, b, out}, ok && D.is_finite(a))

def chain.forward(xs: List<&2, Sample>, +q: Sample, +prev: Row, stack: List<&2, Row>, e: End) -> Maybe<&2, Chain>:
  match xs:
    case Nil{}:
      +b = last(prev, q, e)
      chain.back(prev <> stack, q, b, Tip{}, D.is_finite(b))
    case Con{+r, rest}:
      chain.forward(rest, r, advance(prev, q, r), prev <> stack, e)

# ordered, the samples only read: a loop that stops at the first one out
# of order
def ordered.go(+xs: List<&2, Sample>, +prev: D.F64, ok: Bool) -> Bool:
  match xs ok:
    case Nil{} ok:
      ok
    case Con{Sample{+u, +v}, t} True{}:
      ordered.go(t, u, D.is_finite(u) && D.is_finite(v) && D.lt(prev, u) && D.is_finite(D.sub(u, prev)))
    case _ _:
      False{}

def chain.valid(p: Sample, +q: Sample, rest: List<&2, Sample>, l: End, r: End, ok: Bool) -> Maybe<&2, Chain>:
  match ok:
    case False{}:
      None{}
    case True{}:
      chain.forward(rest, q, first(p, q, l), [], r)

# fit's spline as a chain: None exactly when fit answers None
def fit.chain(xs: List<&2, Sample>, +l: End, +r: End) -> Maybe<&2, Chain>:
  match xs:
    case Con{+p, Con{+q, +rest}}:
      ok = valid(l) && valid(r) && finite(p) && ordered.go(rest, x(q), finite(q) && D.lt(x(p), x(q)) && D.is_finite(D.sub(x(q), x(p))))
      chain.valid(p, q, rest, l, r, ok)
    case _:
      None{}

# (here: the chain's first segment is u's)
def chain.seek(+c: Chain, +u: D.F64, here: Bool) -> D.F64:
  match c here:
    case Tip{} _:
      D.of_bits(2146959360, 0) # no segment, unreachable from fit.chain
    case Link{Sample{v, y}, Sample{w, z}, a, b, rest} True{}:
      cubic.of(v, y, w, z, a, b, u)
    case Link{p, q, a, b, rest} False{}:
      chain.seek(rest, u, chain.next.above(rest, u))

# the spline at u, from the chain's first segment on: at's answer, by a
# walk (for a query alone; rising queries keep their place)
def chain.at(+c: Chain, +u: D.F64) -> D.F64:
  chain.seek(c, u, chain.next.above(c, u))
