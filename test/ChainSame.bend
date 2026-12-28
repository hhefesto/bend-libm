import Base
import ../Spline.bend as S
import ../Hex.bend as H
import ../../bend-collections/src/math/f64.bend as D

# The spline as a chain against the spline as a tree:
#
#   bend ChainSame.bend -o chain-same && ./chain-same <count> <seed>
#
# <count> drawn cases, each: 0 to 40 samples whose x rise by 0.25 to
# 1.75 in quarters (five cases in eight), or by 0 to 1.75 (so some x
# repeat), or rise but for a step down or of nothing one time in four,
# or rise from a second sample under the first (one case in eight each:
# no spline, but for the few that happen to rise), a NaN among them one
# case in eight;
# each end natural or a slope of -8 to 7.75 (a NaN slope one case in
# sixteen); 0 to 31 queries that wander by up to 3.75 either way from
# two under the first x, many of them on a knot, a NaN among them one
# case in eight. fit and fit.chain must answer a spline or neither, and
# chain.at's bits must be at's at every query. Prints the cases, those
# with a spline, the numbers compared and the mismatches (the first
# ones in full); exits 1 on any, or when no case had a spline or none
# had none.

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

# r's bits from k on, below m
def part(+r: U32, +k: Nat, +m: U32) -> U32:
  U32.mod(U32.shrn(r, k), m)

# a quarter of 0 to m - 1
def quarter(+r: U32, +k: Nat, +m: U32) -> D.F64:
  D.div(D.of_u32(part(r, k, m)), D.of_nat(4n))

# -8 to 7.75 by quarters
def signed(+r: U32, +k: Nat) -> D.F64:
  D.sub(quarter(r, k, 64), D.of_nat(8n))

def back(+x: D.F64) -> D.F64:
  Bool.pick(D.F64, D.is_nan(x), S.zero(), x)

# the x after x. kind 0: up by a quarter at least; 1: up or the same;
# 2: up by a quarter at least three draws in four, else down or the
# same; 3: up, then kind 4; 4: down by a quarter at least, then 0.
# bad: a NaN one draw in sixteen
def after(+kind: U32, +bad: Bool, +r: U32, +x: D.F64) -> D.F64:
  +d = quarter(r, 3n, 8)
  +q = D.div(D.of_nat(1n), D.of_nat(4n))
  +up = Bool.or(Bool.or(U32.is_eq(kind, 0), U32.is_eq(kind, 3)), Bool.and(U32.is_eq(kind, 2), Bool.not(U32.is_eq(part(r, 9n, 4), 0))))
  +x1 = Bool.pick(D.F64, up, D.add(x, D.add(d, q)), Bool.pick(D.F64, U32.is_eq(kind, 1), D.add(x, d), Bool.pick(D.F64, U32.is_eq(kind, 2), D.sub(x, d), D.sub(x, D.add(d, q)))))
  Bool.pick(D.F64, Bool.and(bad, U32.is_eq(part(r, 11n, 16), 0)), D.nan(), x1)

def then(+kind: U32) -> U32:
  Bool.pick(U32, U32.is_eq(kind, 3), 4, Bool.pick(U32, U32.is_eq(kind, 4), 0, kind))

def samples(n: Nat, +kind: U32, +bad: Bool, +s: U32, +x: D.F64) -> List<&2, S.Sample>:
  match n:
    case 0n:
      []
    case 1n+p:
      +s1 = next(s)
      +x1 = after(kind, bad, s1, back(x))
      S.Sample{x1, signed(s1, 16n)} <> samples(p, then(kind), bad, s1, x1)

def queries(n: Nat, +bad: Bool, +s: U32, +x: D.F64) -> List<&2, D.F64>:
  match n:
    case 0n:
      []
    case 1n+p:
      +s1 = next(s)
      +d = quarter(s1, 3n, 16)
      +x0 = back(x)
      +x1 = Bool.pick(D.F64, Bool.and(bad, U32.is_eq(part(s1, 11n, 16), 0)), D.nan(), Bool.pick(D.F64, U32.is_eq(part(s1, 9n, 2), 1), D.add(x0, d), D.sub(x0, d)))
      x1 <> queries(p, bad, s1, x1)

# 0 five draws in eight, then 1, 2, 3
def kind.of(+k: U32) -> U32:
  Bool.pick(U32, U32.is_lt(k, 5), 0, U32.sub(k, 4))

def end.of(+r: U32) -> S.End:
  +slope = Bool.pick(D.F64, U32.is_eq(part(r, 1n, 16), 0), D.nan(), signed(r, 8n))
  Bool.pick(S.End, U32.is_eq(part(r, 0n, 2), 0), S.Natural{}, S.Slope{slope})

def first.x(+ps: List<&2, S.Sample>) -> D.F64:
  match ps:
    case Nil{}:
      S.zero()
    case Con{S.Sample{x, y}, t}:
      back(x)

def same(+a: D.F64, +b: D.F64) -> Bool:
  Bool.and(U32.is_eq(D.word_hi(a), D.word_hi(b)), U32.is_eq(D.word_lo(a), D.word_lo(b)))

# the cases so far, those with a spline, the numbers, the mismatches
type Tally is Data:
  Tally{cases: Nat, fitted: Nat, outs: Nat, bad: Nat}

# how many of the queries differ, and the first that does
type Diff is Data:
  Diff{n: Nat, bad: Nat, text: String}

def differ(+t: S.Spline, +c: S.Chain, +xs: List<&2, D.F64>, d: Diff) -> Diff:
  match xs:
    case Nil{}:
      d
    case Con{+x, rest}:
      Diff{+n, +bad, +text} = d
      +a = S.at(t, x)
      +b = S.chain.at(c, x)
      +ok = same(a, b)
      differ(t, c, rest, Diff{Nat.add(n, 1n), Bool.pick(Nat, ok, bad, Nat.add(bad, 1n)), Bool.pick(String, Bool.or(ok, Nat.is_gt(bad, 0n)), text, "at " ++ H.bits(x) ++ " chain " ++ H.bits(b) ++ " tree " ++ H.bits(a))})

def case.of(a: Maybe<&2, S.Spline>, b: Maybe<&2, S.Chain>, +xs: List<&2, D.F64>) -> Maybe<&2, Diff>:
  match a b:
    case Some{+t} Some{+c}:
      Some{differ(t, c, xs, Diff{0n, 0n, ""})}
    case None{} None{}:
      Some{Diff{0n, 0n, "none"}}
    case _ _:
      None{}

def told(k: Maybe<&2, Diff>, t: Tally) -> IO(Tally):
  match k:
    case None{}:
      Tally{+cases, +fitted, +os, +bad} = t
      do IO<Tally>:
        Bool.pick(IO(Unit), Nat.is_lt(bad, 20n), IO.print("MISMATCH case " ++ Nat.show(cases) ++ ": one fit answered a spline, the other none"), IO.pure(Unit, Unit{}))
        return Tally{Nat.add(cases, 1n), fitted, os, Nat.add(bad, 1n)}
    case Some{Diff{+n, +b, +text}}:
      Tally{+cases, +fitted, +os, +bad} = t
      +none = String.eq(text, "none")
      do IO<Tally>:
        Bool.pick(IO(Unit), Bool.and(Nat.is_gt(b, 0n), Nat.is_lt(bad, 20n)), IO.print("MISMATCH case " ++ Nat.show(cases) ++ ": " ++ Nat.show(b) ++ " of " ++ Nat.show(n) ++ ", " ++ text), IO.pure(Unit, Unit{}))
        return Tally{Nat.add(cases, 1n), Bool.pick(Nat, none, fitted, Nat.add(fitted, 1n)), Nat.add(os, n), Nat.add(bad, b)}

def run(n: Nat, +s: U32, t: Tally) -> IO(Tally):
  match n:
    case 0n:
      IO.pure(Tally, t)
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      +s4 = next(s3)
      +ps = samples(U32.to_nat(part(s1, 0n, 41)), kind.of(part(s1, 8n, 8)), U32.is_eq(part(s1, 12n, 8), 0), s2, signed(s2, 3n))
      +xs = queries(U32.to_nat(part(s3, 0n, 32)), U32.is_eq(part(s3, 12n, 8), 0), s4, D.sub(first.x(ps), D.of_nat(2n)))
      +l = end.of(part(s1, 16n, 4096))
      +r = end.of(part(s3, 16n, 4096))
      do IO<Tally>:
        t1 : Tally <- told(case.of(S.fit(ps, l, r), S.fit.chain(ps, l, r), xs), t)
        run(p, s4, t1)

def nat(s: String) -> Nat:
  U32.to_nat(Maybe.default(&2, U32, U32.read(s), 0))

def seed(s: String) -> U32:
  Maybe.default(&2, U32, U32.read(s), 1)

def args2(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> args2(t)

def arg(+args: List<&2, String>, n: Nat) -> String:
  Maybe.default(&2, String, List.get(&2, String, args, n), "")

def report(t: Tally) -> IO(Unit):
  Tally{+cases, +fitted, +os, +bad} = t
  do IO<Unit>:
    IO.print("chain same: " ++ Nat.show(cases) ++ " cases (" ++ Nat.show(fitted) ++ " with a spline), " ++ Nat.show(os) ++ " numbers, " ++ Nat.show(bad) ++ " mismatches")
    Bool.pick(IO(Unit), Bool.and(Nat.is_eq(bad, 0n), Bool.and(Nat.is_gt(fitted, 0n), Nat.is_lt(fitted, cases))), IO.pure(Unit, Unit{}), IO.exit(1))

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    t : Tally <- run(nat(arg(a, 1n)), seed(arg(a, 2n)), Tally{0n, 0n, 0n, 0n})
    report(t)
