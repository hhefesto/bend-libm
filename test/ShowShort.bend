import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Show.bend as Show

# Show's short way against its exact way (the big naturals), with no
# oracle:
#
#   bend test/ShowShort.bend -o s && ./s <count> <seed> [time]
#
# <count> drawn doubles of four kinds: a decimal of up to 15 digits over
# 10^k (k to 24), a decimal of up to 9 digits over 10^k, a whole number
# below 2^53, any bit pattern (normal). For each: Show.digits (the short
# way when it settles the number) must be Show.digits.exact's digits and
# exponent. Prints how many of each kind the short way settled (the test
# is of nothing if that is none) and the mismatches; exits 1 on any, or
# when one of the first two kinds was settled fewer than half the times or
# no whole number was. With "time" as the third argument it only sums the digits'
# lengths of Show.digits (the timing of the short way: compare with
# "exact", which sums Show.digits.exact's).

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def bit(+r: U32, +k: Nat) -> Bool:
  U32.is_eq(U32.and(U32.shrn(r, k), 1), 1)

def neg(+b: Bool, +x: D.F64) -> D.F64:
  Bool.pick(D.F64, b, D.neg(x), x)

def pow10(k: Nat) -> D.F64:
  match k:
    case 0n:
      D.one()
    case 1n+p:
      D.mul(pow10(p), D.of_nat(10n))

def cut(k: Nat) -> U32:
  match k:
    case 0n:
      1
    case 1n+p:
      U32.mul(10, cut(p))

# a 10^8 + b over 10^k: a of 0 to 7 digits, b below 10^8, k to 24
def few(+r1: U32, +r2: U32) -> D.F64:
  +a = U32.mod(U32.shrn(r1, 3n), cut(U32.to_nat(U32.mod(r1, 8))))
  +m = D.add(D.mul(D.of_u32(a), D.of_nat(100000000n)), D.of_u32(U32.mod(r2, 100000000)))
  neg(bit(r2, 31n), D.div(m, pow10(U32.to_nat(U32.mod(U32.shrn(r2, 8n), 25)))))

# up to 9 digits over 10^k, k to 22
def nine(+r1: U32, +r2: U32) -> D.F64:
  neg(bit(r2, 31n), D.div(D.of_u32(U32.shrn(r1, U32.to_nat(U32.mod(r2, 31)))), pow10(U32.to_nat(U32.mod(U32.shrn(r2, 8n), 23)))))

# a whole number below 2^53
def whole(+r1: U32, +r2: U32) -> D.F64:
  D.add(D.mul(D.of_u32(U32.and(r1, 2097151)), D.of_bits(1106247680, 0)), D.of_u32(r2))

# any normal double
def any(+r1: U32, +r2: U32) -> D.F64:
  D.of_bits(r1, r2)

def double(+k: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 0:
      few(r1, r2)
    case 1:
      nine(r1, r2)
    case 2:
      whole(r1, r2)
    case _:
      any(r1, r2)

def same.ds(xs: List<&2, Nat>, ys: List<&2, Nat>) -> Bool:
  match xs ys:
    case Nil{} Nil{}:
      True{}
    case Con{x, tx} Con{y, ty}:
      Bool.and(Nat.is_eq(x, y), same.ds(tx, ty))
    case _ _:
      False{}

def same(a: Show.Digits, b: Show.Digits) -> Bool:
  match a b:
    case Show.Digits{ds, k} Show.Digits{es, j}:
      Bool.and(Nat.is_eq(k, j), same.ds(ds, es))

def text(d: Show.Digits) -> String:
  match d:
    case Show.Digits{ds, k}:
      Show.dstr(ds) ++ " K " ++ Nat.show(k)

def settled(s: Maybe<&2, Show.Digits>) -> Bool:
  match s:
    case Some{_}:
      True{}
    case None{}:
      False{}

# the counts: per kind how many were drawn and how many the short way
# settled, and the mismatches
type Tally is Data:
  Tally{n0: Nat, s0: Nat, n1: Nat, s1: Nat, n2: Nat, s2: Nat, n3: Nat, s3: Nat, bad: Nat}

def inc(+b: Bool, +n: Nat) -> Nat:
  Bool.pick(Nat, b, Nat.add(n, 1n), n)

def count(k: U32, +hit: Bool, +ok: Bool, t: Tally) -> Tally:
  match k t:
    case 0 Tally{+n0, +s0, +n1, +s1, +n2, +s2, +n3, +s3, +bad}:
      Tally{Nat.add(n0, 1n), inc(hit, s0), n1, s1, n2, s2, n3, s3, inc(Bool.not(ok), bad)}
    case 1 Tally{+n0, +s0, +n1, +s1, +n2, +s2, +n3, +s3, +bad}:
      Tally{n0, s0, Nat.add(n1, 1n), inc(hit, s1), n2, s2, n3, s3, inc(Bool.not(ok), bad)}
    case 2 Tally{+n0, +s0, +n1, +s1, +n2, +s2, +n3, +s3, +bad}:
      Tally{n0, s0, n1, s1, Nat.add(n2, 1n), inc(hit, s2), n3, s3, inc(Bool.not(ok), bad)}
    case _ Tally{+n0, +s0, +n1, +s1, +n2, +s2, +n3, +s3, +bad}:
      Tally{n0, s0, n1, s1, n2, s2, Nat.add(n3, 1n), inc(hit, s3), inc(Bool.not(ok), bad)}

def said(+x: D.F64, +ok: Bool, +bad: Nat) -> IO(Unit):
  Bool.pick(IO(Unit), Bool.and(Bool.not(ok), Nat.is_lt(bad, 40n)), IO.print("MISMATCH " ++ H.bits(x) ++ " short=[" ++ text(Show.digits(x)) ++ "] exact=[" ++ text(Show.digits.exact(x)) ++ "]"), IO.pure(Unit, Unit{}))

def bad_of(t: Tally) -> Nat:
  match t:
    case Tally{_, _, _, _, _, _, _, _, bad}:
      bad

def usable(+x: D.F64) -> D.F64:
  Bool.pick(D.F64, D.is_normal(x), x, D.one())

def run(n: Nat, +s: U32, +t: Tally) -> IO(Tally):
  match n:
    case 0n:
      IO.pure(Tally, t)
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      +k = U32.mod(s1, 4)
      +x = usable(double(k, s2, s3))
      +ok = same(Show.digits(x), Show.digits.exact(x))
      do IO<Tally>:
        said(x, ok, bad_of(t))
        run(p, s3, count(k, settled(Show.short(D.abs(x))), ok, t))

def len(d: Show.Digits) -> Nat:
  match d:
    case Show.Digits{ds, k}:
      List.length(&2, Nat, ds)

def one(exact: Bool, +x: D.F64) -> Show.Digits:
  match exact:
    case True{}:
      Show.digits.exact(x)
    case False{}:
      Show.digits(x)

# only the work, for the clock: the digits' lengths summed
def timed(n: Nat, +exact: Bool, +s: U32, +acc: Nat) -> Nat:
  match n:
    case 0n:
      acc
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      +x = usable(double(U32.mod(s1, 2), s2, s3))
      timed(p, exact, s3, Nat.add(acc, len(one(exact, x))))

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

def line(name: String, +n: Nat, +s: Nat) -> String:
  name ++ ": " ++ Nat.show(s) ++ " of " ++ Nat.show(n) ++ " the short way"

def half(+n: Nat, +s: Nat) -> Bool:
  Nat.is_ge(Nat.mul(s, 2n), n)

def report(t: Tally) -> IO(Unit):
  Tally{+n0, +s0, +n1, +s1, +n2, +s2, +n3, +s3, +bad} = t
  do IO<Unit>:
    IO.print(line("15 digits over 10^k", n0, s0))
    IO.print(line("9 digits over 10^k", n1, s1))
    IO.print(line("whole below 2^53", n2, s2))
    IO.print(line("any bits", n3, s3))
    IO.print("short: " ++ Nat.show(Nat.add(Nat.add(n0, n1), Nat.add(n2, n3))) ++ " doubles, " ++ Nat.show(bad) ++ " mismatches")
    Bool.pick(IO(Unit), Bool.and(Nat.is_eq(bad, 0n), Bool.and(half(n0, s0), Bool.and(half(n1, s1), Nat.is_gt(s2, 0n)))), IO.pure(Unit, Unit{}), IO.exit(1))

def work(all: Bool, +mode: String, +count: Nat, +s: U32) -> IO(Unit):
  match all:
    case True{}:
      do IO<Unit>:
        t : Tally <- run(count, s, Tally{0n, 0n, 0n, 0n, 0n, 0n, 0n, 0n, 0n})
        report(t)
    case False{}:
      IO.print(mode ++ ": " ++ Nat.show(count) ++ " doubles, digits summed " ++ Nat.show(timed(count, String.eq(mode, "exact"), s, 0n)))

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    work(String.eq(arg(a, 3n), ""), arg(a, 3n), nat(arg(a, 1n)), seed(arg(a, 2n)))
