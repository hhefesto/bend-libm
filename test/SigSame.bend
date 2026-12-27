import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Show.bend as Show
import ../Fmt.bend as Fmt
import ../Dec.bend as Dec

# Show's sig and plain (a number's first p digits the short way, on
# doubles) against the exact way (Fmt.bend's and Dec.bend's big naturals),
# with no oracle:
#
#   bend test/SigSame.bend -o s && ./s <count> <seed>
#
# <count> drawn doubles of six kinds: a decimal of up to 15 digits over
# 10^k, one of up to 9 digits over 10^k, a whole number below 2^53, any
# bit pattern, any significand at a binary exponent from -60 to 59, and a
# decimal of p + 1 digits ending in 5 over 10^k (a tie at p digits, or
# next to one), each with a p from 1 to 9 (7 half the times). When
# Show.sig(p, x) settles x: its digits and exponent must be those of
# Fmt's %.<p-1>e text, and Show.plain(p, x) must be
# Show.aeson(Dec.read(Fmt.format(Fmt.spec("%.<p>g"), x))). Prints how many
# of each kind were settled and the mismatches; exits 1 on any mismatch,
# or when fewer than half of a kind but the bit patterns and the ties were
# settled.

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
# any normal double
def any(+r1: U32, +r2: U32) -> D.F64:
  D.of_bits(r1, r2)

# any significand at a binary exponent from -60 to 59
def mid(+r1: U32, +r2: U32) -> D.F64:
  D.of_bits(U32.or(U32.and(r1, 2148532223), U32.shln(U32.add(963, U32.mod(U32.shrn(r1, 20n), 120)), 20n)), r2)

# m5 over 10^k: m of p digits at most, then a 5 (a tie at p digits when
# the double holds it exactly, next to one when not)
def tie(+p: U32, +r1: U32, +r2: U32) -> D.F64:
  +m = U32.mod(r1, cut(U32.to_nat(p)))
  neg(bit(r2, 31n), D.div(D.add(D.mul(D.of_u32(m), D.of_nat(10n)), D.of_nat(5n)), pow10(U32.to_nat(U32.mod(U32.shrn(r2, 8n), 20)))))

def double(+k: U32, +p: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 0:
      few(r1, r2)
    case 1:
      nine(r1, r2)
    case 2:
      whole(r1, r2)
    case 3:
      any(r1, r2)
    case 4:
      mid(r1, r2)
    case _:
      tie(p, r1, r2)

# sig's digits as text: the digits, a space, the exponent (offset by 1000)
def sig.text(d: Show.Digits) -> String:
  match d:
    case Show.Digits{ds, k}:
      Show.dstr(ds) ++ " " ++ Nat.show(k)

# %e's text d.ddde+XX as the same: its digits (the point gone, the zeros
# at their end gone), 1000 + XX + 1
def e.keep(+c: U32, +r: List<&2, U32>) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, Bool.or(U32.is_eq(c, 46), U32.is_eq(c, 45)), r, c <> r)

def e.digits(cs: List<&2, U32>) -> List<&2, U32>:
  match cs:
    case Nil{}:
      []
    case Con{+c, t}:
      Bool.pick(List<&2, U32>, U32.is_eq(c, 101), [], e.keep(c, e.digits(t)))

def e.strip(rs: List<&2, U32>) -> List<&2, U32>:
  match rs:
    case Nil{}:
      []
    case Con{+c, +t}:
      Bool.pick(List<&2, U32>, U32.is_eq(c, 48), e.strip(t), Con{c, t})

def e.signed(+neg: Bool, +n: Nat) -> Nat:
  Bool.pick(Nat, neg, Nat.sub(1001n, n), Nat.add(1001n, n))

# what follows the e: its sign, its digits (seen: past the e)
def e.exp(cs: List<&2, U32>, seen: Bool, +neg: Bool, +acc: Nat) -> Nat:
  match cs seen:
    case Nil{} _:
      e.signed(neg, acc)
    case Con{+c, t} False{}:
      e.exp(t, U32.is_eq(c, 101), False{}, 0n)
    case Con{+c, t} True{}:
      +d = Bool.and(U32.is_le(48, c), U32.is_le(c, 57))
      e.exp(t, True{}, Bool.or(neg, U32.is_eq(c, 45)), Bool.pick(Nat, d, Nat.add(Nat.mul(acc, 10n), U32.to_nat(U32.sub(c, 48))), acc))

def e.text(+cs: List<&2, U32>) -> String:
  Fmt.string(List.reverse(&2, U32, e.strip(List.reverse(&2, U32, e.digits(cs))))) ++ " " ++ Nat.show(e.exp(cs, False{}, False{}, 0n))

type Got is Data:
  Got{hit: Bool, ok: Bool, a: String, b: String, c: String, d: String}

# x at p: settled, and then both checks
def check.of(s: Maybe<&2, Show.Digits>, t: Maybe<&2, String>, +p: U32, +x: D.F64) -> Got:
  match s t:
    case Some{d} Some{+u}:
      +a = sig.text(d)
      +b = e.text(Fmt.codes(Fmt.spec("%." ++ U32.show(U32.sub(p, 1)) ++ "e"), x))
      +v = Show.aeson(Dec.read(Fmt.format(Fmt.spec("%." ++ U32.show(p) ++ "g"), x)))
      Got{True{}, Bool.and(String.eq(a, b), String.eq(u, v)), a, b, u, v}
    case Some{d} None{}:
      +a = sig.text(d)
      +b = e.text(Fmt.codes(Fmt.spec("%." ++ U32.show(U32.sub(p, 1)) ++ "e"), x))
      Got{True{}, String.eq(a, b), a, b, "", ""}
    case None{} None{}:
      Got{False{}, True{}, "", "", "", ""}
    case _ _:
      Got{False{}, False{}, "sig and plain", "disagree", "", ""}

def check(+p: U32, +x: D.F64) -> Got:
  check.of(Show.sig(p, x), Show.plain(p, x), p, x)

# per kind how many were drawn and how many settled, and the mismatches
type Tally is Data:
  Tally{ns: List<&2, Nat>, ss: List<&2, Nat>, bad: Nat}

def bump(xs: List<&2, Nat>, k: Nat, +by: Nat) -> List<&2, Nat>:
  match xs k:
    case Nil{} _:
      []
    case Con{x, t} 0n:
      Nat.add(x, by) <> t
    case Con{x, t} 1n+j:
      x <> bump(t, j, by)

def count(+k: Nat, +hit: Bool, +ok: Bool, t: Tally) -> Tally:
  match t:
    case Tally{ns, ss, +bad}:
      Tally{bump(ns, k, 1n), bump(ss, k, Bool.pick(Nat, hit, 1n, 0n)), Bool.pick(Nat, ok, bad, Nat.add(bad, 1n))}

def bad_of(t: Tally) -> Nat:
  match t:
    case Tally{ns, ss, bad}:
      bad

def said(+x: D.F64, +p: U32, g: Got, +bad: Nat) -> IO(Unit):
  match g:
    case Got{hit, +ok, a, b, c, d}:
      Bool.pick(IO(Unit), Bool.and(Bool.not(ok), Nat.is_lt(bad, 40n)), IO.print("MISMATCH " ++ H.bits(x) ++ " p=" ++ U32.show(p) ++ " sig=[" ++ a ++ "] fmt=[" ++ b ++ "] plain=[" ++ c ++ "] exact=[" ++ d ++ "]"), IO.pure(Unit, Unit{}))

def got.hit(g: Got) -> Bool:
  match g:
    case Got{hit, ok, a, b, c, d}:
      hit

def got.ok(g: Got) -> Bool:
  match g:
    case Got{hit, ok, a, b, c, d}:
      ok

def usable(+x: D.F64) -> D.F64:
  Bool.pick(D.F64, D.is_finite(x), x, D.one())

# p: 7 half the times, else 1 to 9
def prec(+r: U32) -> U32:
  Bool.pick(U32, bit(r, 7n), 7, U32.add(1, U32.mod(U32.shrn(r, 8n), 9)))

def run(n: Nat, +s: U32, +t: Tally) -> IO(Tally):
  match n:
    case 0n:
      IO.pure(Tally, t)
    case 1n+q:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      +k = U32.mod(s1, 6)
      +p = prec(s1)
      +x = usable(double(k, p, s2, s3))
      +g = check(p, x)
      do IO<Tally>:
        said(x, p, g, bad_of(t))
        run(q, s3, count(U32.to_nat(k), got.hit(g), got.ok(g), t))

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

def at(+xs: List<&2, Nat>, +i: Nat) -> Nat:
  Maybe.default(&2, Nat, List.get(&2, Nat, xs, i), 0n)

def line(name: String, +n: Nat, +s: Nat) -> String:
  name ++ ": " ++ Nat.show(s) ++ " of " ++ Nat.show(n) ++ " settled"

def half(+n: Nat, +s: Nat) -> Bool:
  Nat.is_ge(Nat.mul(s, 2n), n)

def ending(+fail: Bool) -> IO(Unit):
  Bool.pick(IO(Unit), fail, IO.die(Unit, 1, "sig-same: FAILED"), IO.print("sig-same: ok"))

def report(t: Tally) -> IO(Unit):
  Tally{+ns, +ss, +bad} = t
  do IO<Unit>:
    IO.print(line("15 digits over 10^k", at(ns, 0n), at(ss, 0n)))
    IO.print(line("9 digits over 10^k", at(ns, 1n), at(ss, 1n)))
    IO.print(line("whole below 2^53", at(ns, 2n), at(ss, 2n)))
    IO.print(line("any bits", at(ns, 3n), at(ss, 3n)))
    IO.print(line("any significand, 2^-60 to 2^59", at(ns, 4n), at(ss, 4n)))
    IO.print(line("a tie or next to one", at(ns, 5n), at(ss, 5n)))
    IO.print("mismatches: " ++ Nat.show(bad))
    ending(Bool.or(Nat.is_gt(bad, 0n), Bool.not(Bool.and(Bool.and(half(at(ns, 0n), at(ss, 0n)), half(at(ns, 1n), at(ss, 1n))), Bool.and(half(at(ns, 2n), at(ss, 2n)), half(at(ns, 4n), at(ss, 4n)))))))

def start(+as: List<&2, String>) -> IO(Unit):
  do IO<Unit>:
    t : Tally <- run(nat(arg(as, 1n)), seed(arg(as, 2n)), Tally{[0n, 0n, 0n, 0n, 0n, 0n], [0n, 0n, 0n, 0n, 0n, 0n], 0n})
    report(t)

def main() -> IO(Unit):
  do IO<Unit>:
    as : List<String> <- IO.args()
    start(args2(as))
