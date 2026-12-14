import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Dec.bend as Dec

# Dec.strtod and Dec.atoi against the machine's strtod and atoi (glibc's),
# in one process:
#
#   bend test/PrefixTest.bend -o p && ./p <count> <seed>
#
# A text is white space, a sign, a body and a tail, each drawn: the body a
# decimal number (digits, point and exponent anywhere, some cut short: 1e,
# 1e+, .e5), a hexadecimal one (0x, 0X, a point, a p exponent, some cut
# short: 0x, 0x., 0x1p), inf, infinity, nan, nan(chars) (hex, octal and
# decimal payloads, big ones, chars that are no number, no closing paren),
# any case, or nothing; the tail anything. First a list of fixed texts.
# Compares strtod's bits and the codes it took, and atoi's int; prints the
# first mismatches and the count; exits 1 on any.

type Machine.W is Data:
  Machine.W{a: U32, b: U32}

type Machine.P is Data:
  Machine.P{x: Machine.W, y: Machine.W}

# k = 0: strtod's bits (hi, lo); k = 1: (codes taken, atoi)
def Machine.prefix(s: String, k: U32) -> IO(Machine.W):
  import "./prefix.c"
  import "./prefix.js"

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def bit(+r: U32, +k: Nat) -> Bool:
  U32.is_eq(U32.and(U32.shrn(r, k), 1), 1)

def pick(+b: Bool, s: String) -> String:
  Bool.pick(String, b, s, "")

def hexchar(+d: U32, +up: Bool) -> String:
  SCon{Chr{Bool.pick(U32, U32.is_lt(d, 10), U32.add(48, d), U32.add(Bool.pick(U32, up, 55, 87), d))}, SNil{}}

def ch(+c: U32) -> String:
  SCon{Chr{c}, SNil{}}

def nth(+xs: List<&2, String>, +r: U32) -> String:
  Maybe.default(&2, String, List.get(&2, String, xs, U32.to_nat(U32.mod(r, U32.from_nat(List.length(&2, String, xs))))), "")

def blanks() -> List<&2, String>:
  ["", "", "", " ", "  ", "\t", "\n", " \t\r\n", ch(11), ch(12), "\r"]

def signs() -> List<&2, String>:
  ["", "", "-", "+", "--", "+-", "-+"]

def tails() -> List<&2, String>:
  ["", "", "", " ", "x", "e", "E5", "e+", "e-7", ".", ".5", "p3", "P-2", "(", ")", "(1)", "_", "abc", "1", "0", "\t9", "inity", "INITY", "ity", "nan", "f", "%", ","]

def words() -> List<&2, String>:
  ["inf", "INF", "Inf", "infinity", "INFINITY", "InFiNiTy", "infinit", "infin", "in", "i", "nan", "NAN", "NaN", "na", "n", "nan()", "nan(0)", "nan(1)", "nan(123)", "nan(0x1f)", "nan(0X7ffffffffffff)", "nan(0x8000000000000)", "nan(0xfffffffffffff)", "nan(0xffffffffffffffff)", "nan(0x10000000000000000)", "nan(18446744073709551615)", "nan(18446744073709551616)", "nan(017)", "nan(08)", "nan(0x)", "nan(0xg)", "nan(abc)", "nan(_)", "nan(1_2)", "nan(12", "nan( 1)", "nan(-1)", "nan(+1)", "nan(1.5)", "nan(99999999999999999999999)", "NAN(0x1)", "nan(0b1)"]

def hexdigits(n: Nat, +r: U32) -> String:
  match n:
    case 0n:
      ""
    case 1n+p:
      +s = next(r)
      +d = U32.mod(s, 16)
      hexchar(d, bit(s, 7n)) ++ hexdigits(p, s)

def decdigits(n: Nat, +r: U32) -> String:
  match n:
    case 0n:
      ""
    case 1n+p:
      +s = next(r)
      U32.show(U32.mod(s, 10)) ++ decdigits(p, s)

def len(+r: U32, +k: U32) -> Nat:
  U32.to_nat(U32.mod(r, k))

# digits [. digits] [e [+-] digits], each part maybe empty
def decimal(+r1: U32, +r2: U32) -> String:
  +a = decdigits(len(r1, 6), r2)
  +b = decdigits(len(U32.shrn(r1, 3n), 6), next(r2))
  +e = decdigits(len(U32.shrn(r1, 6n), 4), next(next(r2)))
  +big = pick(bit(r1, 20n), decdigits(len(U32.shrn(r1, 21n), 40), r1))
  big ++ a ++ pick(bit(r1, 9n), "." ++ b) ++ pick(bit(r1, 10n), Bool.pick(String, bit(r1, 11n), "e", "E") ++ pick(bit(r1, 12n), Bool.pick(String, bit(r1, 13n), "-", "+")) ++ e ++ pick(bit(r1, 14n), "00" ++ U32.show(U32.mod(r2, 400))))

def hexa(+r1: U32, +r2: U32) -> String:
  +a = hexdigits(len(r1, 15), r2)
  +b = hexdigits(len(U32.shrn(r1, 4n), 12), next(r2))
  +e = decdigits(len(U32.shrn(r1, 8n), 5), next(next(r2)))
  Bool.pick(String, bit(r1, 12n), "0x", "0X") ++ a ++ pick(bit(r1, 13n), "." ++ b) ++ pick(bit(r1, 14n), Bool.pick(String, bit(r1, 15n), "p", "P") ++ pick(bit(r1, 16n), Bool.pick(String, bit(r1, 17n), "-", "+")) ++ e)

def body(+k: U32, +r1: U32, +r2: U32) -> String:
  match k:
    case 0:
      decimal(r1, r2)
    case 1:
      decimal(r1, r2)
    case 2:
      hexa(r1, r2)
    case 3:
      nth(words(), r1)
    case _:
      ""

def text(+r1: U32, +r2: U32, +r3: U32) -> String:
  nth(blanks(), r1) ++ nth(signs(), U32.shrn(r1, 4n)) ++ body(U32.mod(U32.shrn(r1, 8n), 5), r2, r3) ++ nth(tails(), U32.shrn(r1, 12n))

def fixed() -> List<&2, String>:
  ["", " ", "-", "+", ".", "-.", "e5", ".e5", "1e", "1e+", "1e-", "1.e1", "  -12abc", "0x", "0X", "0x.", "0x.p1", "0x1p", "0x1p+", "0x1.8p1", "-0x1.fffffffffffff8p1023", "0x1p-1074", "0x1p-1075", "0x1.0000000000001p-1075", "0x3p-1076", "0x1p1024", "0xffffffffffffffffffp-50", "0x.8", "0x8.", "0x0p0", "-0x0", "0x1P-1022", "0xg", "00x1", "inf", "-infinity", "infinityx", "nan", "-nan", "nan(1)", "-nan(0x1f)", "nan(", "nanx", "1e999999999999", "-1e-999999999999", "2147483647", "2147483648", "-2147483648", "-2147483649", "4294967296", "9223372036854775807", "9223372036854775808", "-9223372036854775808", "-9223372036854775809", "99999999999999999999999", "  +42 ", "\t\n-7\n", "0012", "1.5e3", " 3.7", "-0", "+0x10", "0x10", "12e3x", "0.000001e-300", "1e-400", ch(11) ++ "5", ch(12) ++ "-5"]

# ---- comparing ----

def show.got(g: Dec.Got) -> String:
  match g:
    case Dec.Got{+x, +n}:
      H.bits(x) ++ " took " ++ Nat.show(n)

def show.p(m: Machine.P) -> String:
  match m:
    case Machine.P{Machine.W{+h, +l}, Machine.W{+t, +i}}:
      H.bits(D.of_bits(h, l)) ++ " took " ++ U32.show(t) ++ " atoi " ++ U32.show(i)

def report(+s: String, +ok: Bool, +mine: Dec.Got, +mi: U32, +m: Machine.P, +fails: Nat) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 30n), IO.print("MISMATCH [" ++ s ++ "] bend=" ++ show.got(mine) ++ " atoi " ++ U32.show(mi) ++ " glibc=" ++ show.p(m)), IO.pure(Unit, Unit{}))
        return Nat.add(fails, 1n)

def agree(+g: Dec.Got, +mi: U32, +m: Machine.P) -> Bool:
  match g m:
    case Dec.Got{+x, +n} Machine.P{Machine.W{+h, +l}, Machine.W{+t, +i}}:
      Bool.and(Bool.and(U32.is_eq(D.word_hi(x), h), U32.is_eq(D.word_lo(x), l)), Bool.and(Nat.is_eq(n, U32.to_nat(t)), U32.is_eq(mi, i)))

def one(+s: String, +fails: Nat) -> IO(Nat):
  +cs = H.codes(s)
  +mine = Dec.strtod(cs)
  +mi = Dec.atoi(cs)
  do IO<Nat>:
    +x : Machine.W <- Machine.prefix(s, 0)
    +y : Machine.W <- Machine.prefix(s, 1)
    +m : Machine.P = Machine.P{x, y}
    report(s, agree(mine, mi, m), mine, mi, m, fails)

def list(ss: List<&2, String>, +fails: Nat) -> IO(Nat):
  match ss:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+s, t}:
      do IO<Nat>:
        r : Nat <- one(s, fails)
        list(t, r)

def run(n: Nat, +s: U32, +fails: Nat) -> IO(Nat):
  match n:
    case 0n:
      IO.pure(Nat, fails)
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      do IO<Nat>:
        r : Nat <- one(text(s1, s2, s3), fails)
        run(p, s3, r)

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

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    +count : Nat = nat(arg(a, 1n))
    +f1 : Nat <- list(List.append(&2, String, fixed(), words()), 0n)
    IO.print("fixed: " ++ Nat.show(Nat.add(List.length(&2, String, fixed()), List.length(&2, String, words()))) ++ " texts, " ++ Nat.show(f1) ++ " mismatches")
    +fails : Nat <- run(count, seed(arg(a, 2n)), f1)
    IO.print("prefix: " ++ Nat.show(count) ++ " texts, " ++ Nat.show(Nat.sub(fails, f1)) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))
