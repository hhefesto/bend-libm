import Base
import ../../bend-collections/src/math/f64.bend as D
import ../../bend-json/Double.bend as DB
import ../Hex.bend as H
import ../Fmt.bend as Fmt
import ../Dec.bend as Dec
import ../Float32.bend as F3
import ../Scan.bend as Scan

# Dec.strtof, Scan.f and Scan.i against the machine's strtof, sscanf %f and
# sscanf %i (glibc's), in one process:
#
#   bend test/ScanFTest.bend -o s && ./s <count> <seed>
#
# First a list of odd texts (ScanTest's, integers past int and long, bases,
# the float midpoints at the ends of the range), then <count> rounds, each
# with a drawn text (up to 12 codes from an alphabet weighted to the chars
# a number is made of) and a drawn float's midpoint with its neighbour,
# written exactly in decimal and in hexadecimal, and each also a little
# above and a little below it (with a sign for a negative float): where a
# second rounding of strtod's double would go wrong. For each text strtof
# (the float's bits, the codes taken), sscanf(s, "%f%n") (what it answers,
# the codes taken, the bits) and sscanf(s, "%i%n") (what it answers, the
# codes taken, the int). Prints the first mismatches and the count; exits 1
# on any.

type Machine.W is Data:
  Machine.W{hi: U32, lo: U32}

def Machine.stf(s: String, k: U32) -> IO(Machine.W):
  import "./sscanff.c"
  import "./sscanff.js"

def Machine.sf(s: String, k: U32) -> IO(Machine.W):
  import "./sscanff.c"
  import "./sscanff.js"

def Machine.si(s: String, k: U32) -> IO(Machine.W):
  import "./sscanff.c"
  import "./sscanff.js"

def Machine.libc2(k: U32) -> IO(Machine.W):
  import "./sscanff.c"
  import "./sscanff.js"

def first(w: Machine.W) -> U32:
  match w:
    case Machine.W{h, l}:
      h

def second(w: Machine.W) -> U32:
  match w:
    case Machine.W{h, l}:
      l

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def alphabet() -> List<&2, U32>:
  H.codes("0123456789012345678901234567890.....eeEppPxxX++--nNaAiIfFtTyY()  \t_bdz,")

def draw(n: Nat, +s: U32, +acc: List<&2, U32>) -> List<&2, U32>:
  match n:
    case 0n:
      acc
    case 1n+p:
      +s1 = next(s)
      +a = alphabet()
      +c = Maybe.default(&2, U32, List.get(&2, U32, a, U32.to_nat(U32.mod(s1, U32.from_nat(List.length(&2, U32, a))))), 48)
      draw(p, s1, c <> acc)

def odd() -> List<&2, String>:
  ["", " ", "\t\n", "1", "1e", "1e+", "1e-x", "1ex", "1E", "5e-", "00e", "1.5e3x", "1e5", "1.", ".5", ".", "+.", "-", "+", "--1", "+-1", "-e5", "e5", "1d5", "1,5", "1 2", " 7 8 ", "1\t-2", "0", "0x", "0X", "0x1", "0x1p", "0x1p3", "0x1P-3", "0xg", "0x.", "0x.p1", "0x1.8", "0x.8p1", "-0x1p-1074", "00x1", "0e", "0e1", "nan", "NaN", "-nan", "nan(", "nan()", "nan(12)", "nan(0x8)", "nan(0x7fffff)", "nan(0x400001)", "nan(1", "nan(a b)", "nanx", "na", "n", "inf", "INF", "-inf", "infin", "infinity", "Infinity", "infinityx", "infx", "inff", "in", "i", "1e400", "-1e-400", "4.9e-324", "1e39", "3.4028235e38", "3.4028236e38", "1e-46", "1.4e-45", "7e-46", "7.1e-46", "123456789012345678901234567890", "1e5 2e-3", "1e 2", "x 1", "3 x", "340282356779733661637539395458142568448", "340282356779733661637539395458142568447.9", "340282356779733661637539395458142568448.1", "-340282356779733661637539395458142568448", "0x1.ffffffp127", "0x1.fffffefp127", "0x1.ffffff1p127", "0x1p-150", "0x1.000001p-150", "0x0.fffffffp-150", "-0x1p-150", "0x1.8p-149", "0x1.4p-149", "0x1.cp-149", "16777217", "16777217.000000001", "16777216.999999999", "33554435", "0.1", "0.2", "0.3", "1.17549435e-38", "99999999999999999999", "-9223372036854775808", "-9223372036854775809", "9223372036854775807", "9223372036854775808", "4294967296", "4294967295", "2147483648", "-2147483649", "0x7fffffffffffffff", "0x8000000000000000", "0xffffffffffffffffff", "-0x80000000", "0777", "08", "09", "0x", "0xg", "0Xg", "+0x1F", "-0X1a", "- 1", "  -0", "0X1a", "00", "007", "+", "-x", "0x-1", "1x", "12abc", " \t 42", "0b101", "0B11", "0b2", "0b", "-0b1", "0b111111111111111111111111111111111", "0be438yY-8e", "0bx1"]

# ---- big naturals as text ----

def hex.digit(+d: Nat) -> U32:
  Bool.pick(U32, Nat.is_lt(d, 10n), U32.add(48, U32.from_nat(d)), U32.add(87, U32.from_nat(d)))

# the digits of q r (the division by b, at most 16) after them: acc,
# most significant first
def digits(fuel: Nat, d: DB.db.QR, +b: Nat, +acc: List<&2, U32>) -> List<&2, U32>:
  match fuel:
    case 0n:
      acc
    case 1n+p:
      match d:
        case DB.db.QR{+q, +r}:
          DB.db.if(List<&2, U32>, DB.db.n.is0(q), v => hex.digit(r) <> acc, v => digits(p, DB.db.n.divk(q, b), b, hex.digit(r) <> acc))

def dec.digits(+n: List<&2, Nat>, fuel: Nat, +acc: List<&2, U32>) -> List<&2, U32>:
  digits(fuel, DB.db.n.divk(n, 10n), 10n, acc)

def hex.digits(+n: List<&2, Nat>, fuel: Nat, +acc: List<&2, U32>) -> List<&2, U32>:
  digits(fuel, DB.db.n.divk(n, 16n), 16n, acc)

def zeros(n: Nat, +acc: List<&2, U32>) -> List<&2, U32>:
  match n:
    case 0n:
      acc
    case 1n+p:
      zeros(p, 48 <> acc)

# the digits ds with a point k places from the right
def pointed(+ds: List<&2, U32>, +k: Nat) -> List<&2, U32>:
  +l = List.length(&2, U32, ds)
  +ds1 = Bool.pick(List<&2, U32>, Nat.is_le(l, k), zeros(Nat.sub(Nat.add(k, 1n), l), ds), ds)
  +l1 = List.length(&2, U32, ds1)
  List.append(&2, U32, List.take(&2, U32, ds1, Nat.sub(l1, k)), 46 <> List.drop(&2, U32, ds1, Nat.sub(l1, k)))

# a 5^k
def mul5(k: Nat, +a: List<&2, Nat>) -> List<&2, Nat>:
  match k:
    case 0n:
      a
    case 1n+p:
      mul5(p, DB.db.n.mulk(a, 5n))

# q 2^e (e signed) exactly in decimal: below or at (d = 0), exactly (1),
# a little above (2)
def dec.text(+q: List<&2, Nat>, e: Dec.Pw, +d: U32) -> List<&2, U32>:
  match e:
    case Dec.Pw{+neg, +mag}:
      match neg:
        case True{}:
          +five = mul5(mag, q)
          +n1 = Bool.pick(List<&2, Nat>, U32.is_eq(d, 0), DB.db.n.sub(five, [1n]), five)
          +t = pointed(dec.digits(n1, 2000n, []), mag)
          Bool.pick(List<&2, U32>, U32.is_eq(d, 2), List.append(&2, U32, t, [48, 48, 49]), t)
        case False{}:
          +n = DB.db.n.shl(q, mag)
          +n1 = Bool.pick(List<&2, Nat>, U32.is_eq(d, 0), DB.db.n.sub(n, [1n]), n)
          +t = dec.digits(n1, 2000n, [])
          Bool.pick(List<&2, U32>, U32.is_eq(d, 0), List.append(&2, U32, t, H.codes(".99")), Bool.pick(List<&2, U32>, U32.is_eq(d, 2), List.append(&2, U32, t, H.codes(".01")), t))

def exp.text(e: Dec.Pw) -> List<&2, U32>:
  match e:
    case Dec.Pw{+neg, +mag}:
      Bool.pick(List<&2, U32>, neg, 45 <> dec.digits(DB.db.n.of(mag), 20n, []), dec.digits(DB.db.n.of(mag), 20n, []))

# (2q + d - 1) 2^(e - 1) in hexadecimal
def hex.text(+q: List<&2, Nat>, e: Dec.Pw, +d: U32) -> List<&2, U32>:
  +q2 = DB.db.n.shl(q, 1n)
  +m = Bool.pick(List<&2, Nat>, U32.is_eq(d, 0), DB.db.n.sub(q2, [1n]), Bool.pick(List<&2, Nat>, U32.is_eq(d, 2), DB.db.n.addk(q2, 1n), q2))
  List.append(&2, U32, H.codes("0x"), List.append(&2, U32, hex.digits(m, 2000n, []), 112 <> exp.text(Dec.pw.minus(e, Dec.Pw{False{}, 1n}))))

# a drawn float (w's sign and exponent at most 253) and its neighbour away
# from 0: their midpoint's texts, below, at and above it, in decimal and in
# hexadecimal
def mids(+w: U32) -> List<&2, String>:
  +w1 = U32.and(w, 2147483647)
  +e = U32.mod(U32.shrn(w1, 23n), 254)
  +v = U32.or(U32.and(w, 2155872255), U32.shln(e, 23n))
  +m = D.mul(D.add(F3.of_bits(v), F3.of_bits(U32.add(v, 1))), D.of_bits(1071644672, 0))
  +a = D.abs(m)
  +hi = D.word_hi(a)
  +q = Dec.bin.q(hi, D.word_lo(a))
  +pe = Dec.bin.e(hi)
  +sg = Bool.pick(List<&2, U32>, U32.is_eq(U32.and(w, 2147483648), 0), [], [45])
  [Fmt.string(List.append(&2, U32, sg, dec.text(q, pe, 0))), Fmt.string(List.append(&2, U32, sg, dec.text(q, pe, 1))), Fmt.string(List.append(&2, U32, sg, dec.text(q, pe, 2))), Fmt.string(List.append(&2, U32, sg, hex.text(q, pe, 0))), Fmt.string(List.append(&2, U32, sg, hex.text(q, pe, 1))), Fmt.string(List.append(&2, U32, sg, hex.text(q, pe, 2)))]

# ---- the checks ----

def got.bits(r: Dec.Got) -> U32:
  match r:
    case Dec.Got{+x, n}:
      F3.to_bits(x)

def got.n(r: Dec.Got) -> U32:
  match r:
    case Dec.Got{x, +n}:
      U32.from_nat(n)

def lf.code(r: Scan.Lf) -> U32:
  match r:
    case Scan.Eof{}:
      4294967295
    case Scan.Mismatch{}:
      0
    case Scan.Took{x, n}:
      1

def lf.n(r: Scan.Lf) -> U32:
  match r:
    case Scan.Took{x, +n}:
      U32.from_nat(n)
    case _:
      4294967295

def lf.bits(r: Scan.Lf) -> U32:
  match r:
    case Scan.Took{+x, n}:
      F3.to_bits(x)
    case _:
      0

def i.code(r: Scan.Ir) -> U32:
  match r:
    case Scan.EofI{}:
      4294967295
    case Scan.MismatchI{}:
      0
    case Scan.TookI{v, n}:
      1

def i.n(r: Scan.Ir) -> U32:
  match r:
    case Scan.TookI{v, +n}:
      U32.from_nat(n)
    case _:
      4294967295

def i.v(r: Scan.Ir) -> U32:
  match r:
    case Scan.TookI{+v, n}:
      v
    case _:
      0

# what the machine said: (answer, n) and the value
def took.ok(+c: U32, +n: U32, +v: U32, +mc: U32, +mn: U32, +mv: U32) -> Bool:
  Bool.and(U32.is_eq(c, mc), Bool.or(Bool.not(U32.is_eq(c, 1)), Bool.and(U32.is_eq(n, mn), U32.is_eq(v, mv))))

def report(+s: String, ok: Bool, +what: String, +fails: Nat) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 20n), IO.print("MISMATCH \"" ++ s ++ "\" " ++ what), IO.pure(Unit, Unit{}))
        IO.pure(Nat, Nat.add(fails, 1n))

def three(+a: U32, +b: U32, +c: U32) -> String:
  U32.show(a) ++ "/" ++ U32.show(b) ++ "/" ++ U32.show(c)

def check.at(+s: String, +cs: List<&2, U32>, +fails: Nat) -> IO(Nat):
  +g = Dec.strtof(cs)
  +rf = Scan.f(cs)
  +ri = Scan.i(cs)
  do IO<Nat>:
    +t : Machine.W <- Machine.stf(s, 0)
    +f0 : Machine.W <- Machine.sf(s, 0)
    +f1 : Machine.W <- Machine.sf(s, 1)
    +i0 : Machine.W <- Machine.si(s, 0)
    +i1 : Machine.W <- Machine.si(s, 1)
    a : Nat <- report(s, Bool.and(U32.is_eq(got.bits(g), first(t)), U32.is_eq(got.n(g), second(t))), "strtof: bend=" ++ U32.show(got.bits(g)) ++ "/" ++ U32.show(got.n(g)) ++ " glibc=" ++ U32.show(first(t)) ++ "/" ++ U32.show(second(t)), fails)
    b : Nat <- report(s, took.ok(lf.code(rf), lf.n(rf), lf.bits(rf), first(f0), second(f0), second(f1)), "%f: bend=" ++ three(lf.code(rf), lf.n(rf), lf.bits(rf)) ++ " glibc=" ++ three(first(f0), second(f0), second(f1)), a)
    report(s, took.ok(i.code(ri), i.n(ri), i.v(ri), first(i0), second(i0), second(i1)), "%i: bend=" ++ three(i.code(ri), i.n(ri), i.v(ri)) ++ " glibc=" ++ three(first(i0), second(i0), second(i1)), b)

# a hex run with a point and no hex digit ("0x.") anywhere: glibc 2.42
# reads 0 (Scan follows it), later ones fail it
def hexless.end(cs: List<&2, U32>) -> Bool:
  match cs:
    case Nil{}:
      True{}
    case Con{+c, t}:
      Bool.not(Scan.is.xdigit(c))

def hexless.here(cs: List<&2, U32>) -> Bool:
  match cs:
    case Con{48, Con{+x, Con{46, t}}}:
      Bool.and(U32.is_eq(Scan.lower(x), 120), hexless.end(t))
    case _:
      False{}

def hexless(cs: List<&2, U32>) -> Bool:
  match cs:
    case Nil{}:
      False{}
    case Con{+c, +t}:
      Bool.or(hexless.here(Con{c, t}), hexless(t))

def check(+newer: Bool, +s: String, +fails: Nat) -> IO(Nat):
  +cs = H.codes(s)
  Bool.pick(IO(Nat), Bool.and(newer, hexless(cs)), IO.pure(Nat, fails), check.at(s, cs, fails))

def list(ss: List<&2, String>, +newer: Bool, +fails: Nat) -> IO(Nat):
  match ss:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+s, t}:
      do IO<Nat>:
        f : Nat <- check(newer, s, fails)
        list(t, newer, f)

def run(n: Nat, +s: U32, +newer: Bool, +fails: Nat) -> IO(Nat):
  match n:
    case 0n:
      IO.pure(Nat, fails)
    case 1n+p:
      +s1 = next(s)
      +k = U32.to_nat(U32.mod(s1, 13))
      +s2 = next(s1)
      +text = Fmt.string(draw(k, s2, []))
      +s3 = next(s2)
      do IO<Nat>:
        f : Nat <- check(newer, text, fails)
        f2 : Nat <- list(mids(s3), newer, f)
        run(p, next(s3), newer, f2)

def args2(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> args2(t)

def arg(+args: List<&2, String>, n: Nat) -> String:
  Maybe.default(&2, String, List.get(&2, String, args, n), "")

def libc.newer(v: Machine.W) -> Bool:
  match v:
    case Machine.W{+major, +minor}:
      Bool.or(U32.is_lt(2, major), Bool.and(U32.is_eq(major, 2), U32.is_lt(42, minor)))

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    +count : Nat = U32.to_nat(Maybe.default(&2, U32, U32.read(arg(a, 1n)), 0))
    v : Machine.W <- Machine.libc2(0)
    +newer : Bool = libc.newer(v)
    IO.print(Bool.pick(String, newer, "glibc past 2.42: hex runs with no digit (0x.) not compared", "glibc 2.42"))
    +f1 : Nat <- list(odd(), newer, 0n)
    IO.print("odd: " ++ Nat.show(List.length(&2, String, odd())) ++ " texts, " ++ Nat.show(f1) ++ " mismatches")
    +fails : Nat <- run(count, Maybe.default(&2, U32, U32.read(arg(a, 2n)), 1), newer, f1)
    IO.print("scanf: " ++ Nat.show(count) ++ " rounds (a drawn text, 6 midpoint texts), " ++ Nat.show(Nat.sub(fails, f1)) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))
