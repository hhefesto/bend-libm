import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Dec.bend as Dec
import ../Fmt.bend as Fmt
import ../Delphi.bend as Dp

# Delphi.bend against the same rule written in C on glibc's digits
# (test/delphi.c), in one process:
#
#   bend test/DelphiTest.bend -o d && ./d <count> <seed>
#
# First the texts the rule must give, by hand (FloatToStr's two styles and
# their edges, FormatFloat's cut and its ties, zero, the signs, NAN and
# INF); then fixed values under FloatToStr and FormatFloat of one to six
# decimals against the C; then <count> drawn ones: a mode and a double (any
# bit pattern; a small odd integer over a power of two, whose decimal
# digits end in 5, so that the cut falls on a tie; a decimal text read with
# strtod's rounding; a power of ten and its neighbours). Prints the first
# mismatches and the counts; exits 1 on any.
#
# What it does not say: that Delphi's RTL gives these texts (it was not at
# hand; Delphi.bend's header says what the rule is taken from).

def Machine.delphi(mode: U32, hi: U32, lo: U32) -> IO(String):
  import "./delphi.c"
  import "./delphi.js"

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def bit(+r: U32, +k: Nat) -> Bool:
  U32.is_eq(U32.and(U32.shrn(r, k), 1), 1)

def pick(+b: Bool, s: String) -> String:
  Bool.pick(String, b, s, "")

# mode 0: FloatToStr; d from 1 to 99: FormatFloat of "0." and d times
# "#"; 100 + p: FloatToStrF's ffGeneral with p digits; 200 + d:
# FormatFloat of "0.", d times "0" and "E+0"; 300 + d: FloatToStrF's
# ffFixed with 15 digits and d decimals ("past" where fixed.fits says it
# is not that rule's)
# (a match, not Bool.pick: Bool.pick takes both branches, and a mode
# below 200 less 200 is a huge number of zeros)
def mine.by(+kind: U32, +mode: U32, +x: D.F64) -> List<&2, U32>:
  match kind:
    case 0:
      Dp.float.to.str(x)
    case 1:
      Dp.format.float(U32.to_nat(mode), x)
    case 2:
      Dp.float.to.str.f(U32.to_nat(U32.sub(mode, 100)), x)
    case 3:
      Dp.format.float.e(U32.to_nat(U32.sub(mode, 200)), x)
    case _:
      +d = U32.to_nat(U32.sub(mode, 300))
      Bool.pick(List<&2, U32>, Dp.fixed.fits(15n, d, x), Dp.float.to.str.fixed(15n, d, x), H.codes("past"))

def mine.cs(+mode: U32, +x: D.F64) -> List<&2, U32>:
  +kind = Bool.pick(U32, U32.is_eq(mode, 0), 0, Bool.pick(U32, U32.is_le(300, mode), 4, Bool.pick(U32, U32.is_le(200, mode), 3, Bool.pick(U32, U32.is_lt(100, mode), 2, 1))))
  mine.by(kind, mode, x)

def mine(+mode: U32, +x: D.F64) -> String:
  Fmt.string(mine.cs(mode, x))

# ---- doubles ----

def pow2(k: Nat) -> D.F64:
  match k:
    case 0n:
      D.one()
    case 1n+p:
      +h = pow2(p)
      D.add(h, h)

def neg(+b: Bool, +x: D.F64) -> D.F64:
  Bool.pick(D.F64, b, D.neg(x), x)

# an odd number below 2^20 over 2^j, j from 1 to 40: ends in a 5
def tie(+r1: U32, +r2: U32) -> D.F64:
  +n = U32.or(U32.and(r1, 1048575), 1)
  neg(bit(r2, 31n), D.div(D.of_nat(U32.to_nat(n)), pow2(U32.to_nat(U32.add(1, U32.mod(r2, 40))))))

def digits(+r: U32) -> String:
  U32.show(U32.shrn(r, U32.to_nat(U32.mod(r, 28))))

# d.ddde+-k as strtod reads it
def text(+r1: U32, +r2: U32) -> D.F64:
  Dec.read(pick(bit(r1, 30n), "-") ++ digits(r2) ++ pick(bit(r1, 29n), "." ++ digits(next(r2))) ++ "e" ++ pick(bit(r1, 28n), "-") ++ U32.show(U32.mod(r1, Bool.pick(U32, bit(r1, 27n), 330, 25))))

# 10^k, and 9.99...95 times it (a carry into a new digit at the cut)
def ten(+r1: U32, +r2: U32) -> D.F64:
  +k = U32.mod(r2, 40)
  +base = Dec.read(Bool.pick(String, bit(r1, 0n), "9.99999999999999950000", "9.9995") ++ U32.show(U32.mod(U32.shrn(r1, 2n), 10)) ++ "e" ++ pick(bit(r1, 1n), "-") ++ U32.show(k))
  Bool.pick(D.F64, bit(r1, 5n), Dec.read("1e" ++ pick(bit(r1, 1n), "-") ++ U32.show(k)), base)

def double(+k: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 0:
      D.of_bits(r1, r2)
    case 1:
      tie(r1, r2)
    case 2:
      text(r1, r2)
    case _:
      ten(r1, r2)

# ---- by hand ----

type Known is Data:
  Known{mode: U32, value: String, text: String}

def known() -> List<&2, Known>:
  [Known{0, "0", "0"}, Known{0, "-0", "0"}, Known{0, "1", "1"}, Known{0, "-1.5", "-1.5"}, Known{0, "0.1", "0.1"},
   Known{0, "3.3000000000000003", "3.3"}, Known{0, "2.0999999999999996", "2.1"}, Known{0, "0.30000000000000004", "0.3"},
   Known{0, "123456789.123456789", "123456789.123457"}, Known{0, "999999999999999", "999999999999999"},
   Known{0, "1e15", "1E15"}, Known{0, "1.5e15", "1.5E15"}, Known{0, "999999999999999.9", "1E15"},
   Known{0, "0.0001", "0.0001"}, Known{0, "0.00001", "1E-5"}, Known{0, "0.000099999999999999999", "0.0001"}, Known{0, "0.00009999", "9.999E-5"},
   Known{0, "1.25e-7", "1.25E-7"}, Known{0, "1e300", "1E300"}, Known{0, "-1e-300", "-1E-300"},
   Known{0, "0.33333333333333333", "0.333333333333333"}, Known{0, "0.66666666666666666", "0.666666666666667"},
   Known{0, "nan", "NAN"}, Known{0, "inf", "INF"}, Known{0, "-inf", "-INF"},
   Known{3, "0", "0"}, Known{3, "-0", "0"}, Known{3, "3", "3"}, Known{3, "1.2345678", "1.235"}, Known{3, "0.0004", "0"},
   Known{3, "-0.0004", "0"}, Known{3, "0.0005", "0.001"}, Known{3, "0.9995", "1"}, Known{3, "0.99949", "0.999"},
   Known{3, "14.5", "14.5"}, Known{3, "9.9996", "10"}, Known{3, "-2.5", "-2.5"}, Known{3, "1e17", "100000000000000000"},
   Known{3, "1.5e18", "1.5E18"}, Known{3, "1e20", "1E20"}, Known{3, "123456789012345678", "123456789012346000"},
   Known{4, "0.03125", "0.0313"}, Known{4, "-0.123456", "-0.1235"}, Known{4, "12345.67895", "12345.6789"}, Known{4, "12345.67896", "12345.679"},
   Known{4, "0.00005", "0.0001"}, Known{4, "0.00004999", "0"}, Known{4, "2", "2"}, Known{4, "nan", "NAN"},
   Known{1, "0.25", "0.3"}, Known{1, "0.05", "0.1"}, Known{1, "0.04", "0"}, Known{6, "1e-7", "0"}, Known{6, "0.00000051", "0.000001"}, Known{6, "0.0000005", "0"},
   Known{108, "1385.25", "1385.25"}, Known{108, "-3.5", "-3.5"}, Known{108, "0", "0"}, Known{108, "-0", "0"},
   Known{108, "1234.567891", "1234.5679"}, Known{108, "12345678.5", "12345679"}, Known{108, "99999999", "99999999"},
   Known{108, "99999999.5", "1E8"}, Known{108, "100000000", "1E8"}, Known{108, "123456789", "1.2345679E8"},
   Known{108, "0.0001", "0.0001"}, Known{108, "0.00001234", "1.234E-5"}, Known{108, "0.1", "0.1"}, Known{108, "1.00000006", "1.0000001"},
   Known{108, "nan", "NAN"}, Known{108, "-inf", "-INF"},
   Known{206, "0", "0.000000E+0"}, Known{206, "-0", "0.000000E+0"}, Known{206, "2", "2.000000E+0"}, Known{206, "-0.001357012", "-1.357012E-3"},
   Known{206, "1e10", "1.000000E+10"}, Known{206, "-1e10", "-1.000000E+10"}, Known{206, "1.23456751", "1.234568E+0"}, Known{206, "9.99999951", "1.000000E+1"},
   Known{206, "123456789", "1.234568E+8"}, Known{206, "1e-300", "1.000000E-300"}, Known{206, "0.5", "5.000000E-1"}, Known{206, "inf", "INF"},
   Known{200, "3.7", "4E+0"}, Known{201, "0.25", "2.5E-1"},
   Known{302, "1385.125", "1385.13"}, Known{302, "1395.555", "1395.56"}, Known{302, "1000", "1000.00"}, Known{302, "0", "0.00"},
   Known{302, "-0", "0.00"}, Known{302, "-0.004", "0.00"}, Known{302, "-0.005", "-0.01"}, Known{302, "0.05", "0.05"},
   Known{302, "1234.56789", "1234.57"}, Known{302, "123456789012345", "123456789012345.00"}, Known{302, "999999999999999.9", "past"},
   Known{302, "1234567890123456", "past"}, Known{302, "1e20", "past"}, Known{302, "2e12", "2000000000000.00"}, Known{302, "-inf", "-INF"},
   Known{300, "2.5", "3"}, Known{300, "0.4", "0"}, Known{306, "3.14159265", "3.141593"}, Known{306, "1e-7", "0.000000"}]

def hand.go(ks: List<&2, Known>, +fails: Nat) -> IO(Nat):
  match ks:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{Known{+mode, +value, +text}, t}:
      +got = mine(mode, Dec.read(value))
      +ok = String.eq(got, text)
      do IO<Nat>:
        Bool.pick(IO(Unit), ok, IO.pure(Unit, Unit{}), IO.print("MISMATCH by hand, mode " ++ U32.show(mode) ++ " " ++ value ++ " bend=[" ++ got ++ "] expected=[" ++ text ++ "]"))
        hand.go(t, Bool.pick(Nat, ok, fails, Nat.add(fails, 1n)))

# ---- against the C ----

def values() -> List<&2, String>:
  ["0", "-0", "1", "-1", "0.5", "1.5", "2.5", "0.125", "0.375", "9.5", "99.5", "999999.5", "9999995", "0.0001", "0.00001", "0.000099999995", "0.00009999995", "123456", "1234567", "999999", "9999999", "1e100", "1e-100", "1e15", "1e14", "999999999999999", "9999999999999995", "1e18", "9.99999999999999e17", "1e19", "1e-5", "9.9999999999999995e-6", "1e-4", "4.9e-324", "1.7976931348623157e308", "2.2250738585072014e-308", "0.1", "0.2", "0.3", "0.7", "3.3000000000000003", "14.9997", "15", "0.0005", "0.00049999", "1.0005", "2.0005", "nan", "inf", "-inf"]

def modes() -> List<&2, U32>:
  [0, 1, 2, 3, 4, 5, 6, 101, 108, 115, 200, 203, 206, 300, 302, 306]

def report(+mode: U32, +x: D.F64, +got: String, +theirs: String, +fails: Nat, ok: Bool) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 60n), IO.print("MISMATCH mode " ++ U32.show(mode) ++ " " ++ H.bits(x) ++ " bend=[" ++ got ++ "] c=[" ++ theirs ++ "]"), IO.pure(Unit, Unit{}))
        return Nat.add(fails, 1n)

def one(+mode: U32, +x: D.F64, +fails: Nat) -> IO(Nat):
  +got = mine(mode, x)
  do IO<Nat>:
    +theirs : String <- Machine.delphi(mode, D.word_hi(x), D.word_lo(x))
    report(mode, x, got, theirs, fails, String.eq(got, theirs))

def fixed.v(+mode: U32, vs: List<&2, String>, +fails: Nat) -> IO(Nat):
  match vs:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+v, t}:
      do IO<Nat>:
        r : Nat <- one(mode, Dec.read(v), fails)
        r2 : Nat <- one(mode, D.neg(Dec.read(v)), r)
        fixed.v(mode, t, r2)

def fixed(ms: List<&2, U32>, +fails: Nat) -> IO(Nat):
  match ms:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+m, t}:
      do IO<Nat>:
        r : Nat <- fixed.v(m, values(), fails)
        fixed(t, r)

# a mode drawn: FloatToStr and FormatFloat of 1 to 6 decimals, ffGeneral
# of 1 to 15 digits, the scientific FormatFloat of 0 to 14 decimals,
# ffFixed of 0 to 6 decimals
def mode.of(+r: U32) -> U32:
  +k = U32.mod(r, 4)
  +q = U32.div(r, 4)
  Bool.pick(U32, U32.is_eq(k, 0), U32.mod(q, 7), Bool.pick(U32, U32.is_eq(k, 1), U32.add(101, U32.mod(q, 15)), Bool.pick(U32, U32.is_eq(k, 2), U32.add(200, U32.mod(q, 15)), U32.add(300, U32.mod(q, 7)))))

def run(n: Nat, +s: U32, +fails: Nat) -> IO(Nat):
  match n:
    case 0n:
      IO.pure(Nat, fails)
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      +s4 = next(s3)
      do IO<Nat>:
        r : Nat <- one(mode.of(s1), double(U32.mod(s2, 4), s3, s4), fails)
        run(p, s4, r)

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
    +f0 : Nat <- hand.go(known(), 0n)
    IO.print("by hand: " ++ Nat.show(List.length(&2, Known, known())) ++ " cases, " ++ Nat.show(f0) ++ " mismatches")
    +f1 : Nat <- fixed(modes(), f0)
    IO.print("fixed: " ++ Nat.show(Nat.mul(Nat.mul(2n, List.length(&2, U32, modes())), List.length(&2, String, values()))) ++ " cases, " ++ Nat.show(Nat.sub(f1, f0)) ++ " mismatches")
    +fails : Nat <- run(count, seed(arg(a, 2n)), f1)
    IO.print("delphi: " ++ Nat.show(count) ++ " cases, " ++ Nat.show(Nat.sub(fails, f1)) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))
