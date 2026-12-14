import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Dec.bend as Dec
import ../Fmt.bend as Fmt

# Fmt.bend against the machine's snprintf (glibc's), in one process:
#
#   bend test/FmtTest.bend -o f && ./f <count> <seed>
#
# First a list of fixed cases (zeros, infinities, NaNs of both signs, ties
# at the last digit, carries into a new digit, %g at the edges of its two
# styles, the directives Spectra's writers use), then <count> drawn ones: a
# directive (flags, width, precision or none, one of e f g E F G) and a
# double (any bit pattern; a small integer over a power of two, whose
# decimal digits end in 5, so that the precision cuts at a tie; a decimal
# text read with strtod's rounding; a power of ten and its neighbours).
# Compares the two texts; prints the first mismatches and the count; exits
# 1 on any.

def Machine.snprintf(spec: String, hi: U32, lo: U32) -> IO(String):
  import "./snprintf.c"
  import "./snprintf.js"

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def bit(+r: U32, +k: Nat) -> Bool:
  U32.is_eq(U32.and(U32.shrn(r, k), 1), 1)

def pick(+b: Bool, s: String) -> String:
  Bool.pick(String, b, s, "")

# ---- directives ----

def conv(+r: U32) -> String:
  match r:
    case 0:
      "e"
    case 1:
      "f"
    case 2:
      "g"
    case 3:
      "E"
    case 4:
      "F"
    case _:
      "G"

def prec(+r: U32) -> String:
  Bool.pick(String, bit(r, 0n), "", "." ++ Bool.pick(String, bit(r, 1n), "", U32.show(Bool.pick(U32, bit(r, 2n), U32.mod(U32.shrn(r, 3n), 41), U32.mod(U32.shrn(r, 3n), 18)))))

def width(+r: U32) -> String:
  Bool.pick(String, bit(r, 0n), U32.show(U32.add(1, U32.mod(U32.shrn(r, 1n), 30))), "")

def directive(+r: U32) -> String:
  "%" ++ pick(bit(r, 0n), "-") ++ pick(bit(r, 1n), "+") ++ pick(bit(r, 2n), " ") ++ pick(bit(r, 3n), "#") ++ pick(bit(r, 4n), "0") ++ width(U32.shrn(r, 5n)) ++ prec(U32.shrn(r, 12n)) ++ conv(U32.mod(U32.shrn(r, 26n), 6))

# ---- doubles ----

# 2^k for k below 1024 (exact)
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

# 10^k, 10^k - one ulp, 10^k less a hair (9.9999995 and its kin)
def ten(+r1: U32, +r2: U32) -> D.F64:
  +k = U32.mod(r2, 40)
  +base = Dec.read(Bool.pick(String, bit(r1, 0n), "9.99999950000000", "9.9999995") ++ U32.show(U32.mod(U32.shrn(r1, 2n), 10)) ++ "e" ++ pick(bit(r1, 1n), "-") ++ U32.show(k))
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

# ---- fixed cases ----

def specs() -> List<&2, String>:
  ["%g", "%9.6g", "%11.6f", "%.17g", "%e", "%f", "%.0f", "%.0e", "%#.0f", "%#.0e", "%#g", "%.0g", "%#.0g", "%G", "%E", "%F", "%010.3f", "%-10.3e", "%+g", "% g", "%+ g", "%08g", "%-08g", "%.20e", "%.40f", "%.30g"]

def values() -> List<&2, String>:
  ["0", "-0", "1", "-1", "0.5", "1.5", "2.5", "0.125", "0.375", "9.5", "99.5", "999999.5", "9999995", "0.0001", "0.00001", "0.000099999995", "0.00009999995", "123456", "1234567", "999999", "9999999", "1e100", "1e-100", "1e308", "1.7976931348623157e308", "2.2250738585072014e-308", "4.9406564584124654e-324", "1486.6", "284.35", "-0.61", "1e15", "1e16", "1e17", "0.1", "0.3", "inf", "-inf", "nan", "-nan", "100", "1e5", "1e6", "123.456", "0.000123456", "5e-5", "4.5e-5"]

# ---- comparing ----

def report(+spec: String, +x: D.F64, +mine: String, +theirs: String, +fails: Nat, ok: Bool) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 60n), IO.print("MISMATCH " ++ spec ++ " " ++ H.bits(x) ++ " bend=[" ++ mine ++ "] glibc=[" ++ theirs ++ "]"), IO.pure(Unit, Unit{}))
        return Nat.add(fails, 1n)

def one(+spec: String, +x: D.F64, +fails: Nat) -> IO(Nat):
  +mine = Fmt.format(Fmt.spec(spec), x)
  do IO<Nat>:
    +theirs : String <- Machine.snprintf(spec, D.word_hi(x), D.word_lo(x))
    report(spec, x, mine, theirs, fails, String.eq(mine, theirs))

def fixed.v(+spec: String, vs: List<&2, String>, +fails: Nat) -> IO(Nat):
  match vs:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+v, t}:
      do IO<Nat>:
        r : Nat <- one(spec, Dec.read(v), fails)
        fixed.v(spec, t, r)

def fixed(ss: List<&2, String>, +fails: Nat) -> IO(Nat):
  match ss:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+s, t}:
      do IO<Nat>:
        r : Nat <- fixed.v(s, values(), fails)
        fixed(t, r)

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
        r : Nat <- one(directive(s1), double(U32.mod(s2, 4), s3, s4), fails)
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
    +f1 : Nat <- fixed(specs(), 0n)
    IO.print("fixed: " ++ Nat.show(Nat.mul(List.length(&2, String, specs()), List.length(&2, String, values()))) ++ " cases, " ++ Nat.show(f1) ++ " mismatches")
    +fails : Nat <- run(count, seed(arg(a, 2n)), f1)
    IO.print("fmt: " ++ Nat.show(count) ++ " cases, " ++ Nat.show(Nat.sub(fails, f1)) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))
