import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Dec.bend as Dec
import ../Show.bend as Show

# Show.bend against an independent show built on glibc (hshow.c: the
# shortest digits found by printing at each precision and reading back), in
# one process:
#
#   bend test/ShowTest.bend -o s && ./s <count> <seed>
#
# First fixed cases (zeros, infinities, NaNs, powers of two and ten at the
# edges of both styles, the least subnormal and normal numbers, the
# greatest double, whole numbers past 2^53), then <count> drawn doubles:
# any bit pattern, a small integer over a power of two, a decimal text,
# a power of ten and its neighbours. Compares show and aeson with the
# oracle's; prints the first mismatches and the count; exits 1 on any.

def Machine.hshow(mode: U32, hi: U32, lo: U32) -> IO(String):
  import "./hshow.c"
  import "./hshow.js"

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def bit(+r: U32, +k: Nat) -> Bool:
  U32.is_eq(U32.and(U32.shrn(r, k), 1), 1)

def pick(+b: Bool, s: String) -> String:
  Bool.pick(String, b, s, "")

def pow2(k: Nat) -> D.F64:
  match k:
    case 0n:
      D.one()
    case 1n+p:
      +h = pow2(p)
      D.add(h, h)

def neg(+b: Bool, +x: D.F64) -> D.F64:
  Bool.pick(D.F64, b, D.neg(x), x)

def tie(+r1: U32, +r2: U32) -> D.F64:
  +n = U32.or(U32.and(r1, 1048575), 1)
  neg(bit(r2, 31n), D.div(D.of_nat(U32.to_nat(n)), pow2(U32.to_nat(U32.add(1, U32.mod(r2, 40))))))

def digits(+r: U32) -> String:
  U32.show(U32.shrn(r, U32.to_nat(U32.mod(r, 28))))

def text(+r1: U32, +r2: U32) -> D.F64:
  Dec.read(pick(bit(r1, 30n), "-") ++ digits(r2) ++ pick(bit(r1, 29n), "." ++ digits(next(r2))) ++ "e" ++ pick(bit(r1, 28n), "-") ++ U32.show(U32.mod(r1, Bool.pick(U32, bit(r1, 27n), 330, 25))))

def ten(+r1: U32, +r2: U32) -> D.F64:
  +k = U32.mod(r2, 40)
  +base = Dec.read(Bool.pick(String, bit(r1, 0n), "9.99999950000000", "9.9999995") ++ U32.show(U32.mod(U32.shrn(r1, 2n), 10)) ++ "e" ++ pick(bit(r1, 1n), "-") ++ U32.show(k))
  Bool.pick(D.F64, bit(r1, 5n), Dec.read("1e" ++ pick(bit(r1, 1n), "-") ++ U32.show(k)), base)

def pow10(k: Nat) -> D.F64:
  match k:
    case 0n:
      D.one()
    case 1n+p:
      D.mul(pow10(p), D.of_nat(10n))

# 10^k as a U32 (k to 9)
def cut(k: Nat) -> U32:
  match k:
    case 0n:
      1
    case 1n+p:
      U32.mul(10, cut(p))

# a decimal of up to 15 digits (often fewer: the high part is cut to 0 to
# 7 digits) over 10^k, k from 0 to 24, either sign: Show's short way (k
# to 22, and the two past it that must go the exact way), and with all 15
# digits the numbers just past what it takes (m 10^k from 2^50 on)
def few(+r1: U32, +r2: U32) -> D.F64:
  +a = U32.mod(U32.shrn(r1, 3n), cut(U32.to_nat(U32.mod(r1, 8))))
  +m = D.add(D.mul(D.of_u32(a), D.of_nat(100000000n)), D.of_u32(U32.mod(r2, 100000000)))
  neg(bit(r2, 31n), D.div(m, pow10(U32.to_nat(U32.mod(U32.shrn(r2, 8n), 25)))))

def double(+k: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 0:
      D.of_bits(r1, r2)
    case 1:
      tie(r1, r2)
    case 2:
      text(r1, r2)
    case 3:
      ten(r1, r2)
    case _:
      few(r1, r2)

def values() -> List<&2, String>:
  ["0", "-0", "1", "-1", "0.1", "-0.1", "0.5", "5", "10", "0.01", "0.09999999999999999", "9999999", "10000000", "12345678", "1e7", "1e8", "1e21", "1e22", "1e23", "9007199254740992", "9007199254740993", "18014398509481984", "1e300", "1e308", "1.7976931348623157e308", "2.2250738585072014e-308", "2.225073858507201e-308", "4.9406564584124654e-324", "1e-323", "1e-310", "0.30000000000000004", "1388.2130084863541", "0.15", "0.015", "1486.6", "1643", "13300", "1e-10", "1e-34", "123456789012345680000", "8.98846567431158e307", "1.1125369292536007e-308", "0.0001", "0.001", "inf", "-inf", "nan", "-nan", "2", "4", "1024", "0.25", "0.125", "1e15", "1e16", "1e17", "5e-324", "2.5", "100", "1000000", "1.5", "0.135", "0.000125", "9.999995", "9999999.5", "0.0999995", "99999.95", "1.000005", "1.000015", "123456.785", "0.099999", "-9999999.6", "0.005", "0.015", "0.0049999", "0.0995", "0.95", "0.05", "0.5", "1.5", "2.5", "0.45", "9.95e-7", "5e-7", "1.25e6", "1.35e6", "-0.001", "-0.0001", "999.995", "0.0009995"]

# mode 0 is show, 1 aeson's encode, 2 + d showGFloat (Just d)
def name_n(n: Nat) -> String:
  match n:
    case 0n:
      "show"
    case 1n:
      "aeson"
    case 2n+d:
      "gfloat " ++ Nat.show(d)

# 100 + d showFFloat (Just d), 200 + d showEFloat (Just d)
def name(+mode: U32) -> String:
  Bool.pick(String, U32.is_ge(mode, 200), "efloat " ++ U32.show(U32.sub(mode, 200)), Bool.pick(String, U32.is_ge(mode, 100), "ffloat " ++ U32.show(U32.sub(mode, 100)), name_n(U32.to_nat(mode))))

def report(+mode: U32, +x: D.F64, +mine: String, +theirs: String, +fails: Nat, ok: Bool) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 60n), IO.print("MISMATCH " ++ name(mode) ++ " " ++ H.bits(x) ++ " bend=[" ++ mine ++ "] oracle=[" ++ theirs ++ "]"), IO.pure(Unit, Unit{}))
        return Nat.add(fails, 1n)

def ours_n(n: Nat, +x: D.F64) -> String:
  match n:
    case 0n:
      Show.show(x)
    case 1n:
      Show.aeson(x)
    case 2n+d:
      Show.gfloat(d, x)

def ours.if(-A: Data, b: Bool, t: Unit -> A, e: Unit -> A) -> A:
  match b:
    case True{}:
      t(Unit{})
    case False{}:
      e(Unit{})

def ours(+mode: U32, +x: D.F64) -> String:
  ours.if(String, U32.is_ge(mode, 200), u => Show.efloat(U32.to_nat(U32.sub(mode, 200)), x), u => ours.if(String, U32.is_ge(mode, 100), v => Show.ffloat(U32.to_nat(U32.sub(mode, 100)), x), v => ours_n(U32.to_nat(mode), x)))

def one(+mode: U32, +x: D.F64, +fails: Nat) -> IO(Nat):
  +mine = ours(mode, x)
  do IO<Nat>:
    +theirs : String <- Machine.hshow(mode, D.word_hi(x), D.word_lo(x))
    report(mode, x, mine, theirs, fails, String.eq(mine, theirs))

def both(+x: D.F64, +fails: Nat) -> IO(Nat):
  do IO<Nat>:
    r : Nat <- one(0, x, fails)
    r1 : Nat <- one(1, x, r)
    r2 : Nat <- one(2, x, r1)
    r3 : Nat <- one(4, x, r2)
    r4 : Nat <- one(7, x, r3)
    r5 : Nat <- one(100, x, r4)
    r6 : Nat <- one(101, x, r5)
    r7 : Nat <- one(102, x, r6)
    r8 : Nat <- one(106, x, r7)
    r9 : Nat <- one(200, x, r8)
    r10 : Nat <- one(201, x, r9)
    one(205, x, r10)

def fixed(vs: List<&2, String>, +fails: Nat) -> IO(Nat):
  match vs:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+v, t}:
      do IO<Nat>:
        r : Nat <- both(Dec.read(v), fails)
        fixed(t, r)

def run(n: Nat, +s: U32, +fails: Nat) -> IO(Nat):
  match n:
    case 0n:
      IO.pure(Nat, fails)
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      do IO<Nat>:
        r : Nat <- both(double(U32.mod(s1, 5), s2, s3), fails)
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
    +f1 : Nat <- fixed(values(), 0n)
    IO.print("fixed: " ++ Nat.show(List.length(&2, String, values())) ++ " doubles, " ++ Nat.show(f1) ++ " mismatches")
    +fails : Nat <- run(count, seed(arg(a, 2n)), f1)
    IO.print("show: " ++ Nat.show(count) ++ " doubles, " ++ Nat.show(Nat.sub(fails, f1)) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))
