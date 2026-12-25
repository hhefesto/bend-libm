import Base
import ../../bend-collections/src/math/f64.bend as D
import ../../bend-json/Double.bend as DB
import ../Hex.bend as H
import ../Dec.bend as Dec

# Dec.bend against the machine's strtod (glibc's), in one process:
#
#   bend test/DecTest.bend -o d && ./d <count> <seed>
#
# First a list of odd texts (signs, zeros, inf and nan, texts that are not
# numbers, the edges of the range, famous hard cases, the short way's
# edges: 2^53, 10^22), then <count> drawn
# ones: digits at random with a point and an exponent anywhere in the
# range, a few digits with an exponent at the ends of the range, and the
# exact decimals of random doubles (subnormals and the top of the range
# too, and past it), of the points halfway between a double and the next (a
# tie, the even one wins) and of texts a hair above and below such a point.
# Compares Dec.parse's answer with strtod's bit for bit (a text strtod does
# not read whole is None); prints the first mismatches and the count; exits
# 1 on any.

type Machine.W is Data:
  Machine.W{hi: U32, lo: U32}

def Machine.strtod(s: String) -> IO(Machine.W):
  import "./strtod.c"
  import "./strtod.js"

# ---- a xorshift generator ----

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

# ---- big naturals as text ----

def show.q(d: DB.db.QR) -> List<&2, Nat>:
  match d:
    case DB.db.QR{+q, +r}:
      q

def show.r(d: DB.db.QR) -> U32:
  match d:
    case DB.db.QR{+q, +r}:
      U32.add(48, U32.from_nat(r))

# (f steps at most; acc once a is 0)
def show.go(f: Nat, +a: List<&2, Nat>, +acc: String) -> String:
  match f:
    case 0n:
      acc
    case 1n+g:
      +d = DB.db.n.divk(a, 10n)
      Bool.pick(String, DB.db.n.is0(a), acc, show.go(g, show.q(d), SCon{Chr{show.r(d)}, acc}))

# a's decimal digits (a 16-bit limb is under 5 of them)
def show(+a: List<&2, Nat>) -> String:
  Bool.pick(String, DB.db.n.is0(a), "0", show.go(Nat.add(Nat.mul(List.length(&2, Nat, a), 5n), 1n), a, ""))

def pow5(n: Nat) -> List<&2, Nat>:
  match n:
    case 0n:
      [1n]
    case 1n+p:
      DB.db.n.mulk(pow5(p), 5n)

def take(n: Nat, s: String) -> String:
  match n:
    case 0n:
      ""
    case 1n+p:
      match s:
        case SNil{}:
          ""
        case SCon{h, t}:
          SCon{h, take(p, t)}

def drop(n: Nat, s: String) -> String:
  match n:
    case 0n:
      s
    case 1n+p:
      match s:
        case SNil{}:
          ""
        case SCon{h, t}:
          drop(p, t)

def len(s: String) -> Nat:
  match s:
    case SNil{}:
      0n
    case SCon{h, t}:
      Nat.add(1n, len(t))

def bit(+r: U32, +k: Nat) -> Bool:
  U32.is_eq(U32.and(U32.shrn(r, k), 1), 1)

def word(+w: U32) -> List<&2, Nat>:
  DB.db.n.of(U32.to_nat(w))

# ---- the texts ----

def sign(+r: U32) -> String:
  Bool.pick(String, bit(r, 0n), "-", Bool.pick(String, bit(r, 1n), "+", ""))

# digits at random (1 to 4 words' worth), leading zeros now and then, a
# point somewhere or none, and an exponent e (an e or an E, a + now and
# then), its magnitude mag, negative or not, unless bare (then none)
def digits(+r1: U32, +r2: U32, +r3: U32, +r4: U32, +r5: U32, +mag: Nat, +bare: Bool) -> String:
  +n = U32.mod(r1, 4)
  +w = DB.db.n.add(DB.db.n.shl(word(Bool.pick(U32, U32.is_ge(n, 3), r4, 0)), 96n), DB.db.n.add(DB.db.n.shl(word(Bool.pick(U32, U32.is_ge(n, 2), r3, 0)), 64n), DB.db.n.add(DB.db.n.shl(word(Bool.pick(U32, U32.is_ge(n, 1), r2, 0)), 32n), word(U32.shrn(r5, U32.to_nat(U32.mod(r1, 29)))), 0n), 0n), 0n)
  +ds = Bool.pick(String, bit(r1, 5n), "00", "") ++ show(w)
  +p = Nat.mod(U32.to_nat(U32.shrn(r1, 8n)), Nat.add(len(ds), 1n))
  +body = Bool.pick(String, bit(r1, 6n), take(p, ds) ++ "." ++ drop(p, ds), ds)
  +e = Bool.pick(String, bit(r1, 7n), "e", "E")
  +esign = Bool.pick(String, bit(r1, 20n), "-", Bool.pick(String, bit(r1, 21n), "+", ""))
  sign(U32.shrn(r1, 22n)) ++ body ++ Bool.pick(String, bare, "", e ++ esign ++ Nat.show(mag))

# (-1)^? q 2^(ep - 1075) as text (exact: q 5^k e-k when the power is
# negative)
# (int: ep at least 1075, k = 1075 - ep otherwise)
def exact.at(+q: List<&2, Nat>, +ep: Nat, +k: Nat, int: Bool) -> String:
  match int:
    case True{}:
      show(DB.db.n.shl(q, Nat.sub(ep, 1075n)))
    case False{}:
      show(DB.db.n.mul(q, pow5(k))) ++ "e-" ++ Nat.show(k)

def exact(+q: List<&2, Nat>, +ep: Nat) -> String:
  exact.at(q, ep, Nat.sub(1075n, ep), Nat.is_ge(ep, 1075n))

# n with something below it or above it: n's last digit place widened by
# one, the digit 1 (above) or n - 1 then 9 (below), for an integer n or one
# with an e-k
def hair.at(+q: List<&2, Nat>, +ep: Nat, +k: Nat, int: Bool, up: Bool) -> String:
  match int up:
    case True{} True{}:
      show(DB.db.n.shl(q, Nat.sub(ep, 1075n))) ++ ".1"
    case True{} False{}:
      show(DB.db.n.sub(DB.db.n.shl(q, Nat.sub(ep, 1075n)), [1n])) ++ ".9"
    case False{} True{}:
      show(DB.db.n.mul(q, pow5(k))) ++ "1e-" ++ Nat.show(Nat.add(k, 1n))
    case False{} False{}:
      show(DB.db.n.sub(DB.db.n.mulk(DB.db.n.mul(q, pow5(k)), 10n), [1n])) ++ "e-" ++ Nat.show(Nat.add(k, 1n))

def hair(+q: List<&2, Nat>, +ep: Nat, up: Bool) -> String:
  hair.at(q, ep, Nat.sub(1075n, ep), Nat.is_ge(ep, 1075n), up)

# a double's significand q (with its hidden bit) and exponent field ef
# (1 for a subnormal's 0): x = q 2^(ef - 1075); the point halfway to the
# next one is (2q + 1) 2^(ef - 1076)
def near(+q: List<&2, Nat>, +ef: Nat, +v: U32) -> String:
  match v:
    case 0:
      exact(q, ef)
    case 1:
      exact(DB.db.n.addk(DB.db.n.shl(q, 1n), 1n), Nat.sub(ef, 1n))
    case 2:
      hair(DB.db.n.addk(DB.db.n.shl(q, 1n), 1n), Nat.sub(ef, 1n), True{})
    case _:
      hair(DB.db.n.addk(DB.db.n.shl(q, 1n), 1n), Nat.sub(ef, 1n), False{})

# a double's text: fields from r2 (high word) and r3 (low), the exponent
# field as mode says (0 at random, 1 low: subnormals and the smallest
# normals, 2 high: the top of the range, and 2047, numbers from 2^1024 to
# 2^1025 as if the field went on; there, half the time, the fraction's top
# 20 bits 0), variant v (0 the double, 1 its halfway point, 2 a hair above
# it, 3 a hair below)
def double(+mode: U32, +r1: U32, +r2: U32, +r3: U32, +v: U32) -> String:
  +f = U32.and(U32.shrn(r2, 20n), 2047)
  +ef = Bool.pick(U32, U32.is_eq(mode, 1), U32.mod(r1, 3), Bool.pick(U32, U32.is_eq(mode, 2), U32.add(2044, U32.mod(r1, 4)), Bool.pick(U32, U32.is_eq(f, 2047), 2046, f)))
  +top = Bool.pick(U32, Bool.and(U32.is_eq(mode, 2), bit(r1, 10n)), 0, U32.and(r2, 1048575))
  +frac = DB.db.n.add(DB.db.n.shl(word(top), 32n), word(r3), 0n)
  +q = Bool.pick(List<&2, Nat>, U32.is_eq(ef, 0), frac, DB.db.n.add(DB.db.n.shl([1n], 52n), frac, 0n))
  sign(U32.shrn(r1, 4n)) ++ near(q, Nat.max(U32.to_nat(ef), 1n), v)

# a few digits (1 to 4) and an exponent near the ends of the range: 10^295
# to 10^312 up, 10^-318 to 10^-345 down (subnormals and their end)
def edge(+r1: U32, +r2: U32) -> String:
  +m = U32.mod(r2, Bool.pick(U32, bit(r1, 0n), 10, Bool.pick(U32, bit(r1, 1n), 100, 10000)))
  +up = bit(r1, 2n)
  sign(U32.shrn(r1, 3n)) ++ U32.show(m) ++ Bool.pick(String, up, "e" ++ Nat.show(Nat.add(295n, U32.to_nat(U32.mod(U32.shrn(r1, 8n), 18)))), "e-" ++ Nat.show(Nat.add(318n, U32.to_nat(U32.mod(U32.shrn(r1, 8n), 28)))))

def text(+k: U32, +r1: U32, +r2: U32, +r3: U32, +r4: U32, +r5: U32) -> String:
  match k:
    case 0:
      digits(r1, r2, r3, r4, r5, U32.to_nat(U32.mod(r5, 360)), bit(r1, 25n))
    case 1:
      digits(r1, r2, r3, r4, r5, Nat.add(280n, U32.to_nat(U32.mod(r5, 140))), False{})
    case 2:
      double(0, r1, r2, r3, 0)
    case 3:
      double(0, r1, r2, r3, 1)
    case 4:
      double(0, r1, r2, r3, 2)
    case 5:
      double(0, r1, r2, r3, 3)
    case 6:
      double(1, r1, r2, r3, U32.mod(r4, 4))
    case 7:
      double(2, r1, r2, r3, U32.mod(r4, 4))
    case 8:
      edge(r1, r2)
    case _:
      digits(U32.and(r1, 4294967293), r2, r3, r4, r5, U32.to_nat(U32.mod(r4, 31)), bit(r1, 25n))

def odd() -> List<&2, String>:
  ["0", "-0", "+0", "0.0", "-0.0e-999", "0e999999999999", "000.000e+0", "1e999999999999", "-1e999999999999", "1e-999999999999", "inf", "-inf", "INF", "Infinity", "-infinity", "+InFiNiTy", "nan", "-nan", "NaN", "+nan", ".5", "5.", "-.5e1", "+1.e-1", "1e", "1e+", "1e-", "e5", ".", "-", "+", "", "1.2.3", "1e5.5", "--1", "+-1", "1x", "infinit", "infinityy", "nanx", "1 ", "0.1", "0.3", "1", "-1", "9007199254740993", "9007199254740995", "9007199254740993.0000000000000000000000001", "4.9406564584124654e-324", "2.4703282292062327e-324", "2.4703282292062328e-324", "2.47032822920623272088e-324", "2.4703282292062327208828439643411068618252990130716238221279284125033775364e-324", "2.4703282292062327208828439643411068618252990130716238221279284125033775364510113496891e-324", "1e-400", "2.2250738585072011e-308", "2.2250738585072012e-308", "2.2250738585072014e-308", "1.7976931348623157e308", "1.7976931348623158e308", "1.7976931348623159e308", "1.797693134862315807937289714053e308", "1.797693134862315807937289714054e308", "1.7976931348623157e309", "1e301", "1e308", "1e309", "9e-325", "3e-324", "2e-324", "-1.66666666666664880952546298448555E-01", "8.33333214285722277379541354343671E-03", "4.99999999999999999999950396842453E-01", "-4.16666666666664434524222570944589E-02", "1.38888874007937613028114285595617E-03", "6.28318530717959", "3.141592654", "1.772453851", "9007199254740991", "9007199254740992", "-9007199254740991e22", "9007199254740991e-22", "9007199254740991e23", "9007199254740991e-23", "1e22", "1e23", "1e-22", "1e-23", "4503599627370497.5", "-280.25", "459.892517", "0.000123456789e22", "123456.789e-25", "-.0000000000000000000001", "-12255152079598313E+1"]

# ---- comparing ----

def W.bits(m: Machine.W) -> D.F64:
  match m:
    case Machine.W{h, l}:
      D.of_bits(h, l)

def none() -> D.F64:
  D.of_bits(4294967295, 4294967295)

def same(+a: D.F64, +b: D.F64) -> Bool:
  Bool.and(U32.is_eq(D.word_hi(a), D.word_hi(b)), U32.is_eq(D.word_lo(a), D.word_lo(b)))

def report(+s: String, +mine: D.F64, +theirs: D.F64, +fails: Nat, ok: Bool) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 20n), IO.print("MISMATCH \"" ++ s ++ "\" bend=" ++ H.bits(mine) ++ " glibc=" ++ H.bits(theirs)), IO.pure(Unit, Unit{}))
        return Nat.add(fails, 1n)

def one(+s: String, +fails: Nat) -> IO(Nat):
  +mine = Maybe.default(&2, D.F64, Dec.parse(s), none())
  do IO<Nat>:
    m : Machine.W <- Machine.strtod(s)
    +theirs : D.F64 = W.bits(m)
    report(s, mine, theirs, fails, same(mine, theirs))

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
      +s4 = next(s3)
      +s5 = next(s4)
      +s6 = next(s5)
      do IO<Nat>:
        r : Nat <- one(text(U32.mod(s1, 10), s2, s3, s4, s5, s6), fails)
        run(p, s6, r)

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
    +f1 : Nat <- list(odd(), 0n)
    IO.print("odd: " ++ Nat.show(List.length(&2, String, odd())) ++ " texts, " ++ Nat.show(f1) ++ " mismatches")
    +fails : Nat <- run(count, seed(arg(a, 2n)), f1)
    IO.print("dec: " ++ Nat.show(count) ++ " texts, " ++ Nat.show(Nat.sub(fails, f1)) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))
