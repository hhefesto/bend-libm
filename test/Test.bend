import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Exp.bend as E
import ../Log.bend as L
import ../Pow.bend as P
import ../Sin.bend as S
import ../Log10.bend as L10
import ../Atan.bend as A

# bend-libm against the machine's libm, in one process:
#
#   bend test/Test.bend -o t && GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA ./t <fn> <count> <seed>
#
# <fn> is exp, log, pow, sin, cos, log10 or atan. Draws <count> arguments for <fn> (a pseudo-random mix:
# the useful range, tiny arguments, the edges of glibc's branches, and raw
# bit patterns, so subnormals, infinities and NaN come too), and compares
# bend-libm's answer with glibc's bit for bit (any NaN equals any NaN: the
# software binary64 makes one quiet NaN). Prints the first mismatches and
# the count; exits 1 on any.

type Machine.W is Data:
  Machine.W{hi: U32, lo: U32}

def Machine.libm(fn: U32, xh: U32, xl: U32, yh: U32, yl: U32) -> IO(Machine.W):
  import "./machine.c"
  import "./machine.js"

# the functions under test; the machine's number for each is machine.c's
type Fn is Data:
  FExp{}
  FLog{}
  FPow{}
  FSin{}
  FCos{}
  FLog10{}
  FAtan{}
  FNone{}

# ---- a xorshift generator ----

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

# a uniform number in [0, 1) from a word
def unit(+r: U32) -> D.F64:
  D.div(D.of_u32(r), D.of_bits(1106247680, 0))

def num(+n: U32) -> D.F64:
  D.of_u32(n)

def frac(+a: U32, +b: U32) -> D.F64:
  D.div(num(a), num(b))

# 2^-k for k < 1022
def pow2neg(+k: U32) -> D.F64:
  D.of_bits(U32.shln((1023 - k : U32), 20n), 0)

# ---- the arguments ----

def gen.exp.pick(+kind: U32, +r1: U32, +r2: U32, +u: D.F64, +half: D.F64, wide: Bool, tiny: Bool, low: Bool, high: Bool) -> D.F64:
  match wide tiny low high:
    case True{} _ _ _:
      D.mul(half, num(1420))
    case False{} True{} _ _:
      D.mul(half, pow2neg(U32.mod(r2, 60)))
    case False{} False{} True{} _:
      D.sub(D.neg(num(708)), D.mul(u, num(40)))
    case False{} False{} False{} True{}:
      D.add(num(700), D.mul(u, num(12)))
    case False{} False{} False{} False{}:
      D.of_bits(r1, r2)

def gen.exp.at(+kind: U32, +r1: U32, +r2: U32) -> D.F64:
  +u = unit(r1)
  +half = D.sub(u, frac(1, 2))
  gen.exp.pick(kind, r1, r2, u, half, U32.is_lt(kind, 6), U32.is_eq(kind, 6), U32.is_eq(kind, 7), U32.is_eq(kind, 8))

def gen.exp(+r0: U32, +r1: U32, +r2: U32) -> D.F64:
  gen.exp.at(U32.mod(r0, 10), r1, r2)

# log: any positive number; near 1 (log's polynomial branch); subnormal;
# [0.5, 2); raw bits; the high words around 0x3fee0000 and 0x3ff10900 (the
# near-1 branch's edges); 1 and its next numbers
def gen.log.pick(+r1: U32, +r2: U32, +u: D.F64, any: Bool, near: Bool, sub: Bool, mid: Bool, raw: Bool, lo_edge: Bool, hi_edge: Bool) -> D.F64:
  match any near sub mid raw lo_edge hi_edge:
    case True{} _ _ _ _ _ _:
      D.of_bits(U32.and(r1, 2147483647), r2)
    case False{} True{} _ _ _ _ _:
      D.add(D.one(), D.div(D.sub(u, frac(1, 2)), num(4)))
    case False{} False{} True{} _ _ _ _:
      D.of_bits(U32.and(r1, 1048575), r2)
    case False{} False{} False{} True{} _ _ _:
      D.add(frac(1, 2), D.mul(u, frac(3, 2)))
    case False{} False{} False{} False{} True{} _ _:
      D.of_bits(r1, r2)
    case False{} False{} False{} False{} False{} True{} _:
      D.of_bits((1072562160 + U32.mod(r1, 32) : U32), r2)
    case False{} False{} False{} False{} False{} False{} True{}:
      D.of_bits((1072761072 + U32.mod(r1, 32) : U32), r2)
    case False{} False{} False{} False{} False{} False{} False{}:
      D.of_bits(1072693248, U32.and(r2, 3))

def gen.log.at(+kind: U32, +r1: U32, +r2: U32) -> D.F64:
  gen.log.pick(r1, r2, unit(r1), U32.is_lt(kind, 2), U32.is_lt(kind, 4), U32.is_eq(kind, 4), U32.is_eq(kind, 5), U32.is_eq(kind, 6), U32.is_eq(kind, 7), U32.is_eq(kind, 8))

def gen.log(+r0: U32, +r1: U32, +r2: U32) -> D.F64:
  gen.log.at(U32.mod(r0, 10), r1, r2)

# pow: (x, y) pairs. Kinds: typical (x in [0, 4), y in [-10, 10)); y a small
# integer, x of either sign; x near 1 and |y| large; y = 2 and y = 1/2 with
# x any positive number; results near overflow and underflow; subnormal x;
# raw bits; |y| near 2^-65 and 2^63 (the y-extreme branch); special
# numbers (0, -0, inf, -inf, NaN, 1, -1, 2, 1/2, -2) on either side;
# negative x with y an integer up to 2^60 (checkint's bits)
type Arg is Data:
  Arg{x: D.F64, y: D.F64}

def special(+i: U32) -> D.F64:
  +xs : List<&2, D.F64> = [D.zero(False{}), D.zero(True{}), D.inf(False{}), D.inf(True{}), D.nan(), D.one(), D.neg(D.one()), num(2), frac(1, 2), D.neg(num(2))]
  Maybe.default(&2, D.F64, List.get(&2, D.F64, xs, U32.to_nat(U32.mod(i, 10))), D.zero(False{}))

# a signed integer in [-n, n]
def integer(+r: U32, +n: U32) -> D.F64:
  +m = U32.mod(r, (2 * n + 1 : U32))
  Bool.pick(D.F64, U32.is_lt(m, n), D.neg(num((n - m : U32))), num((m - n : U32)))

def sign(+r: U32, +x: D.F64) -> D.F64:
  Bool.pick(D.F64, U32.is_zero(U32.and(r, 1)), x, D.neg(x))

# the kind-th sort of pair, k in [0, 16)
def gen.pow.k(k: U32, +r1: U32, +r2: U32, +r3: U32, +r4: U32, +u: D.F64, +v: D.F64, +x4: D.F64, +y20: D.F64, +anyx: D.F64) -> Arg:
  match k:
    case 0:
      Arg{x4, y20}
    case 1:
      Arg{x4, y20}
    case 2:
      Arg{x4, y20}
    case 3:
      Arg{x4, y20}
    case 4:
      Arg{sign(r3, x4), integer(r4, 10)}
    case 5:
      Arg{D.add(D.one(), D.div(D.sub(u, frac(1, 2)), num(64))), sign(r3, D.mul(v, num(100000)))}
    case 6:
      Arg{anyx, num(2)}
    case 7:
      Arg{anyx, frac(1, 2)}
    case 8:
      Arg{D.add(num(2), u), sign(r3, D.add(num(1000), D.mul(v, num(100))))}
    case 9:
      Arg{D.add(num(2), u), sign(r3, D.add(num(1000), D.mul(v, num(100))))}
    case 10:
      Arg{D.of_bits(U32.and(r1, 1048575), r3), D.sub(D.mul(v, num(4)), num(2))}
    case 11:
      Arg{D.of_bits(r1, r3), D.of_bits(r2, r4)}
    case 12:
      +e = (U32.mod(r3, 2) * 128 + 955 + U32.mod(r4, 7) : U32)
      Arg{x4, D.of_bits(U32.xor(U32.shln(e, 20n), U32.and(r2, 2148532223)), r4)}
    case 13:
      Arg{special(r3), Bool.pick(D.F64, U32.is_zero(U32.and(r4, 1)), special(r4), y20)}
    case 14:
      Arg{sign(r4, x4), special(r3)}
    case _:
      +e = (1023 + U32.mod(r3, 61) : U32)
      Arg{D.neg(x4), D.of_bits(U32.or(U32.shln(e, 20n), U32.and(r2, 1048575)), U32.and(r4, 4294967168))}

def gen.pow.kind(+k: U32, +r1: U32, +r2: U32, +r3: U32, +r4: U32) -> Arg:
  +u = unit(r1)
  +v = unit(r2)
  +x4 = D.mul(u, num(4))
  +y20 = D.sub(D.mul(v, num(20)), num(10))
  +anyx = D.of_bits(U32.and(r3, 2147483647), r4)
  gen.pow.k(k, r1, r2, r3, r4, u, v, x4, y20, anyx)

def gen.pow(+r0: U32, +r1: U32, +r2: U32, +r3: U32, +r4: U32) -> Arg:
  gen.pow.kind(U32.mod(r0, 16), r1, r2, r3, r4)

# sin and cos: (-4, 4) (every branch below 105414350's); tiny numbers
# about 2^-27 and 2^-26; the high words about 0.126 (do_sin's Taylor
# branch), 0.855469 and 2.426265; (-1000, 1000); up to 105414350, and about
# it; any exponent from 2^27 to 2^1023 (__branred); next to n pi/2, n up to
# 2^26 (a result near 0, the reduction's hard case); raw bits; specials
def gen.sin.k(k: U32, +r1: U32, +r2: U32, +r3: U32, +u: D.F64, +half: D.F64) -> D.F64:
  match k:
    case 0:
      D.mul(half, num(8))
    case 1:
      D.mul(half, pow2neg((20 + U32.mod(r2, 40) : U32)))
    case 2:
      sign(r3, D.of_bits((1069555907 + U32.mod(r1, 3) : U32), r2))
    case 3:
      sign(r3, D.of_bits((1072390142 + U32.mod(r1, 5) : U32), r2))
    case 4:
      sign(r3, D.of_bits((1073965307 + U32.mod(r1, 5) : U32), r2))
    case 5:
      D.mul(half, num(2000))
    case 6:
      D.mul(half, num(210828700))
    case 7:
      sign(r3, D.of_bits((1100554745 + U32.mod(r1, 5) : U32), r2))
    case 8:
      sign(r3, D.of_bits(U32.or(U32.shln((1050 + U32.mod(r1, 997) : U32), 20n), U32.and(r3, 1048575)), r2))
    case 9:
      +n = num(U32.mod(r1, 67108864))
      +y = D.add(D.mul(n, S.hp0()), D.mul(n, S.hp1()))
      sign(r3, D.of_bits(D.word_hi(y), (D.word_lo(y) + U32.mod(r2, 9) - 4 : U32)))
    case 10:
      D.of_bits(r1, r2)
    case _:
      special(r1)

def gen.sin(+r0: U32, +r1: U32, +r2: U32, +r3: U32) -> D.F64:
  +u = unit(r1)
  gen.sin.k(U32.mod(r0, 12), r1, r2, r3, u, D.sub(u, frac(1, 2)))

# 10^k, exact for k up to 22
def ten(n: Nat) -> D.F64:
  match n:
    case 0n:
      D.one()
    case 1n+p:
      D.mul(ten(p), num(10))

# log10: log's arguments; 10^k and 10^-k; specials (zeros, negatives,
# inf, NaN)
def gen.log10.k(k: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 10:
      ten(U32.to_nat(U32.mod(r1, 23)))
    case 11:
      D.div(D.one(), ten(U32.to_nat(U32.mod(r1, 23))))
    case 12:
      special(r1)
    case _:
      gen.log.at(k, r1, r2)

def gen.log10(+r0: U32, +r1: U32, +r2: U32) -> D.F64:
  gen.log10.k(U32.mod(r0, 13), r1, r2)

# atan: |x| in each branch (below 1.29e-8, to 1/16, to 1, to 16, to
# 5.8e15, beyond) and about each bound (the high words of 1.29e-8, 1/16, 1,
# 16, 5.8e15); a power of two times [-1/2, 1/2) for any exponent; raw bits;
# specials
def gen.atan.k(k: U32, +r1: U32, +r2: U32, +r3: U32, +half: D.F64) -> D.F64:
  match k:
    case 0:
      D.mul(half, pow2neg((26 + U32.mod(r2, 30) : U32)))
    case 1:
      sign(r3, D.of_bits((1045149304 + U32.mod(r1, 5) : U32), r2))
    case 2:
      D.mul(half, frac(1, 8))
    case 3:
      sign(r3, D.of_bits((1068498942 + U32.mod(r1, 5) : U32), r2))
    case 4:
      D.mul(half, num(2))
    case 5:
      sign(r3, D.of_bits((1072693246 + U32.mod(r1, 5) : U32), r2))
    case 6:
      D.mul(half, num(32))
    case 7:
      sign(r3, D.of_bits((1076887550 + U32.mod(r1, 5) : U32), r2))
    case 8:
      sign(r3, D.of_bits(U32.or(U32.shln((1027 + U32.mod(r1, 25) : U32), 20n), U32.and(r3, 1048575)), r2))
    case 9:
      sign(r3, D.of_bits((1127522288 + U32.mod(r1, 5) : U32), r2))
    case 10:
      sign(r3, D.of_bits(U32.or(U32.shln(U32.mod(r1, 2047), 20n), U32.and(r3, 1048575)), r2))
    case 11:
      D.of_bits(r1, r2)
    case _:
      special(r1)

def gen.atan(+r0: U32, +r1: U32, +r2: U32, +r3: U32) -> D.F64:
  gen.atan.k(U32.mod(r0, 13), r1, r2, r3, D.sub(unit(r1), frac(1, 2)))

def gen(f: Fn, +r0: U32, +r1: U32, +r2: U32, +r3: U32, +r4: U32) -> Arg:
  match f:
    case FExp{}:
      Arg{gen.exp(r0, r1, r2), D.zero(False{})}
    case FLog{}:
      Arg{gen.log(r0, r1, r2), D.zero(False{})}
    case FPow{}:
      gen.pow(r0, r1, r2, r3, r4)
    case FSin{}:
      Arg{gen.sin(r0, r1, r2, r3), D.zero(False{})}
    case FCos{}:
      Arg{gen.sin(r0, r1, r2, r3), D.zero(False{})}
    case FLog10{}:
      Arg{gen.log10(r0, r1, r2), D.zero(False{})}
    case FAtan{}:
      Arg{gen.atan(r0, r1, r2, r3), D.zero(False{})}
    case FNone{}:
      Arg{D.zero(False{}), D.zero(False{})}

def mine(f: Fn, +x: D.F64, +y: D.F64) -> D.F64:
  match f:
    case FExp{}:
      E.exp(x)
    case FLog{}:
      L.log(x)
    case FPow{}:
      P.pow(x, y)
    case FSin{}:
      S.sin(x)
    case FCos{}:
      S.cos(x)
    case FLog10{}:
      L10.log10(x)
    case FAtan{}:
      A.atan(x)
    case FNone{}:
      x

def machine(f: Fn) -> U32:
  match f:
    case FExp{}:
      0
    case FLog{}:
      1
    case FPow{}:
      2
    case FSin{}:
      3
    case FCos{}:
      4
    case FLog10{}:
      6
    case FAtan{}:
      5
    case FNone{}:
      99

# ---- comparing ----

def same(+a: D.F64, +b: D.F64) -> Bool:
  +bits = Bool.and(U32.is_eq(D.word_hi(a), D.word_hi(b)), U32.is_eq(D.word_lo(a), D.word_lo(b)))
  Bool.or(bits, Bool.and(D.is_nan(a), D.is_nan(b)))

def report(+x: D.F64, +y: D.F64, +mine: D.F64, +theirs: D.F64, +fails: Nat, ok: Bool) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 20n), IO.print("MISMATCH x=" ++ H.bits(x) ++ " y=" ++ H.bits(y) ++ " bend=" ++ H.bits(mine) ++ " glibc=" ++ H.bits(theirs)), IO.pure(Unit, Unit{}))
        return Nat.add(fails, 1n)

def one.bits(m: Machine.W) -> D.F64:
  match m:
    case Machine.W{h, l}:
      D.of_bits(h, l)

def one(+fn: U32, a: Arg, +mine: D.F64, +fails: Nat) -> IO(Nat):
  Arg{+x, +y} = a
  do IO<Nat>:
    m : Machine.W <- Machine.libm(fn, D.word_hi(x), D.word_lo(x), D.word_hi(y), D.word_lo(y))
    +theirs : D.F64 = one.bits(m)
    report(x, y, mine, theirs, fails, same(mine, theirs))

def apply(+f: Fn, a: Arg) -> D.F64:
  Arg{+x, +y} = a
  mine(f, x, y)

def run(+f: Fn, n: Nat, +s: U32, +fails: Nat) -> IO(Nat):
  match n:
    case 0n:
      IO.pure(Nat, fails)
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      +s4 = next(s3)
      +s5 = next(s4)
      +a = gen(f, s1, s2, s3, s4, s5)
      do IO<Nat>:
        r : Nat <- one(machine(f), a, apply(f, a), fails)
        run(f, p, s5, r)

def codes.eq(a: List<&2, U32>, b: List<&2, U32>) -> Bool:
  match a:
    case Nil{}:
      match b:
        case Nil{}:
          True{}
        case Con{y, bt}:
          False{}
    case Con{+x, at}:
      match b:
        case Nil{}:
          False{}
        case Con{+y, bt}:
          Bool.and(U32.is_eq(x, y), codes.eq(at, bt))

def fn.pick(+cs: List<&2, U32>, +name: String, +f: Fn, +other: Fn) -> Fn:
  Bool.pick(Fn, codes.eq(cs, H.codes(name)), f, other)

def fn(s: String) -> Fn:
  +cs = H.codes(s)
  fn.pick(cs, "exp", FExp{}, fn.pick(cs, "log", FLog{}, fn.pick(cs, "pow", FPow{}, fn.pick(cs, "sin", FSin{}, fn.pick(cs, "cos", FCos{}, fn.pick(cs, "log10", FLog10{}, fn.pick(cs, "atan", FAtan{}, FNone{})))))))

def nat(s: String) -> Nat:
  U32.to_nat(Maybe.default(&2, U32, U32.read(s), 0))

def word(s: String) -> U32:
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
    +count : Nat = nat(arg(a, 2n))
    +fails : Nat <- run(fn(arg(a, 1n)), count, word(arg(a, 3n)), 0n)
    IO.print(arg(a, 1n) ++ ": " ++ Nat.show(count) ++ " cases, " ++ Nat.show(fails) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))
