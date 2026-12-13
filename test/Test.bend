import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Exp.bend as E
import ../Log.bend as L

# bend-libm against the machine's libm, in one process:
#
#   bend test/Test.bend -o t && GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA ./t <fn> <count> <seed>
#
# <fn> is exp or log. Draws <count> arguments for <fn> (a pseudo-random mix:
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

def gen(f: Fn, +r0: U32, +r1: U32, +r2: U32) -> D.F64:
  match f:
    case FExp{}:
      gen.exp(r0, r1, r2)
    case FLog{}:
      gen.log(r0, r1, r2)
    case FNone{}:
      D.zero(False{})

def mine(f: Fn, +x: D.F64) -> D.F64:
  match f:
    case FExp{}:
      E.exp(x)
    case FLog{}:
      L.log(x)
    case FNone{}:
      x

def machine(f: Fn) -> U32:
  match f:
    case FExp{}:
      0
    case FLog{}:
      1
    case FNone{}:
      99

# ---- comparing ----

def same(+a: D.F64, +b: D.F64) -> Bool:
  +bits = Bool.and(U32.is_eq(D.word_hi(a), D.word_hi(b)), U32.is_eq(D.word_lo(a), D.word_lo(b)))
  Bool.or(bits, Bool.and(D.is_nan(a), D.is_nan(b)))

def report(+x: D.F64, +mine: D.F64, +theirs: D.F64, +fails: Nat, ok: Bool) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 20n), IO.print("MISMATCH x=" ++ H.bits(x) ++ " bend=" ++ H.bits(mine) ++ " glibc=" ++ H.bits(theirs)), IO.pure(Unit, Unit{}))
        return Nat.add(fails, 1n)

def one.bits(m: Machine.W) -> D.F64:
  match m:
    case Machine.W{h, l}:
      D.of_bits(h, l)

def one(+fn: U32, +x: D.F64, +mine: D.F64, +fails: Nat) -> IO(Nat):
  do IO<Nat>:
    m : Machine.W <- Machine.libm(fn, D.word_hi(x), D.word_lo(x), 0, 0)
    +theirs : D.F64 = one.bits(m)
    report(x, mine, theirs, fails, same(mine, theirs))

def run(+f: Fn, n: Nat, +s: U32, +fails: Nat) -> IO(Nat):
  match n:
    case 0n:
      IO.pure(Nat, fails)
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      +x = gen(f, s1, s2, s3)
      do IO<Nat>:
        r : Nat <- one(machine(f), x, mine(f, x), fails)
        run(f, p, s3, r)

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

def fn.log(+cs: List<&2, U32>, is_log: Bool) -> Fn:
  match is_log:
    case True{}:
      FLog{}
    case False{}:
      FNone{}

def fn.exp(+cs: List<&2, U32>, is_exp: Bool) -> Fn:
  match is_exp:
    case True{}:
      FExp{}
    case False{}:
      fn.log(cs, codes.eq(cs, H.codes("log")))

def fn(s: String) -> Fn:
  +cs = H.codes(s)
  fn.exp(cs, codes.eq(cs, H.codes("exp")))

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
