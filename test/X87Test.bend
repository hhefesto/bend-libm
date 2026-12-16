import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../X87.bend as X

# X87.div against the machine's long double division stored in a double
# (test/x87.c), in one process:
#
#   bend test/X87Test.bend -o x && ./x <count> <seed>
#
# Numerators: random finite bit patterns, 1, small integers, subnormals,
# zeros and infinities. Denominators: random finite nonzero bit patterns,
# n! for n <= 22 (what Spectra divides by), small integers and subnormals;
# never 0 or infinity, so no invalid operation (whose NaN is not D.div's).
# Prints the first mismatches, the count and how many pairs D.div alone
# would have got wrong (the double roundings the test reached); exits 1 on
# any mismatch.

type Machine.W is Data:
  Machine.W{hi: U32, lo: U32}

def Machine.x87(xh: U32, xl: U32, yh: U32, yl: U32) -> IO(Machine.W):
  import "./x87.c"
  import "./x87.js"

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

# a finite bit pattern: an all-ones exponent loses its lowest bit
def finite(+hi: U32, +lo: U32) -> D.F64:
  +e = U32.and(U32.shrn(hi, 20n), 2047)
  D.of_bits(Bool.pick(U32, U32.is_eq(e, 2047), U32.xor(hi, 1048576), hi), lo)

def fact(n: Nat) -> D.F64:
  match n:
    case 0n:
      D.one()
    case 1n++p:
      D.mul(fact(p), D.of_nat(1n+p))

def sign(+r: U32, +x: D.F64) -> D.F64:
  Bool.pick(D.F64, U32.is_eq(U32.and(r, 1), 1), D.neg(x), x)

def numerator(+k: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 0:
      D.one()
    case 1:
      sign(r2, D.of_u32(U32.mod(r1, 100000)))
    case 2:
      D.of_bits(U32.and(r1, 2148532223), r2)
    case 3:
      D.of_bits(U32.and(r1, 2147483648), 0)
    case 4:
      D.of_bits(U32.or(U32.and(r1, 2147483648), 2146435072), 0)
    case _:
      finite(r1, r2)

def denominator(+k: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 0:
      fact(U32.to_nat(U32.mod(r1, 23)))
    case 1:
      fact(U32.to_nat(U32.mod(r1, 23)))
    case 2:
      sign(r2, D.of_u32(U32.add(U32.mod(r1, 1000), 1)))
    case 3:
      D.of_bits(U32.and(r1, 2148532223), U32.or(r2, 1))
    case _:
      Bool.pick(D.F64, D.is_zero(finite(r1, r2)), D.one(), finite(r1, r2))

def same(+a: D.F64, +b: D.F64) -> Bool:
  Bool.and(U32.is_eq(D.word_hi(a), D.word_hi(b)), U32.is_eq(D.word_lo(a), D.word_lo(b)))

type Tally is Data:
  Tally{fails: Nat, twice: Nat}

def report(+x: D.F64, +y: D.F64, +mine: D.F64, m: Machine.W, t: Tally) -> IO(Tally):
  match m t:
    case Machine.W{+h, +l} Tally{+fails, +twice}:
      +theirs = D.of_bits(h, l)
      +ok = same(theirs, mine)
      +twice2 = Bool.pick(Nat, same(theirs, D.div(x, y)), twice, Nat.add(twice, 1n))
      Bool.pick(IO(Tally), ok, IO.pure(Tally, Tally{fails, twice2}), Bool.pick(IO(Tally), Nat.is_lt(fails, 20n), IO.bind(Unit, Tally, IO.print("MISMATCH " ++ H.bits(x) ++ " / " ++ H.bits(y) ++ " bend=" ++ H.bits(mine) ++ " x87=" ++ H.bits(theirs)), u => IO.pure(Tally, Tally{Nat.add(fails, 1n), twice2})), IO.pure(Tally, Tally{Nat.add(fails, 1n), twice2})))

def run(n: Nat, +s: U32, +t: Tally) -> IO(Tally):
  match n:
    case 0n:
      IO.pure(Tally, t)
    case 1n+p:
      +s1 = next(s)
      +s2 = next(s1)
      +s3 = next(s2)
      +s4 = next(s3)
      +s5 = next(s4)
      +x = numerator(U32.mod(s1, 8), s2, s3)
      +y = denominator(U32.mod(U32.shrn(s1, 8n), 6), s4, s5)
      do IO<Tally>:
        m : Machine.W <- Machine.x87(D.word_hi(x), D.word_lo(x), D.word_hi(y), D.word_lo(y))
        r : Tally <- report(x, y, X.div(x, y), m, t)
        run(p, s5, r)

def args2(xs: List<String>) -> List<&2, String>:
  match xs:
    case Nil{}:
      []
    case Con{x, t}:
      x <> args2(t)

def arg(+args: List<&2, String>, n: Nat) -> String:
  Maybe.default(&2, String, List.get(&2, String, args, n), "")

def summary(+count: Nat, t: Tally) -> IO(Unit):
  match t:
    case Tally{+fails, +twice}:
      do IO<Unit>:
        IO.print("x87: " ++ Nat.show(count) ++ " divisions, " ++ Nat.show(fails) ++ " mismatches (" ++ Nat.show(twice) ++ " where D.div alone differs)")
        Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))

def main() -> IO(Unit):
  do IO<Unit>:
    args : List<String> <- IO.args()
    +a : List<&2, String> = args2(args)
    +count : Nat = U32.to_nat(Maybe.default(&2, U32, U32.read(arg(a, 1n)), 0))
    t : Tally <- run(count, Maybe.default(&2, U32, U32.read(arg(a, 2n)), 1), Tally{0n, 0n})
    summary(count, t)
