import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Sse.bend as S

# Sse.bend against x86-64's addsd, subsd, mulsd and divsd (inline
# assembly, test/sse.c), in one process:
#
#   bend test/SseTest.bend -o s && ./s <count> <seed>
#
# Operands drawn from: NaNs (quiet and signaling, either sign, random
# payloads), infinities, zeros, ones, random bit patterns. Prints the first
# mismatches and the count; exits 1 on any.

type Machine.W is Data:
  Machine.W{hi: U32, lo: U32}

def Machine.sse(op: U32, dh: U32, dl: U32, sh: U32, sl: U32) -> IO(Machine.W):
  import "./sse.c"
  import "./sse.js"

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def sign(+r: U32) -> U32:
  U32.and(r, 2147483648)

def value(+k: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 0:
      D.of_bits(U32.or(U32.or(sign(r1), 2146959360), U32.and(r1, 524287)), r2)
    case 1:
      D.of_bits(U32.or(U32.or(sign(r1), 2146435072), U32.or(U32.and(r1, 262143), 1)), r2)
    case 2:
      D.of_bits(U32.or(sign(r1), 2146435072), 0)
    case 3:
      D.of_bits(sign(r1), 0)
    case 4:
      D.of_bits(U32.or(sign(r1), 1072693248), 0)
    case _:
      D.of_bits(r1, r2)

def op(+o: U32, +d: D.F64, +s: D.F64) -> D.F64:
  match o:
    case 0:
      S.add(d, s)
    case 1:
      S.sub(d, s)
    case 2:
      S.mul(d, s)
    case _:
      S.div(d, s)

def report(+o: U32, +d: D.F64, +s: D.F64, +mine: D.F64, m: Machine.W, +fails: Nat) -> IO(Nat):
  match m:
    case Machine.W{+h, +l}:
      +ok = Bool.and(U32.is_eq(h, D.word_hi(mine)), U32.is_eq(l, D.word_lo(mine)))
      Bool.pick(IO(Nat), ok, IO.pure(Nat, fails), Bool.pick(IO(Nat), Nat.is_lt(fails, 20n), IO.bind(Unit, Nat, IO.print("MISMATCH op " ++ U32.show(o) ++ " " ++ H.bits(d) ++ " " ++ H.bits(s) ++ " bend=" ++ H.bits(mine) ++ " x86=" ++ H.bits(D.of_bits(h, l))), u => IO.pure(Nat, Nat.add(fails, 1n))), IO.pure(Nat, Nat.add(fails, 1n))))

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
      +o = U32.mod(s5, 4)
      +d = value(U32.mod(s1, 8), s2, s3)
      +x = value(U32.mod(U32.shrn(s1, 8n), 8), s4, s5)
      do IO<Nat>:
        m : Machine.W <- Machine.sse(o, D.word_hi(d), D.word_lo(d), D.word_hi(x), D.word_lo(x))
        r : Nat <- report(o, d, x, op(o, d, x), m, fails)
        run(p, s5, r)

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
    +count : Nat = U32.to_nat(Maybe.default(&2, U32, U32.read(arg(a, 1n)), 0))
    +fails : Nat <- run(count, Maybe.default(&2, U32, U32.read(arg(a, 2n)), 1), 0n)
    IO.print("sse: " ++ Nat.show(count) ++ " operations, " ++ Nat.show(fails) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(fails, 0n), IO.pure(Unit, Unit{}), IO.exit(1))
