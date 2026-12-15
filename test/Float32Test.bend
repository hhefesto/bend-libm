import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Hex.bend as H
import ../Float32.bend as F

# Float32.bend against x86-64's cvtsd2ss, cvtss2sd, addss, subss, mulss
# and divss (test/float32.c), in one process:
#
#   bend test/Float32Test.bend -o f32 && ./f32 <count> <seed>
#
# Exercises normal, subnormal, halfway-tie, overflow, underflow, signed
# zero, infinity, and quiet/signaling NaN values. Exits 1 on any mismatch.

type Machine.W is Data:
  Machine.W{hi: U32, lo: U32}

def Machine.f32(op: U32, dh: U32, dl: U32, sh: U32, sl: U32) -> IO(Machine.W):
  import "./float32.c"
  import "./float32.js"

def next(+s: U32) -> U32:
  +a = U32.xor(s, U32.shln(s, 13n))
  +b = U32.xor(a, U32.shrn(a, 17n))
  U32.xor(b, U32.shln(b, 5n))

def sign(+r: U32) -> U32:
  U32.and(r, 2147483648)

# Construct values concentrated around binary32 boundaries as well as
# arbitrary bit patterns, NaNs, infinities, zeros, and subnormals.
def value(+k: U32, +r1: U32, +r2: U32) -> D.F64:
  match k:
    case 0:
      # binary32 normal range e64 in 897..1150, including exact halfway ties
      +e = U32.add(897, U32.mod(r1, 254))
      +hi = U32.or(U32.or(sign(r1), U32.shln(e, 20n)), U32.and(r1, 1048575))
      +lo = Bool.pick(U32, U32.is_eq(U32.and(r2, 3), 0), U32.or(U32.and(r2, 3758096384), 268435456), r2)
      D.of_bits(hi, lo)
    case 1:
      # binary32 subnormal & underflow boundary e64 in 870..898
      +e = U32.add(870, U32.mod(r1, 29))
      +hi = U32.or(U32.or(sign(r1), U32.shln(e, 20n)), U32.and(r1, 1048575))
      +lo = Bool.pick(U32, U32.is_eq(U32.and(r2, 3), 0), 0, r2)
      D.of_bits(hi, lo)
    case 2:
      # binary32 overflow boundary e64 in 1149..1153, high mantissa
      +e = U32.add(1149, U32.mod(r1, 5))
      +hi = U32.or(U32.or(sign(r1), U32.shln(e, 20n)), 1048575)
      D.of_bits(hi, U32.or(r2, 3758096384))
    case 3:
      # quiet NaN
      D.of_bits(U32.or(U32.or(sign(r1), 2146959360), U32.and(r1, 524287)), r2)
    case 4:
      # signaling NaN
      D.of_bits(U32.or(U32.or(sign(r1), 2146435072), U32.or(U32.and(r1, 262143), 1)), r2)
    case 5:
      # Inf or zero
      Bool.pick(D.F64, U32.is_eq(U32.and(r2, 1), 0), D.of_bits(U32.or(sign(r1), 2146435072), 0), D.of_bits(sign(r1), 0))
    case 6:
      # small everyday numbers (exponents -20..20)
      +e = U32.add(1003, U32.mod(r1, 41))
      D.of_bits(U32.or(U32.or(sign(r1), U32.shln(e, 20n)), U32.and(r1, 1048575)), r2)
    case _:
      D.of_bits(r1, r2)

def op(+o: U32, +a: D.F64, +b: D.F64) -> Machine.W:
  match o:
    case 0:
      +r = F.add(a, b)
      Machine.W{D.word_hi(r), D.word_lo(r)}
    case 1:
      +r = F.sub(a, b)
      Machine.W{D.word_hi(r), D.word_lo(r)}
    case 2:
      +r = F.mul(a, b)
      Machine.W{D.word_hi(r), D.word_lo(r)}
    case 3:
      +r = F.div(a, b)
      Machine.W{D.word_hi(r), D.word_lo(r)}
    case 4:
      +r = F.round(a)
      Machine.W{D.word_hi(r), D.word_lo(r)}
    case 5:
      Machine.W{0, F.to_bits(a)}
    case _:
      +r = F.of_bits(D.word_lo(a))
      Machine.W{D.word_hi(r), D.word_lo(r)}

def report(+o: U32, +a: D.F64, +b: D.F64, mine: Machine.W, ref: Machine.W, +fails: Nat) -> IO(Nat):
  match mine ref:
    case Machine.W{+mh, +ml} Machine.W{+rh, +rl}:
      +ok = Bool.and(U32.is_eq(mh, rh), U32.is_eq(ml, rl))
      Bool.pick(IO(Nat), ok, IO.pure(Nat, fails),
        Bool.pick(IO(Nat), Nat.is_lt(fails, 20n),
          IO.bind(Unit, Nat,
            IO.print("MISMATCH op " ++ U32.show(o) ++ " " ++ H.bits(a) ++ " " ++ H.bits(b) ++ " bend=" ++ H.bits(D.of_bits(mh, ml)) ++ " x86=" ++ H.bits(D.of_bits(rh, rl))),
            u => IO.pure(Nat, Nat.add(fails, 1n))),
          IO.pure(Nat, Nat.add(fails, 1n))))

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
      +o = U32.mod(s5, 7)
      +a = value(U32.mod(s1, 8), s2, s3)
      +b = value(U32.mod(U32.shrn(s1, 8n), 8), s4, s5)
      do IO<Nat>:
        ref : Machine.W <- Machine.f32(o, D.word_hi(a), D.word_lo(a), D.word_hi(b), D.word_lo(b))
        r : Nat <- report(o, a, b, op(o, a, b), ref, fails)
        run(p, s5, r)

# Exact boundary cases (smallest subnormal, half of smallest subnormal,
# largest subnormal rounding to smallest normal, largest normal rounding
# to inf, exact -0, signaling NaN).
def fixed_cases() -> List<&2, D.F64>:
  [ D.of_bits(0, 0)
  , D.of_bits(2147483648, 0)
  , D.of_bits(915406848, 0)
  , D.of_bits(915406848, 1)
  , D.of_bits(916455424, 0)
  , D.of_bits(940572671, 4026531840)
  , D.of_bits(940572671, 4026531841)
  , D.of_bits(1206910975, 3758096384)
  , D.of_bits(1206910975, 4026531840)
  , D.of_bits(2146435072, 1)
  , D.of_bits(4293918720, 1)
  , D.of_bits(1072693248, 0)
  ]

def run_fixed(xs: List<&2, D.F64>, +fails: Nat) -> IO(Nat):
  match xs:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+a, t}:
      do IO<Nat>:
        ref4 : Machine.W <- Machine.f32(4, D.word_hi(a), D.word_lo(a), 0, 0)
        f1 : Nat <- report(4, a, D.zero(False{}), op(4, a, D.zero(False{})), ref4, fails)
        ref5 : Machine.W <- Machine.f32(5, D.word_hi(a), D.word_lo(a), 0, 0)
        f2 : Nat <- report(5, a, D.zero(False{}), op(5, a, D.zero(False{})), ref5, f1)
        run_fixed(t, f2)

# F.native: the F32 made from bits w has the bits w (NaNs: a NaN). count
# draws of any bits, then every exponent with drawn fractions
def native.ok(+w: U32) -> Bool:
  +x = F.native(w)
  +nan = U32.is_eq(U32.and(U32.shrn(w, 23n), 255), 255) && U32.is_ne(U32.and(w, 8388607), 0)
  Bool.pick(Bool, nan, F32.is_ne(x, x), U32.is_eq(F32.bits(x), w))

def native.tell(ok: Bool, +w: U32, +fails: Nat) -> IO(Nat):
  match ok:
    case True{}:
      IO.pure(Nat, fails)
    case False{}:
      do IO<Nat>:
        Bool.pick(IO(Unit), Nat.is_lt(fails, 40n), IO.print("MISMATCH native " ++ U32.show(w) ++ " gave " ++ U32.show(F32.bits(F.native(w)))), IO.pure(Unit, Unit{}))
        return Nat.add(fails, 1n)

def native.one(+w: U32, +fails: Nat) -> IO(Nat):
  native.tell(native.ok(w), w, fails)

def native.run(n: Nat, +s: U32, +fails: Nat) -> IO(Nat):
  match n:
    case 0n:
      IO.pure(Nat, fails)
    case 1n+p:
      +s1 = next(s)
      +e = U32.mod(U32.shrn(s1, 3n), 256)
      +w = Bool.pick(U32, U32.is_eq(U32.and(s1, 1), 0), s1, U32.or(U32.and(s1, 2155872255), U32.shln(e, 23n)))
      do IO<Nat>:
        r : Nat <- native.one(w, fails)
        native.run(p, s1, r)

def native.edges(ws: List<&2, U32>, +fails: Nat) -> IO(Nat):
  match ws:
    case Nil{}:
      IO.pure(Nat, fails)
    case Con{+w, t}:
      do IO<Nat>:
        r : Nat <- native.one(w, fails)
        native.edges(t, r)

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
    +f0 : Nat <- run_fixed(fixed_cases(), 0n)
    +fails : Nat <- run(count, Maybe.default(&2, U32, U32.read(arg(a, 2n)), 1), f0)
    IO.print("float32: " ++ Nat.show(count) ++ " operations + fixed boundaries, " ++ Nat.show(fails) ++ " mismatches")
    +n0 : Nat <- native.edges([0, 2147483648, 1, 2147483649, 8388607, 8388608, 2139095039, 2139095040, 4286578688, 2139095041, 1065353216, 3212836864, 1, 2], 0n)
    +nf : Nat <- native.run(count, Maybe.default(&2, U32, U32.read(arg(a, 2n)), 1), n0)
    IO.print("native: " ++ Nat.show(count) ++ " bit patterns + 14 edges, " ++ Nat.show(nf) ++ " mismatches")
    Bool.pick(IO(Unit), Nat.is_eq(Nat.add(fails, nf), 0n), IO.pure(Unit, Unit{}), IO.exit(1))
