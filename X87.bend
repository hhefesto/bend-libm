import Base
import ../bend-collections/src/math/f64.bend as D
import ../bend-collections/src/math/u64.bend as W
import ../bend-collections/src/math/w64.bend as X

# A C `long double` division whose result is stored in a double, as GCC
# compiles it on x86-64 (System V): both operands widened to the x87's
# 80-bit format, divided by fdivp at the FPU's default 64-bit precision,
# and the quotient rounded again to binary64 when it is stored:
#
#   double r = x / f;   // x a double, f a long double holding a double
#
# Two roundings, so the answer is not always D.div's: when the 64-bit
# quotient lands on the midpoint between two doubles, the second rounding
# breaks the tie to even, whichever side the exact quotient was on (about
# one finite pair in 2^12 differs by an ulp). Spectra's extrinsic
# background divides by a factorial computed in long double this way.
#
#   div(x, y)    (double)((long double)x / (long double)y)
#
# The 64-bit quotient is exact long division of the two 53-bit
# significands with a guard bit and a sticky bit, rounded to nearest even;
# D.round_w then rounds it once to binary64 (subnormal results gradually,
# overflow to infinity: the 80-bit format's wider exponent means the
# first rounding never under- or overflows for double operands). Zeros,
# infinities and NaNs go to D.div: the x87 answers the same numbers
# (its NaN for an invalid operation is the same indefinite as SSE's, not
# D.div's canonical NaN; Sse.div gives that one).

def one() -> W.U64:
  W.U64{1, 0}

def bit(b: Bool) -> W.U64:
  Bool.pick(W.U64, b, W.U64{1, 0}, W.U64{0, 0})

# the significand with its top bit at bit 52 and the scale it needs
# (D.dexp's, minus the shift): subnormals are normalized here
type Norm is Data:
  Norm{m: W.U64, scale: Nat}

def norm(+x: D.F64) -> Norm:
  +m = D.dmant(x)
  +s = Nat.sub(X.clz(m), 11n)
  Norm{X.shl(m, s), Nat.sub(Nat.add(D.dexp(x), 64n), s)}

# n quotient bits: q doubled plus the bit, r reduced then doubled
def steps(n: Nat, +q: W.U64, +r: W.U64, +d: W.U64) -> W.U64 & W.U64:
  match n:
    case 0n:
      (q, r)
    case 1n+p:
      +ge = X.le(d, r)
      +r1 = Bool.pick(W.U64, ge, X.sub(r, d), r)
      steps(p, X.add(X.shl(q, 1n), bit(ge)), X.shl(r1, 1n), d)

# q (64 bits, top bit set) and the doubled remainder: round to nearest
# even on the guard bit and the rest
def finish(up: Bool, +s: Bool, +scale: Nat, +q: W.U64) -> D.F64:
  match up:
    case False{}:
      D.round_w(s, scale, q)
    case True{}:
      Bool.pick(D.F64, X.eq(q, W.U64{4294967295, 4294967295}), D.round_w(s, Nat.add(scale, 1n), W.U64{0, 2147483648}), D.round_w(s, scale, X.add(q, one())))

def round64(+s: Bool, +scale: Nat, qr: W.U64 & W.U64, +d: W.U64) -> D.F64:
  (+q, +r) = qr
  +g = X.le(d, r)
  +rest = Bool.not(X.is_zero(Bool.pick(W.U64, g, X.sub(r, d), r)))
  finish(Bool.and(g, Bool.or(rest, X.odd(q))), s, scale, q)

# a = ma * 2^(ea - 3064), b = mb * 2^(eb - 3064), both ma and mb in
# [2^52, 2^53): the quotient's first bit is bit 63 of ma * 2^63 / mb when
# ma >= mb, else of ma * 2^64 / mb
def finite(+s: Bool, a: Norm, b: Norm) -> D.F64:
  Norm{+ma, +ea} = a
  Norm{+mb, +eb} = b
  +less = X.lt(ma, mb)
  +r0 = Bool.pick(W.U64, less, X.shl(ma, 1n), ma)
  +k = Bool.pick(Nat, less, 64n, 63n)
  round64(s, Nat.sub(Nat.add(ea, 3000n), Nat.add(eb, k)), steps(64n, W.U64{0, 0}, r0, mb), mb)

def regular(+x: D.F64) -> Bool:
  Bool.and(D.is_finite(x), Bool.not(D.is_zero(x)))

def pick(ok: Bool, +x: D.F64, +y: D.F64) -> D.F64:
  match ok:
    case True{}:
      finite(Bool.xor(D.signbit(x), D.signbit(y)), norm(x), norm(y))
    case False{}:
      D.div(x, y)

def div(+x: D.F64, +y: D.F64) -> D.F64:
  pick(Bool.and(regular(x), regular(y)), x, y)
