import Base
import ../bend-collections/src/math/f64.bend as D
import ../bend-json/Double.bend as DB
import ./Hex.bend as H

# Decimal text as binary64: the double nearest the number a text names
# (ties to even), as glibc's strtod and GCC's constant folding make it (both
# round correctly). The number is worked out exactly on bend-json's big
# naturals (Double.bend's db.n: little-endian lists of 16-bit limbs), then
# rounded once, with subnormals, overflow to infinity and signed zeros as
# IEEE 754 has them.
#
#   parse(s)   Some(x) when s is a whole number's text, None otherwise:
#                [+-] digits [. digits] [(e|E) [+-] digits]
#              (a digit before or after the point), or inf, infinity or nan
#              in any case, as strtod reads them (nan is the quiet NaN
#              0x7ff80000_00000000, -nan its negation). No spaces: strtod's
#              leading ones are the caller's to cut.
#   read(s)    parse(s), or NaN when s names no number (for a constant:
#              read("-1.66666666666664880952546298448555E-01")).
#
# The work grows with the text's digits and its exponent's distance from
# them; a text whose exponent puts it far past the doubles' range (10^310
# and up, or below 10^-330) is decided without the big numbers.

# exponents of two are kept as naturals offset by K
def K() -> Nat:
  1000000n

def sign(neg: Bool) -> U32:
  match neg:
    case True{}:
      2147483648
    case False{}:
      0

# ---- the bits ----

# l0 + l1 2^16 (16-bit limbs, little-endian; a missing limb is 0)
def limb.at(+l0: Nat, ls: List<&2, Nat>) -> U32:
  match ls:
    case Nil{}:
      U32.from_nat(l0)
    case Con{+l1, t}:
      U32.from_nat(Nat.add(l0, Nat.mul(l1, 65536n)))

def low(ls: List<&2, Nat>) -> U32:
  match ls:
    case Nil{}:
      0
    case Con{+l0, t}:
      limb.at(l0, t)

# the limbs past the first two
def drop2(ls: List<&2, Nat>) -> List<&2, Nat>:
  match ls:
    case Nil{}:
      []
    case Con{l0, t}:
      match t:
        case Nil{}:
          []
        case Con{l1, u}:
          u

# q 2^(lsb - K), q below 2^53 (2^53 when rounding carried), lsb - K at
# least -1074: its bits are (lsb - K + 1074) 2^52 + q (a subnormal's field
# is 0; a carry moves the exponent up), infinity from 2047 2^52 on
def pack(+neg: Bool, +q: List<&2, Nat>, +lsb: Nat) -> D.F64:
  +b = Nat.sub(lsb, Nat.sub(K(), 1074n))
  +t = DB.db.n.add(DB.db.n.shl(DB.db.n.of(b), 52n), q, 0n)
  +hi = low(drop2(t))
  +lo = low(t)
  Bool.pick(D.F64, Bool.or(Nat.is_ge(b, 2047n), U32.is_ge(hi, 2146435072)), D.inf(neg), D.of_bits(U32.or(sign(neg), hi), lo))

# ---- rounding ----

# (q2: q shifted so its last bit is the first one dropped)
def round.cut(+neg: Bool, d: DB.db.SR, +st: Bool, +lsb: Nat) -> D.F64:
  match d:
    case DB.db.SR{+q2, +st2}:
      +q = DB.db.qr.q(DB.db.n.divk(q2, 2n))
      +half = Nat.is_eq(Nat.mod(DB.db.n.low(q2), 2n), 1n)
      +up = Bool.and(half, Bool.or(Bool.or(st2, st), Nat.is_eq(Nat.mod(DB.db.n.low(q), 2n), 1n)))
      pack(neg, Bool.pick(List<&2, Nat>, up, DB.db.n.addk(q, 1n), q), lsb)

def round.at(+neg: Bool, +q: List<&2, Nat>, +e: Nat, +st: Bool, +lsb: Nat, drop: Bool) -> D.F64:
  match drop:
    case True{}:
      round.cut(neg, DB.db.n.shr(q, Nat.sub(Nat.sub(lsb, e), 1n)), st, lsb)
    case False{}:
      pack(neg, DB.db.n.shl(q, Nat.sub(e, lsb)), lsb)

# (-1)^neg (q + something below its last bit when st) 2^(e - K), q not 0:
# the double nearest it. Its last bit's place is lsb: 53 bits below q's
# top, but never below 2^-1074 (a subnormal keeps fewer bits).
def round(+neg: Bool, +q: List<&2, Nat>, +e: Nat, +st: Bool) -> D.F64:
  +l = DB.db.n.bits(q)
  +lsb = Nat.max(Nat.sub(Nat.add(e, l), 53n), Nat.sub(K(), 1074n))
  round.at(neg, q, e, st, lsb, Nat.is_gt(lsb, e))

# ---- the value ----

# m 10^t, t at least 0: an integer (10^310 and up is past the largest
# double, 1.8 10^308, by more than its half ulp)
def big.at(+neg: Bool, +m: List<&2, Nat>, +t: Nat, far: Bool) -> D.F64:
  match far:
    case True{}:
      D.inf(neg)
    case False{}:
      round(neg, DB.db.n.mul(m, DB.db.n.pow10(t)), K(), False{})

def big(+neg: Bool, +m: List<&2, Nat>, +t: Nat) -> D.F64:
  big.at(neg, m, t, Nat.is_gt(t, 310n))

def small.at(+neg: Bool, d: DB.db.DM, +s: Nat) -> D.F64:
  match d:
    case DB.db.DM{+q, +r}:
      round(neg, q, Nat.sub(K(), s), Bool.not(DB.db.n.is0(r)))

# m / 10^u, u at least 1: m 2^s / 10^u to 55 bits at least and the
# remainder's sticky bit (below 2^b / 10^(b + 330) < 2^-1075, m of b bits,
# it is 0)
def small.go(+neg: Bool, +m: List<&2, Nat>, +u: Nat) -> D.F64:
  +p = DB.db.n.pow10(u)
  +s = Nat.add(Nat.sub(DB.db.n.bits(p), DB.db.n.bits(m)), 55n)
  small.at(neg, DB.db.n.divmod(DB.db.n.shl(m, s), p), s)

def small.far(+neg: Bool, +m: List<&2, Nat>, +u: Nat, far: Bool) -> D.F64:
  match far:
    case True{}:
      D.zero(neg)
    case False{}:
      small.go(neg, m, u)

def small(+neg: Bool, +m: List<&2, Nat>, +u: Nat) -> D.F64:
  small.far(neg, m, u, Nat.is_gt(u, Nat.add(DB.db.n.bits(m), 330n)))

def value.at(+neg: Bool, +m: List<&2, Nat>, +frac: Nat, +eneg: Bool, +ev: Nat, zero: Bool, up: Bool) -> D.F64:
  match zero up:
    case True{} _:
      D.zero(neg)
    case False{} True{}:
      big(neg, m, Nat.sub(ev, frac))
    case False{} False{}:
      small(neg, m, Bool.pick(Nat, eneg, Nat.add(ev, frac), Nat.sub(frac, ev)))

# (-1)^neg m 10^(+-ev - frac)
def value(+neg: Bool, +m: List<&2, Nat>, +frac: Nat, +eneg: Bool, +ev: Nat) -> D.F64:
  value.at(neg, m, frac, eneg, ev, DB.db.n.is0(m), Bool.and(Bool.not(eneg), Nat.is_ge(ev, frac)))

# ---- the text ----

# what a scan has seen: phase 0 the digits before the point, 1 those after
# it, 2 an e (a sign may come), 3 the exponent's digits, 4 no number; the
# digits as a natural m, nd of them, frac of them after the point; the
# exponent: negative?, its magnitude, ne digits of it
type Scan is Data:
  Scan{+phase: U32, +m: List<&2, Nat>, +nd: Nat, +frac: Nat, +eneg: Bool, +ev: Nat, +ne: Nat}

def digit(+c: U32) -> Nat:
  U32.to_nat((c - 48 : U32))

# 0 a digit, 1 a point, 2 an e or an E, 3 a minus, 4 a plus, 5 anything else
def class(+c: U32) -> U32:
  Bool.pick(U32, Bool.and(U32.is_le(48, c), U32.is_le(c, 57)), 0, Bool.pick(U32, U32.is_eq(c, 46), 1, Bool.pick(U32, Bool.or(U32.is_eq(c, 101), U32.is_eq(c, 69)), 2, Bool.pick(U32, U32.is_eq(c, 45), 3, Bool.pick(U32, U32.is_eq(c, 43), 4, 5)))))

# in the digits (phase p, 0 or 1), a character of class k
def step.digits(+p: U32, +k: U32, +c: U32, +m: List<&2, Nat>, +nd: Nat, +frac: Nat) -> Scan:
  match k:
    case 0:
      Scan{p, DB.db.n.addk(DB.db.n.mulk(m, 10n), digit(c)), Nat.add(nd, 1n), Nat.add(frac, Bool.pick(Nat, U32.is_eq(p, 1), 1n, 0n)), False{}, 0n, 0n}
    case 1:
      Scan{Bool.pick(U32, U32.is_eq(p, 0), 1, 4), m, nd, frac, False{}, 0n, 0n}
    case 2:
      Scan{2, m, nd, frac, False{}, 0n, 0n}
    case _:
      Scan{4, m, nd, frac, False{}, 0n, 0n}

# (past 10^9 an exponent is as good as infinite)
def exp.digit(+ev: Nat, +c: U32) -> Nat:
  Nat.min(Nat.add(Nat.mul(ev, 10n), digit(c)), 1000000000n)

# in the exponent (phase p, 2 or 3), a character of class k
def step.exp(+p: U32, +k: U32, +c: U32, +m: List<&2, Nat>, +nd: Nat, +frac: Nat, +eneg: Bool, +ev: Nat, +ne: Nat) -> Scan:
  match k:
    case 0:
      Scan{3, m, nd, frac, eneg, exp.digit(ev, c), Nat.add(ne, 1n)}
    case 3:
      Scan{Bool.pick(U32, U32.is_eq(p, 2), 3, 4), m, nd, frac, True{}, ev, ne}
    case 4:
      Scan{Bool.pick(U32, U32.is_eq(p, 2), 3, 4), m, nd, frac, eneg, ev, ne}
    case _:
      Scan{4, m, nd, frac, eneg, ev, ne}

def step.at(+p: U32, +k: U32, +c: U32, +m: List<&2, Nat>, +nd: Nat, +frac: Nat, +eneg: Bool, +ev: Nat, +ne: Nat) -> Scan:
  match p:
    case 0:
      step.digits(0, k, c, m, nd, frac)
    case 1:
      step.digits(1, k, c, m, nd, frac)
    case 2:
      step.exp(2, k, c, m, nd, frac, eneg, ev, ne)
    case 3:
      step.exp(3, k, c, m, nd, frac, eneg, ev, ne)
    case _:
      Scan{4, m, nd, frac, eneg, ev, ne}

def step(+c: U32, s: Scan) -> Scan:
  match s:
    case Scan{+p, +m, +nd, +frac, +eneg, +ev, +ne}:
      step.at(p, class(c), c, m, nd, frac, eneg, ev, ne)

def scan(cs: List<&2, U32>, +s: Scan) -> Scan:
  match cs:
    case Nil{}:
      s
    case Con{+c, t}:
      scan(t, step(c, s))

def finish.at(+neg: Bool, +m: List<&2, Nat>, +frac: Nat, +eneg: Bool, +ev: Nat, ok: Bool) -> Maybe<&2, D.F64>:
  match ok:
    case True{}:
      Some{value(neg, m, frac, eneg, ev)}
    case False{}:
      None{}

# a number: a digit at least, then the end or a whole exponent
def finish(+neg: Bool, s: Scan) -> Maybe<&2, D.F64>:
  match s:
    case Scan{+p, +m, +nd, +frac, +eneg, +ev, +ne}:
      +digits = Bool.not(Nat.is_eq(nd, 0n))
      +ends = Bool.or(U32.is_le(p, 1), Bool.and(U32.is_eq(p, 3), Bool.not(Nat.is_eq(ne, 0n))))
      finish.at(neg, m, frac, eneg, ev, Bool.and(digits, ends))

def number(cs: List<&2, U32>, +neg: Bool) -> Maybe<&2, D.F64>:
  finish(neg, scan(cs, Scan{0, [], 0n, 0n, False{}, 0n, 0n}))

# ---- inf and nan ----

def lower(+c: U32) -> U32:
  Bool.pick(U32, Bool.and(U32.is_le(65, c), U32.is_le(c, 90)), U32.add(c, 32), c)

def lowers(cs: List<&2, U32>) -> List<&2, U32>:
  match cs:
    case Nil{}:
      []
    case Con{+c, t}:
      lower(c) <> lowers(t)

def same(a: List<&2, U32>, b: List<&2, U32>) -> Bool:
  match a b:
    case Nil{} Nil{}:
      True{}
    case Con{+x, at} Con{+y, bt}:
      Bool.and(U32.is_eq(x, y), same(at, bt))
    case p q:
      False{}

def word.at(cs: List<&2, U32>, +neg: Bool, inf: Bool, nan: Bool) -> Maybe<&2, D.F64>:
  match inf nan:
    case True{} _:
      Some{D.inf(neg)}
    case False{} True{}:
      Some{Bool.pick(D.F64, neg, D.neg(D.nan()), D.nan())}
    case False{} False{}:
      number(cs, neg)

def word(+cs: List<&2, U32>, +neg: Bool) -> Maybe<&2, D.F64>:
  +ls = lowers(cs)
  word.at(cs, neg, Bool.or(same(ls, H.codes("inf")), same(ls, H.codes("infinity"))), same(ls, H.codes("nan")))

def parse.sign(+c: U32, +t: List<&2, U32>, minus: Bool, plus: Bool) -> Maybe<&2, D.F64>:
  match minus plus:
    case True{} _:
      word(t, True{})
    case False{} True{}:
      word(t, False{})
    case False{} False{}:
      word(c <> t, False{})

def parse.codes(cs: List<&2, U32>) -> Maybe<&2, D.F64>:
  match cs:
    case Nil{}:
      None{}
    case Con{+c, t}:
      parse.sign(c, t, U32.is_eq(c, 45), U32.is_eq(c, 43))

def parse(s: String) -> Maybe<&2, D.F64>:
  parse.codes(H.codes(s))

def read(s: String) -> D.F64:
  Maybe.default(&2, D.F64, parse(s), D.nan())
