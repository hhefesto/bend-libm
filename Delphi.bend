import Base
import ../bend-collections/src/math/f64.bend as D
import ./Fmt.bend as F
import ./Hex.bend as H

# A binary64 as Delphi's SysUtils writes it (C++Builder's VCL): FloatToStr,
# FloatToStrF's ffGeneral, and FormatFloat under a format of one digit, a
# point and optional decimals ("0.#", "0.###", "0.####") or a scientific
# one ("0.000000E+0"), as character codes.
#
#   float.to.str(x)      FloatToStr(x): FloatToStrF(x, ffGeneral, 15, 0)
#   float.to.str.f(p, x) FloatToStrF(x, ffGeneral, p, 0)
#   format.float(d, x)   FormatFloat("0." followed by d times "#", x)
#   format.float.e(d, x) FormatFloat("0." followed by d times "0", "E+0", x)
#   float.to.str.fixed(p, d, x)  FloatToStrF(x, ffFixed, p, d), where
#                        fixed.fits(p, d, x)
#   decimal(x, p, d)     FloatToDecimal(x, p, d), x finite and not 0
#
# All stand on FloatToDecimal, taken here as: the value's 18 significant
# digits, then rounded half up (on the digits, away from zero) at the
# precision's digit or at the last decimal asked, whichever comes first,
# and the zeros at the end cut. The RTL scales the value to an 18-digit
# integer on the x87 (FPower10, FRNDINT) before that rounding; here the 18
# digits are the nearest to the value (Fmt.bend's %.17e, a tie to the even
# digit), which is what that scaling gives whenever its products are exact.
# Not checked against the RTL, which was not at hand: test/DelphiTest.bend
# checks this file against a C transcription of the same rule on glibc's
# digits (test/delphi.c).
#
# What follows from the rule:
#   * a tie at the cut goes up: FormatFloat("0.####", 0.03125) is 0.0313
#     (printf's %.4f gives 0.0312);
#   * a value that rounds to no digit is 0, without a sign;
#   * FloatToStr shows 15 digits at most; it is scientific from 1E15 up and
#     below 0.0001 (0.00001 is 1E-5), as d.dddE[-]x with the exponent's
#     digits as they are;
#   * FormatFloat shows 15 digits at most too, a 0 before the point when
#     the value is below 1, the point only with decimals after it, and from
#     1E18 up what FloatToStr shows;
#   * FloatToStrF's ffGeneral with p digits is FloatToStr's style at p
#     digits: scientific when the digits before the point would be more
#     than p (from 1E8 up for 8) or below 0.0001;
#   * the scientific FormatFloat rounds to d + 1 digits, keeps the d
#     decimals' zeros and signs the exponent always: 1.357012E-3,
#     2.000000E+0, -1.000000E+10, and 0 is 0.000000E+0;
#   * NAN, INF and -INF (FloatToStr's, in all).
#
# The decimal separator is the point (the C locale's; Delphi takes it from
# Windows' regional settings).

# a decimal exponent is a natural offset by Z
def Z() -> Nat:
  1000000n

# FloatToDecimal's record: 0.digits x 10^(exp - Z); no digit: 0
type Rec is Data:
  Rec{+neg: Bool, +exp: Nat, +digits: List<&2, U32>}

def rec.zero() -> Rec:
  Rec{False{}, Z(), []}

def empty(cs: List<&2, U32>) -> Bool:
  match cs:
    case Nil{}:
      True{}
    case Con{c, t}:
      False{}

# an exponent's digits
def exp.mag(cs: List<&2, U32>, +acc: Nat) -> Nat:
  match cs:
    case Nil{}:
      acc
    case Con{+c, t}:
      exp.mag(t, Nat.add(Nat.mul(acc, 10n), U32.to_nat(U32.sub(c, 48))))

def first(cs: List<&2, U32>) -> U32:
  match cs:
    case Nil{}:
      48
    case Con{c, t}:
      c

# x's 18 significant digits and the exponent of 0.digits, from %.17e's
# d.ddddddddddddddddde[+-]xx (x finite, not 0)
def digits18(+x: D.F64) -> Rec:
  +cs = F.codes(F.spec("%.17e"), D.abs(x))
  +tail = List.drop(&2, U32, cs, 20n)
  +mag = exp.mag(List.drop(&2, U32, tail, 1n), 0n)
  +one = Nat.add(Z(), 1n)
  Rec{D.signbit(x), Bool.pick(Nat, U32.is_eq(first(tail), 45), Nat.sub(one, mag), Nat.add(one, mag)), Con{first(cs), List.take(&2, U32, List.drop(&2, U32, cs, 2n), 17n)}}

# (reversed) the last digit raised by one; the nines it carries through
# are cut (they would be zeros at the end). No digit left: the carry went
# past the first
def raise(rs: List<&2, U32>) -> List<&2, U32>:
  match rs:
    case Nil{}:
      []
    case Con{+c, +t}:
      Bool.pick(List<&2, U32>, U32.is_eq(c, 57), raise(t), Con{U32.add(c, 1), t})

# (reversed digits) the zeros at the end cut
def rec.of(+neg: Bool, +exp: Nat, rs: List<&2, U32>) -> Rec:
  +ds = List.reverse(&2, U32, F.strip.zeros(rs))
  Bool.pick(Rec, empty(ds), rec.zero(), Rec{neg, exp, ds})

def rec.up(+neg: Bool, +exp: Nat, +rs: List<&2, U32>) -> Rec:
  Bool.pick(Rec, empty(rs), Rec{neg, Nat.add(exp, 1n), [49]}, rec.of(neg, exp, rs))

def decimal.of(r: Rec, +precision: Nat, +decimals: Nat) -> Rec:
  match r:
    case Rec{+neg, +exp, +ds}:
      +e = Nat.add(exp, decimals)
      +n = Nat.min(precision, Nat.sub(e, Z()))
      +rs = List.reverse(&2, U32, List.take(&2, U32, ds, n))
      +up = U32.is_le(53, Maybe.default(&2, U32, List.get(&2, U32, ds, n), 48))
      Bool.pick(Rec, Nat.is_lt(e, Z()), rec.zero(), Bool.pick(Rec, up, rec.up(neg, exp, raise(rs)), rec.of(neg, exp, rs)))

# FloatToDecimal(x, precision, decimals): x finite and not 0, a precision
# of 17 digits at most
def decimal(+x: D.F64, +precision: Nat, +decimals: Nat) -> Rec:
  decimal.of(digits18(x), precision, decimals)

# the digits before the point (one at least), the point and the rest when
# there is any
def fixed(+exp: Nat, +ds: List<&2, U32>) -> List<&2, U32>:
  +w = Nat.sub(exp, Z())
  +int = Bool.pick(List<&2, U32>, Nat.is_eq(w, 0n), [48], F.cat(List.take(&2, U32, ds, w), F.zeros(Nat.sub(w, List.length(&2, U32, ds)))))
  +frac = F.cat(F.zeros(Nat.sub(Z(), exp)), List.drop(&2, U32, ds, w))
  F.cat(int, Bool.pick(List<&2, U32>, empty(frac), [], Con{46, frac}))

# d.dddE[-]x
def scientific(+exp: Nat, +ds: List<&2, U32>) -> List<&2, U32>:
  +one = Nat.add(Z(), 1n)
  +neg = Nat.is_lt(exp, one)
  +mag = Bool.pick(Nat, neg, Nat.sub(one, exp), Nat.sub(exp, one))
  F.cat(F.lead(ds, Nat.sub(List.length(&2, U32, ds), 1n), False{}), Con{69, F.cat(Bool.pick(List<&2, U32>, neg, [45], []), H.codes(Nat.show(mag)))})

def sign(neg: Bool) -> List<&2, U32>:
  match neg:
    case True{}:
      [45]
    case False{}:
      []

# ffGeneral with p digits: scientific when the digits before the point
# would be more than p, or the value is below 0.0001
def general.p(r: Rec, +p: Nat) -> List<&2, U32>:
  match r:
    case Rec{+neg, +exp, +ds}:
      +sci = Bool.or(Nat.is_lt(Nat.add(Z(), p), exp), Nat.is_lt(Nat.add(exp, 3n), Z()))
      Bool.pick(List<&2, U32>, empty(ds), [48], F.cat(sign(neg), Bool.pick(List<&2, U32>, sci, scientific(exp, ds), fixed(exp, ds))))

# ffGeneral with 15 digits
def general(r: Rec) -> List<&2, U32>:
  general.p(r, 15n)

def float.to.str(+x: D.F64) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, D.is_nan(x), H.codes("NAN"),
    Bool.pick(List<&2, U32>, D.is_inf(x), H.codes(Bool.pick(String, D.signbit(x), "-INF", "INF")),
      Bool.pick(List<&2, U32>, D.is_zero(x), [48], general(decimal(x, 15n, 9999n)))))

# FloatToStrF(x, ffGeneral, p, 0), p from 1 to 15
def float.to.str.f(+p: Nat, +x: D.F64) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, Bool.not(D.is_finite(x)), float.to.str(x),
    Bool.pick(List<&2, U32>, D.is_zero(x), [48], general.p(decimal(x, p, 9999n), p)))

# ffFixed's text: the digits before the point (0 when none), then d
# decimals, the zeros kept (no point when d is 0); no digit: 0.00...,
# without a sign
def fixed.d(r: Rec, +d: Nat) -> List<&2, U32>:
  match r:
    case Rec{+neg, +exp, +ds}:
      +w = Nat.sub(exp, Z())
      +int = Bool.pick(List<&2, U32>, Nat.is_eq(w, 0n), [48], F.cat(List.take(&2, U32, ds, w), F.zeros(Nat.sub(w, List.length(&2, U32, ds)))))
      +frac = List.take(&2, U32, F.cat(F.cat(F.zeros(Nat.sub(Z(), exp)), List.drop(&2, U32, ds, w)), F.zeros(d)), d)
      +body = F.cat(int, Bool.pick(List<&2, U32>, Nat.is_eq(d, 0n), [], Con{46, frac}))
      Bool.pick(List<&2, U32>, empty(ds), F.cat([48], Bool.pick(List<&2, U32>, Nat.is_eq(d, 0n), [], Con{46, F.zeros(d)})), F.cat(sign(neg), body))

def fixed.rec(+x: D.F64, +p: Nat, +d: Nat) -> Rec:
  Bool.pick(Rec, D.is_zero(x), rec.zero(), decimal(x, p, d))

# FloatToStrF(x, ffFixed, p, d), p from 1 to 15: FloatToDecimal(x, p, d),
# the digits before the point and d decimals; NAN and INF as FloatToStr's.
# Only where fixed.fits(p, d, x): past p digits before the point the RTL
# writes another format, not this one
def float.to.str.fixed(+p: Nat, +d: Nat, +x: D.F64) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, Bool.not(D.is_finite(x)), float.to.str(x), fixed.d(fixed.rec(x, p, d), d))

def rec.fits(r: Rec, +p: Nat) -> Bool:
  match r:
    case Rec{neg, +exp, ds}:
      Nat.is_le(exp, Nat.add(Z(), p))

# whether ffFixed writes x as float.to.str.fixed does: not finite, or at
# most p digits before the point
def fixed.fits(+p: Nat, +d: Nat, +x: D.F64) -> Bool:
  Bool.or(Bool.not(D.is_finite(x)), rec.fits(fixed.rec(x, p, d), p))

# d.ddd (d decimals, the zeros kept; no point when d is 0), E, the
# exponent's sign and its digits (one at least)
def sci.text(+neg: Bool, +exp: Nat, +ds: List<&2, U32>, +d: Nat) -> List<&2, U32>:
  +n = Nat.add(d, 1n)
  +all = F.cat(List.take(&2, U32, ds, n), F.zeros(Nat.sub(n, List.length(&2, U32, ds))))
  +one = Nat.add(Z(), 1n)
  +eneg = Nat.is_lt(exp, one)
  +mag = Bool.pick(Nat, eneg, Nat.sub(one, exp), Nat.sub(exp, one))
  F.cat(sign(neg), F.cat(F.lead(all, d, False{}), Con{69, Con{Bool.pick(U32, eneg, 45, 43), H.codes(Nat.show(mag))}}))

def format.e.rec(r: Rec, +d: Nat) -> List<&2, U32>:
  match r:
    case Rec{+neg, +exp, +ds}:
      Bool.pick(List<&2, U32>, empty(ds), sci.text(False{}, Nat.add(Z(), 1n), [], d), sci.text(neg, exp, ds, d))

# FormatFloat("0." followed by d times "0" and "E+0", x) (d from 0 to
# 14; "0E+0" when d is 0): FloatToDecimal at d + 1 digits, the mantissa
# with all its d decimals, the exponent signed always; 0 (and a value
# that rounds to no digit) is 0.000...E+0, without a sign; NAN and INF
# as FloatToStr's
def format.float.e(+d: Nat, +x: D.F64) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, Bool.not(D.is_finite(x)), float.to.str(x),
    Bool.pick(List<&2, U32>, D.is_zero(x), format.e.rec(rec.zero(), d), format.e.rec(decimal(x, Nat.add(d, 1n), 9999n), d)))

def format.rec(r: Rec, +x: D.F64) -> List<&2, U32>:
  match r:
    case Rec{+neg, +exp, +ds}:
      Bool.pick(List<&2, U32>, Nat.is_lt(Nat.add(Z(), 18n), exp), float.to.str(x),
        Bool.pick(List<&2, U32>, empty(ds), [48], F.cat(sign(neg), fixed(exp, ds))))

def format.float(+decimals: Nat, +x: D.F64) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, Bool.or(Bool.not(D.is_finite(x)), D.is_zero(x)), float.to.str(x), format.rec(decimal(x, 15n, decimals), x))
