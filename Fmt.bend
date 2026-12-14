import Base
import ../bend-collections/src/math/f64.bend as D
import ../bend-json/Double.bend as DB
import ./Hex.bend as H

# A binary64 as printf writes it: the conversions %e %f %g (and %E %F %G)
# with C's flags (- + space # 0), a field width and a precision, as glibc
# 2.42 writes them in the C locale. A binary64 is a dyadic rational, so its
# decimal digits are exact: they are rounded once, at the precision asked,
# a tie going to the even digit, which is what glibc's __printf_fp does in
# the default rounding mode. Infinities and NaNs are inf and nan (INF, NAN
# for the upper-case conversions), signed as glibc signs them (-nan for a
# NaN whose sign bit is set), padded with spaces even under the 0 flag.
#
#   spec(s)       the conversion a directive names: "%g", "%9.6g",
#                 "%-+#012.3e", "%.17g" (no length modifier, no '*'; a
#                 directive that ends without a conversion is %g's)
#   format(c, x)  x's text under c, as a String
#   codes(c, x)   the same, as character codes
#
# %g follows C: P is the precision (6 when none is given, 1 when it is 0),
# X the exponent %e would show at precision P - 1, after its rounding; %f
# at precision P - 1 - X when P > X >= -4, %e at P - 1 otherwise, then the
# trailing zeros of the fraction and a bare point go (unless #).
#
# One glibc quirk is kept: when %g's rounding carries a number that %f
# would show (X = P - 1 before it) into %e's range, glibc keeps the
# fraction digits %f had, none, so %#g of 999999.5 is "1.e+06" (C asks
# for "1.00000e+06"). Without # both are "1e+06".
#
# Worked out on bend-json's big naturals (Double.bend's db.n), as Dec.bend,
# its inverse, is. Tested against glibc's snprintf (test/FmtTest.bend); not
# proved.

# signed exponents are naturals offset by Z
def Z() -> Nat:
  1000000n

# ---- the conversion ----

type Spec is Data:
  Spec{+left: Bool, +plus: Bool, +space: Bool, +alt: Bool, +zero: Bool, +width: Nat, +prec: Nat, +given: Bool, +conv: U32}

# a directive read so far: phase 0 the flags, 1 the width, 2 the
# precision, 3 done
type Rd is Data:
  Rd{+phase: U32, +spec: Spec}

def is_digit(+c: U32) -> Bool:
  Bool.and(U32.is_le(48, c), U32.is_le(c, 57))

def digit(+c: U32) -> Nat:
  U32.to_nat(U32.sub(c, 48))

def rd.flag(+c: U32, s: Spec) -> Rd:
  match s:
    case Spec{+l, +p, +sp, +a, +z, +w, +pr, +g, +cv}:
      Bool.pick(Rd, U32.is_eq(c, 45), Rd{0, Spec{True{}, p, sp, a, z, w, pr, g, cv}},
        Bool.pick(Rd, U32.is_eq(c, 43), Rd{0, Spec{l, True{}, sp, a, z, w, pr, g, cv}},
          Bool.pick(Rd, U32.is_eq(c, 32), Rd{0, Spec{l, p, True{}, a, z, w, pr, g, cv}},
            Bool.pick(Rd, U32.is_eq(c, 35), Rd{0, Spec{l, p, sp, True{}, z, w, pr, g, cv}},
              Bool.pick(Rd, U32.is_eq(c, 48), Rd{0, Spec{l, p, sp, a, True{}, w, pr, g, cv}},
                Bool.pick(Rd, U32.is_eq(c, 37), Rd{0, Spec{l, p, sp, a, z, w, pr, g, cv}},
                  Bool.pick(Rd, is_digit(c), Rd{1, Spec{l, p, sp, a, z, digit(c), pr, g, cv}},
                    Bool.pick(Rd, U32.is_eq(c, 46), Rd{2, Spec{l, p, sp, a, z, w, 0n, True{}, cv}},
                      Rd{3, Spec{l, p, sp, a, z, w, pr, g, c}}))))))))

def rd.width(+c: U32, s: Spec) -> Rd:
  match s:
    case Spec{+l, +p, +sp, +a, +z, +w, +pr, +g, +cv}:
      Bool.pick(Rd, is_digit(c), Rd{1, Spec{l, p, sp, a, z, Nat.add(Nat.mul(w, 10n), digit(c)), pr, g, cv}},
        Bool.pick(Rd, U32.is_eq(c, 46), Rd{2, Spec{l, p, sp, a, z, w, 0n, True{}, cv}},
          Rd{3, Spec{l, p, sp, a, z, w, pr, g, c}}))

def rd.prec(+c: U32, s: Spec) -> Rd:
  match s:
    case Spec{+l, +p, +sp, +a, +z, +w, +pr, +g, +cv}:
      Bool.pick(Rd, is_digit(c), Rd{2, Spec{l, p, sp, a, z, w, Nat.add(Nat.mul(pr, 10n), digit(c)), g, cv}},
        Rd{3, Spec{l, p, sp, a, z, w, pr, g, c}})

def rd.step(+c: U32, r: Rd) -> Rd:
  match r:
    case Rd{+ph, +s}:
      match ph:
        case 0:
          rd.flag(c, s)
        case 1:
          rd.width(c, s)
        case 2:
          rd.prec(c, s)
        case _:
          Rd{3, s}

def rd.go(cs: List<&2, U32>, +r: Rd) -> Rd:
  match cs:
    case Nil{}:
      r
    case Con{+c, t}:
      rd.go(t, rd.step(c, r))

def rd.spec(r: Rd) -> Spec:
  match r:
    case Rd{ph, s}:
      s

def spec(s: String) -> Spec:
  rd.spec(rd.go(H.codes(s), Rd{0, Spec{False{}, False{}, False{}, False{}, False{}, 0n, 6n, False{}, 103}}))

# ---- the number ----

# x's significand as a big natural, the hidden bit with it (0 for a zero)
def mant(+x: D.F64) -> List<&2, Nat>:
  +lo = D.word_lo(x)
  +hi = D.word_hi(x)
  +top = U32.add(U32.and(U32.shrn(hi, 16n), 15), Bool.pick(U32, Nat.is_gt(D.exp_field(x), 0n), 16, 0))
  DB.db.n.norm([U32.to_nat(U32.and(lo, 65535)), U32.to_nat(U32.shrn(lo, 16n)), U32.to_nat(U32.and(hi, 65535)), U32.to_nat(top)])

# the place of its last bit: x = mant(x) 2^(exp2(x) - Z)
def exp2(+x: D.F64) -> Nat:
  +ef = D.exp_field(x)
  Bool.pick(Nat, Nat.is_gt(ef, 0n), Nat.sub(Nat.add(Z(), ef), 1075n), Nat.sub(Z(), 1074n))

def qr.r(d: DB.db.QR) -> Nat:
  match d:
    case DB.db.QR{q, r}:
      r

def odd(+q: List<&2, Nat>) -> Bool:
  Nat.is_eq(Nat.mod(DB.db.n.low(q), 2n), 1n)

# q, and the remainder r of a division by b: q + 1 when r is past half of
# b, or half of it and q is odd
def near(d: DB.db.DM, +b: List<&2, Nat>) -> List<&2, Nat>:
  match d:
    case DB.db.DM{+q, +r}:
      +c = DB.db.n.cmp(DB.db.n.shl(r, 1n), b)
      Bool.pick(List<&2, Nat>, Bool.or(U32.is_eq(c, 2), Bool.and(U32.is_eq(c, 1), odd(q))), DB.db.n.addk(q, 1n), q)

# q2 (the quotient with one more bit, that bit first to go) and a sticky
# bit for what went below it
def near.bits(d: DB.db.SR) -> List<&2, Nat>:
  match d:
    case DB.db.SR{+q2, +st}:
      +q = DB.db.sr.q(DB.db.n.shr(q2, 1n))
      Bool.pick(List<&2, Nat>, Bool.and(odd(q2), Bool.or(st, odd(q))), DB.db.n.addk(q, 1n), q)

# a 2^-j, rounded (j at least 1)
def near.shift(+a: List<&2, Nat>, +j: Nat) -> List<&2, Nat>:
  near.bits(DB.db.n.shr(a, Nat.sub(j, 1n)))

# a / 10^u 2^-j... the general case: a / b, rounded
def near.div(+a: List<&2, Nat>, +b: List<&2, Nat>) -> List<&2, Nat>:
  near(DB.db.n.divmod(a, b), b)

# (the divisor's power of ten u, its power of two j)
def scaled.at(+a: List<&2, Nat>, +u: Nat, +j: Nat) -> List<&2, Nat>:
  DB.db.if(List<&2, Nat>, Nat.is_eq(u, 0n),
    v => DB.db.if(List<&2, Nat>, Nat.is_eq(j, 0n), w => a, w => near.shift(a, j)),
    v => near.div(a, DB.db.n.shl(DB.db.n.pow10(u), j)))

# m 2^(e - Z) 10^(k - Z), rounded to an integer, a tie to the even one
def scaled(+m: List<&2, Nat>, +e: Nat, +k: Nat) -> List<&2, Nat>:
  scaled.at(DB.db.n.shl(DB.db.n.mul(m, DB.db.n.pow10(Nat.sub(k, Z()))), Nat.sub(e, Z())), Nat.sub(Z(), k), Nat.sub(Z(), e))

# m 2^(e - Z) >= 10^(j - Z)
def ge10(+m: List<&2, Nat>, +e: Nat, +j: Nat) -> Bool:
  +a = DB.db.n.shl(DB.db.n.mul(m, DB.db.n.pow10(Nat.sub(Z(), j))), Nat.sub(e, Z()))
  +b = DB.db.n.shl(DB.db.n.pow10(Nat.sub(j, Z())), Nat.sub(Z(), e))
  Bool.not(U32.is_eq(DB.db.n.cmp(a, b), 0))

# from x (offset by Z) up while m 2^(e - Z) >= 10^(x + 1 - Z), f times at
# most
def up10(f: Nat, +m: List<&2, Nat>, +e: Nat, +x: Nat) -> Nat:
  match f:
    case 0n:
      x
    case 1n+g:
      DB.db.if(Nat, ge10(m, e, Nat.add(x, 1n)), v => up10(g, m, e, Nat.add(x, 1n)), v => x)

# floor(log10 v) for v in [2^(t - Z), 2^(t + 1 - Z)), or up to three below
# it: t log10(2) with 0.30103 (a hair above log10(2)), less one
def low10(+t: Nat) -> Nat:
  Bool.pick(Nat, Nat.is_ge(t, Z()),
    Nat.sub(Nat.add(Z(), Nat.div(Nat.mul(Nat.sub(t, Z()), 30103n), 100000n)), 1n),
    Nat.sub(Z(), Nat.add(Nat.div(Nat.add(Nat.mul(Nat.sub(Z(), t), 30103n), 99999n), 100000n), 1n)))

# floor(log10(m 2^(e - Z))) offset by Z, m not 0
def dexp(+m: List<&2, Nat>, +e: Nat) -> Nat:
  up10(4n, m, e, low10(Nat.sub(Nat.add(DB.db.n.bits(m), e), 1n)))

# ---- digits ----

def show.go(f: Nat, +a: List<&2, Nat>, +acc: List<&2, U32>) -> List<&2, U32>:
  match f:
    case 0n:
      acc
    case 1n+g:
      +d = DB.db.n.divk(a, 10n)
      DB.db.if(List<&2, U32>, DB.db.n.is0(a), v => acc, v => show.go(g, DB.db.qr.q(d), Con{U32.add(48, U32.from_nat(qr.r(d))), acc}))

# a big natural's decimal digits (a 16-bit limb holds under 5 of them)
def show(+a: List<&2, Nat>) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, DB.db.n.is0(a), [48], show.go(Nat.add(Nat.mul(List.length(&2, Nat, a), 5n), 1n), a, []))

def cat(a: List<&2, U32>, b: List<&2, U32>) -> List<&2, U32>:
  List.append(&2, U32, a, b)

def zeros(n: Nat) -> List<&2, U32>:
  List.replicate(U32, n, 48)

def spaces(n: Nat) -> List<&2, U32>:
  List.replicate(U32, n, 32)

# ds, the digits of an integer N, as N 10^-p: one digit at least before
# the point, the point when p > 0 or alt
def fixed(+ds: List<&2, U32>, +p: Nat, +alt: Bool) -> List<&2, U32>:
  +all = cat(zeros(Nat.sub(Nat.add(p, 1n), List.length(&2, U32, ds))), ds)
  +i = Nat.sub(List.length(&2, U32, all), p)
  cat(List.take(&2, U32, all, i), Bool.pick(List<&2, U32>, Bool.or(Nat.is_gt(p, 0n), alt), Con{46, List.drop(&2, U32, all, i)}, []))

# ds (p + 1 digits) as d.ddd, the point when p > 0 or alt
def lead(+ds: List<&2, U32>, +p: Nat, +alt: Bool) -> List<&2, U32>:
  cat(List.take(&2, U32, ds, 1n), Bool.pick(List<&2, U32>, Bool.or(Nat.is_gt(p, 0n), alt), Con{46, List.drop(&2, U32, ds, 1n)}, []))

# e+XX: the sign always, two digits at least
def expo(+upper: Bool, +x: Nat) -> List<&2, U32>:
  +neg = Nat.is_lt(x, Z())
  +mag = Bool.pick(Nat, neg, Nat.sub(Z(), x), Nat.sub(x, Z()))
  Con{Bool.pick(U32, upper, 69, 101), Con{Bool.pick(U32, neg, 45, 43), cat(Bool.pick(List<&2, U32>, Nat.is_lt(mag, 10n), [48], []), show(DB.db.n.of(mag)))}}

# (reversed) the zeros at the end, then a point left bare
def strip.zeros(rs: List<&2, U32>) -> List<&2, U32>:
  match rs:
    case Nil{}:
      []
    case Con{+c, +t}:
      Bool.pick(List<&2, U32>, U32.is_eq(c, 48), strip.zeros(t), Con{c, t})

def strip.point(rs: List<&2, U32>) -> List<&2, U32>:
  match rs:
    case Nil{}:
      []
    case Con{+c, +t}:
      Bool.pick(List<&2, U32>, U32.is_eq(c, 46), t, Con{c, t})

# %g's trailing zeros, when s has a point (keep: #)
def strip(+s: List<&2, U32>, +point: Bool, +keep: Bool) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, Bool.and(point, Bool.not(keep)), List.reverse(&2, U32, strip.point(strip.zeros(List.reverse(&2, U32, s)))), s)

# ---- the three styles (x finite; m its significand, e its exponent) ----

def style.f(+m: List<&2, Nat>, +e: Nat, +p: Nat, +alt: Bool) -> List<&2, U32>:
  fixed(show(scaled(m, e, Nat.add(Z(), p))), p, alt)

# N: the p + 1 digits of m 2^(e - Z) 10^(p - (x - Z)), rounded, x its
# exponent; 10^(p + 1) when the rounding carried
def carried(+n: List<&2, Nat>, +p: Nat) -> Bool:
  U32.is_eq(DB.db.n.cmp(n, DB.db.n.pow10(Nat.add(p, 1n))), 1)

def style.e.at(+n: List<&2, Nat>, +x: Nat, +p: Nat, +alt: Bool, +upper: Bool, +keep: Bool, c: Bool) -> List<&2, U32>:
  match c:
    case True{}:
      cat(strip(lead(show(DB.db.n.pow10(p)), p, alt), Bool.or(Nat.is_gt(p, 0n), alt), keep), expo(upper, Nat.add(x, 1n)))
    case False{}:
      cat(strip(lead(show(n), p, alt), Bool.or(Nat.is_gt(p, 0n), alt), keep), expo(upper, x))

def style.e.n(+m: List<&2, Nat>, +e: Nat, +x: Nat, +p: Nat) -> List<&2, Nat>:
  scaled(m, e, Nat.sub(Nat.add(Nat.add(Z(), p), Z()), x))

# %e at precision p (keep: no %g stripping)
def style.e(+m: List<&2, Nat>, +e: Nat, +p: Nat, +alt: Bool, +upper: Bool, +keep: Bool) -> List<&2, U32>:
  +x = dexp(m, e)
  +n = style.e.n(m, e, x, p)
  style.e.at(n, x, p, alt, upper, keep, carried(n, p))

# %g: P (at least 1); x0 the exponent before rounding, n the P digits
def style.g.at(+m: List<&2, Nat>, +e: Nat, +pp: Nat, +alt: Bool, +upper: Bool, +x0: Nat, +n: List<&2, Nat>, +c: Bool) -> List<&2, U32>:
  +x = Bool.pick(Nat, c, Nat.add(x0, 1n), x0)
  +f = Bool.and(Nat.is_gt(Nat.add(Z(), pp), x), Nat.is_ge(Nat.add(x, 4n), Z()))
  +pf = Nat.sub(Nat.sub(Nat.add(Z(), pp), 1n), x)
  DB.db.if(List<&2, U32>, f,
    v => strip(fixed(show(DB.db.if(List<&2, Nat>, c, w => scaled(m, e, Nat.add(Z(), pf)), w => n)), pf, alt), Bool.or(Nat.is_gt(pf, 0n), alt), alt),
    v => DB.db.if(List<&2, U32>, Bool.and(c, Nat.is_eq(x, Nat.add(Z(), pp))),
      w => Con{49, cat(Bool.pick(List<&2, U32>, alt, [46], []), expo(upper, x))},
      w => style.e.at(n, x0, Nat.sub(pp, 1n), alt, upper, alt, c)))

def style.g(+m: List<&2, Nat>, +e: Nat, +pp: Nat, +alt: Bool, +upper: Bool) -> List<&2, U32>:
  +x0 = dexp(m, e)
  +n = style.e.n(m, e, x0, Nat.sub(pp, 1n))
  style.g.at(m, e, pp, alt, upper, x0, n, carried(n, Nat.sub(pp, 1n)))

# a zero: 0, 0.000, 0.000e+00
def zero.at(+p: Nat, +alt: Bool, +upper: Bool, +k: U32) -> List<&2, U32>:
  match k:
    case 0:
      cat(lead(zeros(Nat.add(p, 1n)), p, alt), expo(upper, Z()))
    case 1:
      fixed([48], p, alt)
    case _:
      +pf = Nat.sub(Nat.max(p, 1n), 1n)
      strip(fixed([48], pf, alt), Bool.or(Nat.is_gt(pf, 0n), alt), alt)

# 0 e, 1 f, 2 g
def kind(+c: U32) -> U32:
  Bool.pick(U32, Bool.or(U32.is_eq(c, 101), U32.is_eq(c, 69)), 0, Bool.pick(U32, Bool.or(U32.is_eq(c, 102), U32.is_eq(c, 70)), 1, 2))

def upper(+c: U32) -> Bool:
  Bool.or(U32.is_eq(c, 69), Bool.or(U32.is_eq(c, 70), U32.is_eq(c, 71)))

def nonzero(+x: D.F64, +p: Nat, +alt: Bool, +up: Bool, k: U32) -> List<&2, U32>:
  match k:
    case 0:
      style.e(mant(x), exp2(x), p, alt, up, True{})
    case 1:
      style.f(mant(x), exp2(x), p, alt)
    case _:
      style.g(mant(x), exp2(x), Nat.max(p, 1n), alt, up)

def finite.at(+x: D.F64, +p: Nat, +alt: Bool, +up: Bool, +k: U32, z: Bool) -> List<&2, U32>:
  match z:
    case True{}:
      zero.at(p, alt, up, k)
    case False{}:
      nonzero(x, p, alt, up, k)

# the text without its sign: (digits, finite?)
def body(+x: D.F64, +p: Nat, +alt: Bool, +c: U32) -> List<&2, U32>:
  +up = upper(c)
  Bool.pick(List<&2, U32>, D.is_nan(x), H.codes(Bool.pick(String, up, "NAN", "nan")),
    Bool.pick(List<&2, U32>, D.is_inf(x), H.codes(Bool.pick(String, up, "INF", "inf")),
      finite.at(x, p, alt, up, kind(c), D.is_zero(x))))

def sign(+x: D.F64, +plus: Bool, +space: Bool) -> List<&2, U32>:
  Bool.pick(List<&2, U32>, D.signbit(x), [45], Bool.pick(List<&2, U32>, plus, [43], Bool.pick(List<&2, U32>, space, [32], [])))

# the field: the sign, the body, padded to the width (left: spaces after;
# zero, for a finite x: zeros after the sign; spaces before otherwise)
def field(+s: List<&2, U32>, +b: List<&2, U32>, +width: Nat, +left: Bool, +zero: Bool) -> List<&2, U32>:
  +gap = Nat.sub(width, Nat.add(List.length(&2, U32, s), List.length(&2, U32, b)))
  Bool.pick(List<&2, U32>, left, cat(cat(s, b), spaces(gap)), Bool.pick(List<&2, U32>, zero, cat(s, cat(zeros(gap), b)), cat(spaces(gap), cat(s, b))))

def codes(+c: Spec, +x: D.F64) -> List<&2, U32>:
  match c:
    case Spec{+l, +p, +sp, +a, +z, +w, +pr, +g, +cv}:
      field(sign(x, p, sp), body(x, pr, a, cv), w, l, Bool.and(z, D.is_finite(x)))

def string(cs: List<&2, U32>) -> String:
  match cs:
    case Nil{}:
      SNil{}
    case Con{+c, t}:
      SCon{Chr{c}, string(t)}

def format(+c: Spec, +x: D.F64) -> String:
  string(codes(c, x))
