import Base
import ../bend-collections/src/math/f64.bend as D
import ./Tab.bend as T
import ./ExpTab.bend as ET
import ./PowTab.bend as PT
import ./Exp.bend as E
import ./Log.bend as L

# pow(x, y): glibc 2.42's generic binary64 pow (sysdeps/ieee754/dbl-64/e_pow.c,
# Szabolcs Nagy's, from Arm's optimized-routines), operation for operation
# on software binary64, in the order C evaluates it, so every result has
# the bits glibc's generic code gives (x86-64 without FMA: the products
# y*log(x) and r*r are split by masking, not fused).
#
#   pow(x, y) = exp(y log(x)), log(x) as hi + lo (log_inline, about 15 bits
#   past a double), y log(x) as ehi + elo, then exp of the sum (exp_inline)
#
# The ulp error is 0.52 at worst, as glibc's. NaN results are the canonical
# quiet NaN (see Log.bend).

def w(+hi: U32, +lo: U32) -> D.F64:
  D.of_bits(hi, lo)

# ---- log_inline: log(x) = y + tail ----

type Log2 is Data:
  Log2{hi: D.F64, lo: D.F64}

# p = ar3 (A1 + r A2 + ar2 (A3 + r A4 + ar2 (A5 + r A6))); pow_c2.. are A[0..6]
def log.poly(+r: D.F64, +ar2: D.F64, +ar3: D.F64) -> D.F64:
  +i1 = D.add(PT.pow_c7(), D.mul(r, PT.pow_c8()))
  +i2 = D.add(D.add(PT.pow_c5(), D.mul(r, PT.pow_c6())), D.mul(ar2, i1))
  +i3 = D.add(D.add(PT.pow_c3(), D.mul(r, PT.pow_c4())), D.mul(ar2, i2))
  D.mul(ar3, i3)

# row = T[i] (invc, logc, logctail); z = zhi + zlo with zhi its top 32 bits
# rounded, so rhi, rlo and rhi*rhi are exact
def log.tail(+z: D.F64, +zhi: D.F64, +kd: D.F64, row: T.R3) -> Log2:
  T.R3{+ih, +il, +lh, +ll, +th, +tl} = row
  +invc = w(ih, il)
  +zlo = D.sub(z, zhi)
  +rhi = D.sub(D.mul(zhi, invc), D.one())
  +rlo = D.mul(zlo, invc)
  +r = D.add(rhi, rlo)
  +t1 = D.add(D.mul(kd, PT.pow_c0()), w(lh, ll))
  +t2 = D.add(t1, r)
  +lo1 = D.add(D.mul(kd, PT.pow_c1()), w(th, tl))
  +lo2 = D.add(D.sub(t1, t2), r)
  +ar = D.mul(PT.pow_c2(), r)
  +ar2 = D.mul(r, ar)
  +ar3 = D.mul(r, ar2)
  +arhi = D.mul(PT.pow_c2(), rhi)
  +arhi2 = D.mul(rhi, arhi)
  +hi = D.add(t2, arhi2)
  +lo3 = D.mul(rlo, D.add(ar, arhi))
  +lo4 = D.add(D.sub(t2, hi), arhi2)
  +p = log.poly(r, ar2, ar3)
  +lo = D.add(D.add(D.add(D.add(lo1, lo2), lo3), lo4), p)
  +y = D.add(hi, lo)
  Log2{y, D.add(D.sub(hi, y), lo)}

# ix = (hi, lo), positive and normal (or renormalized); OFF = 0x3fe6955500000000
def log_inline(+hi: U32, +lo: U32) -> Log2:
  +tmp = (hi - 1072076117 : U32)
  +i = U32.and(U32.shrn(tmp, 13n), 127)
  +izh = (hi - U32.and(tmp, 4293918720) : U32)
  +zhih = (izh + U32.shrn(lo, 31n) : U32)
  log.tail(w(izh, lo), w(zhih, 0), L.kd(tmp), PT.pow_tab(i))

# ---- exp_inline: sign * exp(x + xtail) ----

def signed(+sb: U32) -> Bool:
  U32.is_ne(sb, 0)

# __math_oflow / __math_uflow: y*y signed, so inf or 0 (and the flags)
def xflow(neg: Bool, +y: D.F64) -> D.F64:
  match neg:
    case True{}:
      D.mul(D.neg(y), y)
    case False{}:
      D.mul(y, y)

def oflow(+sb: U32) -> D.F64:
  xflow(signed(sb), w(1879048192, 0))

def uflow(+sb: U32) -> D.F64:
  xflow(signed(sb), w(268435456, 0))

def ex.zero(+sh: U32, +y: D.F64, zero: Bool) -> D.F64:
  match zero:
    case True{}:
      w(U32.and(sh, 2147483648), 0)
    case False{}:
      y

def ex.one(neg: Bool) -> D.F64:
  match neg:
    case True{}:
      D.neg(D.one())
    case False{}:
      D.one()

# |y| < 1: round y before scaling it into the subnormal range; a zero takes
# the sign of scale
def ex.small(+scale: D.F64, +y: D.F64, +tmp: D.F64, +sh: U32, small: Bool) -> D.F64:
  match small:
    case False{}:
      D.mul(w(1048576, 0), y)
    case True{}:
      +one = ex.one(D.lt(y, D.zero(False{})))
      +lo0 = D.add(D.sub(scale, y), D.mul(scale, tmp))
      +hi = D.add(one, y)
      +lo = D.add(D.add(D.sub(one, hi), y), lo0)
      +y2 = D.sub(D.add(hi, lo), one)
      D.mul(w(1048576, 0), ex.zero(sh, y2, D.eq(y2, D.zero(False{}))))

def ex.special.at(+tmp: D.F64, +sh: U32, +sl: U32, positive: Bool) -> D.F64:
  match positive:
    case True{}:
      +scale = w((sh - 1058013184 : U32), sl)
      D.mul(w(2130706432, 0), D.add(scale, D.mul(scale, tmp)))
    case False{}:
      +sh2 = (sh + 1071644672 : U32)
      +scale = w(sh2, sl)
      +y = D.add(scale, D.mul(scale, tmp))
      ex.small(scale, y, tmp, sh2, D.lt(D.abs(y), D.one()))

# glibc's specialcase: k > 0 may overflow, k < 0 may underflow
def ex.special(+tmp: D.F64, +sh: U32, +sl: U32, +kil: U32) -> D.F64:
  ex.special.at(tmp, sh, sl, U32.is_zero(U32.and(kil, 2147483648)))

def ex.finish(+tmp: D.F64, +sh: U32, +sl: U32, +kil: U32, special: Bool) -> D.F64:
  match special:
    case True{}:
      ex.special(tmp, sh, sl, kil)
    case False{}:
      +scale = w(sh, sl)
      D.add(scale, D.mul(scale, tmp))

# sbits = T[idx + 1] + ((ki + sign_bias) << 45)
def ex.table(+r: D.F64, +kil: U32, +sb: U32, row: T.R2, special: Bool) -> D.F64:
  T.R2{+ah, +al, +bh, +bl} = row
  ex.finish(E.poly(w(ah, al), r), (bh + U32.shln((kil + sb : U32), 13n) : U32), bl, kil, special)

def ex.main(+x: D.F64, +xtail: D.F64, +sb: U32, special: Bool) -> D.F64:
  +kd0 = D.add(D.mul(E.inv_ln2_n(), x), E.shift())
  +kil = D.word_lo(kd0)
  +kd = D.sub(kd0, E.shift())
  +r0 = D.add(D.add(x, D.mul(kd, E.neg_ln2_hi_n())), D.mul(kd, E.neg_ln2_lo_n()))
  ex.table(D.add(r0, xtail), kil, sb, ET.exp_tab(U32.and(kil, 127)), special)

def ex.big(+x: D.F64, +xtail: D.F64, +sb: U32, tiny: Bool, huge: Bool) -> D.F64:
  match tiny huge:
    case True{} _:
      +one = D.add(D.one(), x)
      Bool.pick(D.F64, signed(sb), D.neg(one), one)
    case False{} True{}:
      Bool.pick(D.F64, D.signbit(x), uflow(sb), oflow(sb))
    case False{} False{}:
      ex.main(x, xtail, sb, True{})

def ex.range(+x: D.F64, +xtail: D.F64, +sb: U32, +abstop: U32, out: Bool) -> D.F64:
  match out:
    case True{}:
      ex.big(x, xtail, sb, U32.is_ge((abstop - 969 : U32), 2147483648), U32.is_ge(abstop, 1033))
    case False{}:
      ex.main(x, xtail, sb, False{})

def exp_inline(+x: D.F64, +xtail: D.F64, +sb: U32) -> D.F64:
  +abstop = U32.and(E.top12(x), 2047)
  ex.range(x, xtail, sb, abstop, U32.is_ge((abstop - 969 : U32), 63))

# ---- checkint: 0 not an integer, 1 odd, 2 even (iy non-zero finite) ----

def ci.lowmask(+s: U32) -> U32:
  (U32.shln(1, U32.to_nat(s)) - 1 : U32)

# iy & ((1 << s) - 1), s <= 52
def ci.frac(+hi: U32, +lo: U32, +s: U32, small: Bool) -> Bool:
  match small:
    case True{}:
      U32.is_ne(U32.and(lo, ci.lowmask(s)), 0)
    case False{}:
      Bool.or(U32.is_ne(lo, 0), U32.is_ne(U32.and(hi, ci.lowmask((s - 32 : U32))), 0))

# iy & (1 << s)
def ci.bit(+hi: U32, +lo: U32, +s: U32, small: Bool) -> Bool:
  match small:
    case True{}:
      U32.is_ne(U32.and(U32.shrn(lo, U32.to_nat(s)), 1), 0)
    case False{}:
      U32.is_ne(U32.and(U32.shrn(hi, U32.to_nat((s - 32 : U32))), 1), 0)

def ci.at(+hi: U32, +lo: U32, +e: U32, low: Bool, high: Bool) -> U32:
  match low high:
    case True{} _:
      0
    case False{} True{}:
      2
    case False{} False{}:
      +s = (1075 - e : U32)
      Bool.pick(U32, ci.frac(hi, lo, s, U32.is_lt(s, 32)), 0, Bool.pick(U32, ci.bit(hi, lo, s, U32.is_lt(s, 32)), 1, 2))

def checkint(+hi: U32, +lo: U32) -> U32:
  +e = U32.and(U32.shrn(hi, 20n), 2047)
  ci.at(hi, lo, e, U32.is_lt(e, 1023), U32.is_gt(e, 1075))

# ---- the special cases ----

# 0, infinity or NaN
def zeroinfnan(+hi: U32, +lo: U32) -> Bool:
  +a = U32.and(hi, 2147483647)
  Bool.or(Bool.and(U32.is_zero(a), U32.is_zero(lo)), U32.is_ge(a, 2146435072))

def signaling(+hi: U32, +lo: U32) -> Bool:
  +payload = Bool.or(U32.is_ne(U32.and(hi, 524287), 0), U32.is_ne(lo, 0))
  Bool.and(U32.is_eq(U32.and(hi, 2146959360), 2146435072), payload)

def same(a: Bool, b: Bool) -> Bool:
  Bool.not(Bool.xor(a, b))

# y is 0, infinity or NaN
def special.y(+x: D.F64, +y: D.F64, +xh: U32, +xl: U32, +yh: U32, +yl: U32, yzero: Bool, xone: Bool, nan: Bool, xpm1: Bool, zero: Bool) -> D.F64:
  match yzero xone nan xpm1 zero:
    case True{} _ _ _ _:
      Bool.pick(D.F64, signaling(xh, xl), D.add(x, y), D.one())
    case False{} True{} _ _ _:
      Bool.pick(D.F64, signaling(yh, yl), D.add(x, y), D.one())
    case False{} False{} True{} _ _:
      D.add(x, y)
    case False{} False{} False{} True{} _:
      D.one()
    case False{} False{} False{} False{} True{}:
      D.zero(False{})
    case False{} False{} False{} False{} False{}:
      D.mul(y, y)

# x is 0, infinity or NaN (y is not): x*x, negated for x < 0 and y odd;
# 1/(x*x) for y < 0 (a division by zero for x = 0)
def special.x.at(+x2: D.F64, neg: Bool, divzero: Bool, yneg: Bool) -> D.F64:
  match divzero:
    case True{}:
      D.div(ex.one(neg), D.zero(False{}))
    case False{}:
      Bool.pick(D.F64, yneg, D.div(D.one(), x2), x2)

def special.x(+x: D.F64, +y: D.F64, +xh: U32, +xl: U32, +yh: U32, +yl: U32) -> D.F64:
  +x2 = D.mul(x, x)
  +neg = Bool.and(D.signbit(x), U32.is_eq(checkint(yh, yl), 1))
  +yneg = D.signbit(y)
  +xzero = Bool.and(U32.is_zero(U32.and(xh, 2147483647)), U32.is_zero(xl))
  special.x.at(Bool.pick(D.F64, neg, D.neg(x2), x2), neg, Bool.and(xzero, yneg), yneg)

# ---- the main path ----

def pow.mul(+y: D.F64, +yh: U32, +yl: U32, l: Log2, +sb: U32) -> D.F64:
  Log2{+hi, +lo} = l
  +yhi = w(yh, U32.and(yl, 4160749568))
  +ylo = D.sub(y, yhi)
  +lhi = w(D.word_hi(hi), U32.and(D.word_lo(hi), 4160749568))
  +llo = D.add(D.sub(hi, lhi), lo)
  +ehi = D.mul(yhi, lhi)
  +elo = D.add(D.mul(ylo, lhi), D.mul(y, llo))
  exp_inline(ehi, elo, sb)

def pow.core(+y: D.F64, +ixh: U32, +ixl: U32, +yh: U32, +yl: U32, +sb: U32) -> D.F64:
  pow.mul(y, yh, yl, log_inline(ixh, ixl), sb)

# x subnormal: normalize it so its exponent becomes negative
def pow.sub(+x: D.F64, +y: D.F64, +ixh: U32, +ixl: U32, +yh: U32, +yl: U32, +sb: U32, subnormal: Bool) -> D.F64:
  match subnormal:
    case False{}:
      pow.core(y, ixh, ixl, yh, yl, sb)
    case True{}:
      +t = D.mul(x, w(1127219200, 0))
      pow.core(y, (U32.and(D.word_hi(t), 2147483647) - 54525952 : U32), D.word_lo(t), yh, yl, sb)

# |y| < 2^-65 or |y| >= 2^63 (and x is not 1): 1 +- y, or overflow or underflow
def pow.yextreme(+y: D.F64, +topy: U32, one: Bool, tiny: Bool, above: Bool) -> D.F64:
  match one tiny:
    case True{} _:
      D.one()
    case False{} True{}:
      Bool.pick(D.F64, above, D.add(D.one(), y), D.sub(D.one(), y))
    case False{} False{}:
      Bool.pick(D.F64, same(above, U32.is_lt(topy, 2048)), oflow(0), uflow(0))

def pow.ybig(+x: D.F64, +y: D.F64, +ixh: U32, +ixl: U32, +yh: U32, +yl: U32, +topx: U32, +topy: U32, +sb: U32, big: Bool) -> D.F64:
  match big:
    case True{}:
      +one = Bool.and(U32.is_eq(ixh, 1072693248), U32.is_zero(ixl))
      +above = Bool.or(U32.is_gt(ixh, 1072693248), Bool.and(U32.is_eq(ixh, 1072693248), U32.is_ne(ixl, 0)))
      pow.yextreme(y, topy, one, U32.is_lt(U32.and(topy, 2047), 958), above)
    case False{}:
      pow.sub(x, y, ixh, ixl, yh, yl, sb, U32.is_zero(topx))

def pow.ybig.check(+x: D.F64, +y: D.F64, +ixh: U32, +ixl: U32, +yh: U32, +yl: U32, +topx: U32, +topy: U32, +sb: U32) -> D.F64:
  pow.ybig(x, y, ixh, ixl, yh, yl, topx, topy, sb, U32.is_ge((U32.and(topy, 2047) - 958 : U32), 128))

# x < 0, finite: y must be an integer; odd makes the result negative
def pow.yint(+x: D.F64, +y: D.F64, +xh: U32, +xl: U32, +yh: U32, +yl: U32, +topx: U32, +topy: U32, notint: Bool, odd: Bool) -> D.F64:
  match notint:
    case True{}:
      D.div(D.sub(x, x), D.sub(x, x))
    case False{}:
      pow.ybig.check(x, y, U32.and(xh, 2147483647), xl, yh, yl, U32.and(topx, 2047), topy, Bool.pick(U32, odd, 262144, 0))

def pow.xneg(+x: D.F64, +y: D.F64, +xh: U32, +xl: U32, +yh: U32, +yl: U32, +topx: U32, +topy: U32, neg: Bool) -> D.F64:
  match neg:
    case False{}:
      pow.ybig.check(x, y, xh, xl, yh, yl, topx, topy, 0)
    case True{}:
      +yint = checkint(yh, yl)
      pow.yint(x, y, xh, xl, yh, yl, topx, topy, U32.is_eq(yint, 0), U32.is_eq(yint, 1))

def pow.xzi(+x: D.F64, +y: D.F64, +xh: U32, +xl: U32, +yh: U32, +yl: U32, +topx: U32, +topy: U32, xz: Bool) -> D.F64:
  match xz:
    case True{}:
      special.x(x, y, xh, xl, yh, yl)
    case False{}:
      pow.xneg(x, y, xh, xl, yh, yl, topx, topy, D.signbit(x))

def pow.yzi(+x: D.F64, +y: D.F64, +xh: U32, +xl: U32, +yh: U32, +yl: U32, +topx: U32, +topy: U32, yz: Bool) -> D.F64:
  match yz:
    case True{}:
      +yzero = Bool.and(U32.is_zero(U32.and(yh, 2147483647)), U32.is_zero(yl))
      +xone = Bool.and(U32.is_eq(xh, 1072693248), U32.is_zero(xl))
      +nan = Bool.or(D.is_nan(x), D.is_nan(y))
      +xpm1 = Bool.and(U32.is_eq(U32.and(xh, 2147483647), 1072693248), U32.is_zero(xl))
      +zero = same(U32.is_lt(U32.and(xh, 2147483647), 1072693248), Bool.not(D.signbit(y)))
      special.y(x, y, xh, xl, yh, yl, yzero, xone, nan, xpm1, zero)
    case False{}:
      pow.xzi(x, y, xh, xl, yh, yl, topx, topy, zeroinfnan(xh, xl))

def pow.range(+x: D.F64, +y: D.F64, +xh: U32, +xl: U32, +yh: U32, +yl: U32, +topx: U32, +topy: U32, special: Bool) -> D.F64:
  match special:
    case True{}:
      pow.yzi(x, y, xh, xl, yh, yl, topx, topy, zeroinfnan(yh, yl))
    case False{}:
      pow.core(y, xh, xl, yh, yl, 0)

# special: x < 0x1p-1022 or inf or nan (top12 of x outside [0x001, 0x7ff)),
# or |y| < 0x1p-65 or |y| >= 0x1p63 or nan
def pow(+x: D.F64, +y: D.F64) -> D.F64:
  +xh = D.word_hi(x)
  +xl = D.word_lo(x)
  +yh = D.word_hi(y)
  +yl = D.word_lo(y)
  +topx = U32.shrn(xh, 20n)
  +topy = U32.shrn(yh, 20n)
  +special = Bool.or(U32.is_ge((topx - 1 : U32), 2046), U32.is_ge((U32.and(topy, 2047) - 958 : U32), 128))
  pow.range(x, y, xh, xl, yh, yl, topx, topy, special)
