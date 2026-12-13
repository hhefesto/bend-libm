import Base
import ../bend-collections/src/math/f64.bend as D
import ./Exp.bend as E
import ./ErfTab.bend as ET

# erf(x) and erfc(x): glibc 2.42's binary64 erf and erfc (sysdeps/ieee754/
# dbl-64/s_erf.c, Sun's fdlibm), operation for operation on software
# binary64 and on Exp.exp where the C calls __ieee754_exp, so every result
# has glibc's generic bits. By |x|:
#
#   below 0.84375      x + x R(x^2), R a ratio of polynomials (erfc: 1 less
#                      that, or 1/2 less (x - 1/2 + x R) from 1/4 on)
#   0.84375 to 1.25    erx + P(s)/Q(s) at s = |x| - 1
#   1.25 to 1/0.35     1 less exp(-z^2 - 0.5625) exp((z - x)(z + x) + R/S)/x
#   1/0.35 to 6 (28)   the same with other R and S (z: x with its low word 0)
#   beyond             1 (erfc: 0 or 2), rounded from 1 - 1e-300
#
# NaN in, NaN out; erf(+-inf) = +-1, erfc(+inf) = 0, erfc(-inf) = 2.

def tiny() -> D.F64:
  ET.erf_c0()

def half() -> D.F64:
  ET.erf_c1()

def one() -> D.F64:
  ET.erf_c2()

def two() -> D.F64:
  ET.erf_c3()

def erx() -> D.F64:
  ET.erf_c4()

def efx() -> D.F64:
  ET.erf_c5()

# 16, 0.0625, 0.5625: the code's literals
def k16() -> D.F64:
  D.of_bits(1076887552, 0)

def k1_16() -> D.F64:
  D.of_bits(1068498944, 0)

def k9_16() -> D.F64:
  D.of_bits(1071775744, 0)

# 1 for ix at or above t, else 0
def ge(+ix: U32, t: U32) -> U32:
  Bool.pick(U32, U32.is_lt(ix, t), 0, 1)

# y = r/s at z = x^2 (|x| < 0.84375), as the code's steps
def small.y(+x: D.F64) -> D.F64:
  +z = D.mul(x, x)
  +r1 = D.add(ET.erf_pp0(), D.mul(z, ET.erf_pp1()))
  +z2 = D.mul(z, z)
  +r2 = D.add(ET.erf_pp2(), D.mul(z, ET.erf_pp3()))
  +z4 = D.mul(z2, z2)
  +s1 = D.add(one(), D.mul(z, ET.erf_qq1()))
  +s2 = D.add(ET.erf_qq2(), D.mul(z, ET.erf_qq3()))
  +s3 = D.add(ET.erf_qq4(), D.mul(z, ET.erf_qq5()))
  +r = D.add(D.add(r1, D.mul(z2, r2)), D.mul(z4, ET.erf_pp4()))
  +s = D.add(D.add(s1, D.mul(z2, s2)), D.mul(z4, s3))
  D.div(r, s)

# P/Q at s = |x| - 1 (0.84375 <= |x| < 1.25)
def mid.pq(+x: D.F64) -> D.F64:
  +s = D.sub(D.abs(x), one())
  +p1 = D.add(ET.erf_pa0(), D.mul(s, ET.erf_pa1()))
  +s2 = D.mul(s, s)
  +q1 = D.add(one(), D.mul(s, ET.erf_qa1()))
  +s4 = D.mul(s2, s2)
  +p2 = D.add(ET.erf_pa2(), D.mul(s, ET.erf_pa3()))
  +s6 = D.mul(s4, s2)
  +q2 = D.add(ET.erf_qa2(), D.mul(s, ET.erf_qa3()))
  +p3 = D.add(ET.erf_pa4(), D.mul(s, ET.erf_pa5()))
  +q3 = D.add(ET.erf_qa4(), D.mul(s, ET.erf_qa5()))
  +p = D.add(D.add(D.add(p1, D.mul(s2, p2)), D.mul(s4, p3)), D.mul(s6, ET.erf_pa6()))
  +q = D.add(D.add(D.add(q1, D.mul(s2, q2)), D.mul(s4, q3)), D.mul(s6, ET.erf_qa6()))
  D.div(p, q)

# R/S at s = 1/x^2 for 1.25 <= x < 1/0.35
def tail.a(+s: D.F64) -> D.F64:
  +r1 = D.add(ET.erf_ra0(), D.mul(s, ET.erf_ra1()))
  +s2 = D.mul(s, s)
  +q1 = D.add(one(), D.mul(s, ET.erf_sa1()))
  +s4 = D.mul(s2, s2)
  +r2 = D.add(ET.erf_ra2(), D.mul(s, ET.erf_ra3()))
  +s6 = D.mul(s4, s2)
  +q2 = D.add(ET.erf_sa2(), D.mul(s, ET.erf_sa3()))
  +s8 = D.mul(s4, s4)
  +r3 = D.add(ET.erf_ra4(), D.mul(s, ET.erf_ra5()))
  +q3 = D.add(ET.erf_sa4(), D.mul(s, ET.erf_sa5()))
  +r4 = D.add(ET.erf_ra6(), D.mul(s, ET.erf_ra7()))
  +q4 = D.add(ET.erf_sa6(), D.mul(s, ET.erf_sa7()))
  +r = D.add(D.add(D.add(r1, D.mul(s2, r2)), D.mul(s4, r3)), D.mul(s6, r4))
  +q = D.add(D.add(D.add(D.add(q1, D.mul(s2, q2)), D.mul(s4, q3)), D.mul(s6, q4)), D.mul(s8, ET.erf_sa8()))
  D.div(r, q)

# R/S at s = 1/x^2 for x >= 1/0.35
def tail.b(+s: D.F64) -> D.F64:
  +r1 = D.add(ET.erf_rb0(), D.mul(s, ET.erf_rb1()))
  +s2 = D.mul(s, s)
  +q1 = D.add(one(), D.mul(s, ET.erf_sb1()))
  +s4 = D.mul(s2, s2)
  +r2 = D.add(ET.erf_rb2(), D.mul(s, ET.erf_rb3()))
  +s6 = D.mul(s4, s2)
  +q2 = D.add(ET.erf_sb2(), D.mul(s, ET.erf_sb3()))
  +r3 = D.add(ET.erf_rb4(), D.mul(s, ET.erf_rb5()))
  +q3 = D.add(ET.erf_sb4(), D.mul(s, ET.erf_sb5()))
  +q4 = D.add(ET.erf_sb6(), D.mul(s, ET.erf_sb7()))
  +r = D.add(D.add(D.add(r1, D.mul(s2, r2)), D.mul(s4, r3)), D.mul(s6, ET.erf_rb6()))
  +q = D.add(D.add(D.add(q1, D.mul(s2, q2)), D.mul(s4, q3)), D.mul(s6, q4))
  D.div(r, q)

# r/x = exp(-z^2 - 0.5625) exp((z - x)(z + x) + R/S) / x, x = |x| and z = x
# with its low word 0
def tail.r(+ax: D.F64, +rs: D.F64) -> D.F64:
  +z = D.of_bits(D.word_hi(ax), 0)
  +r = D.mul(E.exp(D.sub(D.mul(D.neg(z), z), k9_16())), E.exp(D.add(D.mul(D.sub(z, ax), D.add(z, ax)), rs)))
  D.div(r, ax)

# R/S: tail.a below the bound, tail.b from it on
def tail.rs(+s: D.F64, b: Bool) -> D.F64:
  match b:
    case True{}:
      tail.b(s)
    case False{}:
      tail.a(s)

# r/x for |x| with tail.b from high word bound on (erf's bound is
# 0x4006DB6E, erfc's 0x4006DB6D)
def tail(+x: D.F64, +ix: U32, bound: U32) -> D.F64:
  +ax = D.abs(x)
  tail.r(ax, tail.rs(D.div(one(), D.mul(ax, ax)), U32.is_le(bound, ix)))

# ---- erf ----

def erf.small(+x: D.F64) -> D.F64:
  D.add(x, D.mul(x, small.y(x)))

def erf.mid(+x: D.F64, neg: Bool) -> D.F64:
  match neg:
    case True{}:
      D.sub(D.neg(erx()), mid.pq(x))
    case False{}:
      D.add(erx(), mid.pq(x))

def erf.tail(+x: D.F64, +ix: U32, neg: Bool) -> D.F64:
  match neg:
    case True{}:
      D.sub(tail(x, ix, 1074191214), one())
    case False{}:
      D.sub(one(), tail(x, ix, 1074191214))

# k: how many of 0x00800000, 0x3e300000, 0x3feb0000, 0x3ff40000,
# 0x4006DB6E, 0x40180000, 0x7ff00000 are at or below |x|'s high word ix
def erf.at(+x: D.F64, +ix: U32, +neg: Bool, k: U32) -> D.F64:
  match k:
    case 0:
      D.mul(k1_16(), D.add(D.mul(k16(), x), D.mul(D.mul(k16(), efx()), x)))
    case 1:
      D.add(x, D.mul(efx(), x))
    case 2:
      erf.small(x)
    case 3:
      erf.mid(x, neg)
    case 4:
      erf.tail(x, ix, neg)
    case 5:
      erf.tail(x, ix, neg)
    case 6:
      Bool.pick(D.F64, neg, D.sub(tiny(), one()), D.sub(one(), tiny()))
    case _:
      D.add(Bool.pick(D.F64, neg, D.neg(one()), one()), D.div(one(), x))

def erf(+x: D.F64) -> D.F64:
  +hx = D.word_hi(x)
  +ix = U32.and(hx, 2147483647)
  +k = (ge(ix, 8388608) + ge(ix, 1043333120) + ge(ix, 1072365568) + ge(ix, 1072955392) + ge(ix, 1074191214) + ge(ix, 1075314688) + ge(ix, 2146435072) : U32)
  erf.at(x, ix, U32.is_le(2147483648, hx), k)

# ---- erfc ----

# from 1/4 on (x positive): 1/2 - (x y + (x - 1/2))
def erfc.small.at(+x: D.F64, +y: D.F64, low: Bool) -> D.F64:
  match low:
    case True{}:
      D.sub(one(), D.add(x, D.mul(x, y)))
    case False{}:
      D.sub(half(), D.add(D.mul(x, y), D.sub(x, half())))

# the C's test is hx < 0x3fd00000 on the signed high word: true for any
# negative x
def erfc.small(+x: D.F64, +ix: U32, neg: Bool) -> D.F64:
  erfc.small.at(x, small.y(x), Bool.or(neg, U32.is_lt(ix, 1070596096)))

def erfc.mid(+x: D.F64, neg: Bool) -> D.F64:
  match neg:
    case True{}:
      D.add(one(), D.add(erx(), mid.pq(x)))
    case False{}:
      D.sub(D.sub(one(), erx()), mid.pq(x))

def erfc.tail(+x: D.F64, +ix: U32, neg: Bool) -> D.F64:
  match neg:
    case True{}:
      D.sub(two(), tail(x, ix, 1074191213))
    case False{}:
      tail(x, ix, 1074191213)

# below 28 and from 1/0.35 on: 2 - tiny for x < -6
def erfc.far(+x: D.F64, +ix: U32, neg: Bool, minus6: Bool) -> D.F64:
  match minus6:
    case True{}:
      D.sub(two(), tiny())
    case False{}:
      erfc.tail(x, ix, neg)

# k: how many of 0x3c700000, 0x3feb0000, 0x3ff40000, 0x4006DB6D,
# 0x403c0000, 0x7ff00000 are at or below |x|'s high word ix
def erfc.at(+x: D.F64, +ix: U32, +neg: Bool, k: U32) -> D.F64:
  match k:
    case 0:
      D.sub(one(), x)
    case 1:
      erfc.small(x, ix, neg)
    case 2:
      erfc.mid(x, neg)
    case 3:
      erfc.tail(x, ix, neg)
    case 4:
      erfc.far(x, ix, neg, Bool.and(neg, U32.is_le(1075314688, ix)))
    case 5:
      Bool.pick(D.F64, neg, D.sub(two(), tiny()), D.mul(tiny(), tiny()))
    case _:
      D.add(Bool.pick(D.F64, neg, two(), D.zero(False{})), D.div(one(), x))

def erfc(+x: D.F64) -> D.F64:
  +hx = D.word_hi(x)
  +ix = U32.and(hx, 2147483647)
  +k = (ge(ix, 1013972992) + ge(ix, 1072365568) + ge(ix, 1072955392) + ge(ix, 1074191213) + ge(ix, 1077673984) + ge(ix, 2146435072) : U32)
  erfc.at(x, ix, U32.is_le(2147483648, hx), k)
