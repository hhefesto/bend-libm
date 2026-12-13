import Base
import ../bend-collections/src/math/f64.bend as D
import ./Tab.bend as T
import ./LogTab.bend as LT

# log(x): glibc 2.42's generic binary64 log (sysdeps/ieee754/dbl-64/e_log.c,
# Szabolcs Nagy's, from Arm's optimized-routines), operation for operation
# on software binary64, in the order C evaluates it, so every result has
# the bits glibc's generic code gives (x86-64 without FMA: r is
# (z - chi - clo)*invc through __log_data.tab2, not fma(z, invc, -1)).
#
#   log(x) = k ln2 + log(c) + log1p(z/c - 1), x = 2^k z, z in [OFF, 2 OFF)
#
# Near 1 (1 - 0x1p-4 <= x < 1 + 0x1.09p-4) a degree 11 polynomial in
# r = x - 1 with r^2/2 split exactly. The ulp error is 0.52 at worst, as
# glibc's. NaN results are the canonical quiet NaN (x86 keeps a NaN
# argument's payload and gives 0xfff8... for log of a negative number).
#
# LT.log_c0 ln2hi, log_c1 ln2lo, log_c2..log_c12 B[0..10], log_c13..17 A[0..4]

def w(+hi: U32, +lo: U32) -> D.F64:
  D.of_bits(hi, lo)

# y = r^3 (B1 + r B2 + r^2 B3 + r^3 (B4 + r B5 + r^2 B6 + r^3 (B7 + r B8 + r^2 B9 + r^3 B10)))
def near.poly(+r: D.F64, +r2: D.F64, +r3: D.F64) -> D.F64:
  +i2 = D.add(D.add(D.add(LT.log_c9(), D.mul(r, LT.log_c10())), D.mul(r2, LT.log_c11())), D.mul(r3, LT.log_c12()))
  +i1 = D.add(D.add(D.add(LT.log_c6(), D.mul(r, LT.log_c7())), D.mul(r2, LT.log_c8())), D.mul(r3, i2))
  +i0 = D.add(D.add(D.add(LT.log_c3(), D.mul(r, LT.log_c4())), D.mul(r2, LT.log_c5())), D.mul(r3, i1))
  D.mul(r3, i0)

# x close to 1; x == 1 gives +0 in every rounding mode
def near(+x: D.F64, one: Bool) -> D.F64:
  match one:
    case True{}:
      D.zero(False{})
    case False{}:
      +r = D.sub(x, D.one())
      +r2 = D.mul(r, r)
      +r3 = D.mul(r, r2)
      +y = near.poly(r, r2, r3)
      +w27 = D.mul(r, w(1101004800, 0))
      +rhi = D.sub(D.add(r, w27), w27)
      +rlo = D.sub(r, rhi)
      +ww = D.mul(D.mul(rhi, rhi), LT.log_c2())
      +hi = D.add(r, ww)
      +lo0 = D.add(D.sub(r, hi), ww)
      +lo = D.add(lo0, D.mul(D.mul(LT.log_c2(), rlo), D.add(rhi, r)))
      D.add(D.add(y, lo), hi)

# (double) k, k = (int64_t) tmp >> 52 (an arithmetic shift of tmp's high word)
def kd.at(+t: U32, neg: Bool) -> D.F64:
  match neg:
    case False{}:
      D.of_u32(U32.shrn(t, 20n))
    case True{}:
      D.neg(D.of_u32((U32.shrn((4294967295 - t : U32), 20n) + 1 : U32)))

def kd(+t: U32) -> D.F64:
  kd.at(t, U32.is_ne(U32.and(t, 2147483648), 0))

# t = T[i] (invc, logc), t2 = T2[i] (chi, clo)
def main.poly(+z: D.F64, +k: D.F64, t: T.R2, t2: T.R2) -> D.F64:
  T.R2{+ih, +il, +lh, +ll} = t
  T.R2{+ch, +cl, +oh, +ol} = t2
  +r = D.mul(D.sub(D.sub(z, w(ch, cl)), w(oh, ol)), w(ih, il))
  +wv = D.add(D.mul(k, LT.log_c0()), w(lh, ll))
  +hi = D.add(wv, r)
  +lo = D.add(D.add(D.sub(wv, hi), r), D.mul(k, LT.log_c1()))
  +r2 = D.mul(r, r)
  +p = D.mul(D.mul(r, r2), D.add(D.add(LT.log_c14(), D.mul(r, LT.log_c15())), D.mul(r2, D.add(LT.log_c16(), D.mul(r, LT.log_c17())))))
  D.add(D.add(D.add(lo, D.mul(r2, LT.log_c13())), p), hi)

# ix = (hi, lo) normal (or renormalized): tmp = ix - OFF, OFF = 0x3fe6000000000000
def main(+hi: U32, +lo: U32) -> D.F64:
  +tmp = (hi - 1072037888 : U32)
  +i = U32.and(U32.shrn(tmp, 13n), 127)
  +z = w((hi - U32.and(tmp, 4293918720) : U32), lo)
  main.poly(z, kd(tmp), LT.log_tab(i), LT.log_tab2(i))

# subnormal x: x 0x1p52, its exponent field less 52
def sub(+x: D.F64) -> D.F64:
  +y = D.mul(x, w(1127219200, 0))
  main((D.word_hi(y) - 54525952 : U32), D.word_lo(y))

# negative, -inf or NaN: __math_invalid
def bad(+x: D.F64, invalid: Bool) -> D.F64:
  match invalid:
    case True{}:
      D.div(D.sub(x, x), D.sub(x, x))
    case False{}:
      sub(x)

def inf(+x: D.F64, +hi: U32, is_inf: Bool) -> D.F64:
  match is_inf:
    case True{}:
      x
    case False{}:
      bad(x, U32.is_ge(U32.shrn(hi, 16n), 32752))

# +-0: __math_divzero (1), -inf
def zero(+x: D.F64, +hi: U32, +lo: U32, z: Bool) -> D.F64:
  match z:
    case True{}:
      D.inf(True{})
    case False{}:
      inf(x, hi, Bool.and(U32.is_eq(hi, 2146435072), U32.is_zero(lo)))

# x < 0x1p-1022 or inf or nan
def special(+x: D.F64, +hi: U32, +lo: U32, s: Bool) -> D.F64:
  match s:
    case True{}:
      zero(x, hi, lo, Bool.and(U32.is_zero(U32.and(hi, 2147483647)), U32.is_zero(lo)))
    case False{}:
      main(hi, lo)

def range(+x: D.F64, +hi: U32, +lo: U32, close: Bool) -> D.F64:
  match close:
    case True{}:
      near(x, Bool.and(U32.is_eq(hi, 1072693248), U32.is_zero(lo)))
    case False{}:
      special(x, hi, lo, U32.is_ge((U32.shrn(hi, 16n) - 16 : U32), 32736))

# ix - asuint64 (1 - 0x1p-4) < asuint64 (1 + 0x1.09p-4) - asuint64 (1 - 0x1p-4)
def log(+x: D.F64) -> D.F64:
  +hi = D.word_hi(x)
  +lo = D.word_lo(x)
  range(x, hi, lo, U32.is_lt((hi - 1072562176 : U32), 198912))
