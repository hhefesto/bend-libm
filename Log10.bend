import Base
import ../bend-collections/src/math/f64.bend as D
import ./Log.bend as L
import ./Log10Tab.bend as LT

# log10(x): glibc 2.42's binary64 log10 (sysdeps/ieee754/dbl-64/e_log10.c,
# Sun's fdlibm), operation for operation on software binary64:
#
#   x = 2^n m, m in [1, 2) (n + 1 and m/2 when n < 0)
#   log10(x) = (n log10_2lo + ivln10 log(m)) + n log10_2hi
#
# log(m) is Log.log, glibc's own (__ieee754_log), so every result has the
# bits glibc's generic code gives (x86-64 without FMA).

def two54() -> D.F64:
  LT.log10_c0()

def ivln10() -> D.F64:
  LT.log10_c1()

def log10_2hi() -> D.F64:
  LT.log10_c2()

def log10_2lo() -> D.F64:
  LT.log10_c3()

# the integer k as a double (exact: |k| < 2^31)
def of_int(+k: U32) -> D.F64:
  Bool.pick(D.F64, U32.is_ge(k, 2147483648), D.neg(D.of_u32((0 - k : U32))), D.of_u32(k))

# x finite, positive, normal; k the binary exponent taken out before (0 or
# -54 as a U32): x = 2^e m, the exponent k + e, m in [1, 2) or [1/2, 1)
def finite(+x: D.F64, +k: U32) -> D.F64:
  +hi = D.word_hi(x)
  +n = (k + U32.shrn(hi, 20n) - 1023 : U32)
  +i = U32.shrn(n, 31n)
  +m = D.of_bits(U32.or(U32.and(hi, 1048575), U32.shln((1023 - i : U32), 20n)), D.word_lo(x))
  +y = of_int((n + i : U32))
  +z = D.add(D.mul(y, log10_2lo()), D.mul(ivln10(), L.log(m)))
  D.add(z, D.mul(y, log10_2hi()))

# x normal or above (inf and NaN give x + x)
def big(+x: D.F64, +k: U32, nonfinite: Bool) -> D.F64:
  match nonfinite:
    case True{}:
      D.add(x, x)
    case False{}:
      finite(x, k)

def scaled(+x: D.F64, +k: U32) -> D.F64:
  big(x, k, U32.is_ge(D.word_hi(x), 2146435072))

# below 2^-1022 (as a signed 64-bit number: zeros, subnormals, negatives)
def low(+x: D.F64, zero: Bool, neg: Bool) -> D.F64:
  match zero neg:
    case True{} _:
      D.div(D.neg(two54()), D.abs(x))
    case False{} True{}:
      D.div(D.sub(x, x), D.sub(x, x))
    case False{} False{}:
      scaled(D.mul(x, two54()), 4294967242)

def log10.at(+x: D.F64, below: Bool) -> D.F64:
  match below:
    case True{}:
      low(x, Bool.and(U32.is_eq(U32.and(D.word_hi(x), 2147483647), 0), U32.is_eq(D.word_lo(x), 0)), U32.is_ge(D.word_hi(x), 2147483648))
    case False{}:
      scaled(x, 0)

def log10(+x: D.F64) -> D.F64:
  +hi = D.word_hi(x)
  log10.at(x, Bool.or(U32.is_ge(hi, 2147483648), U32.is_lt(hi, 1048576)))
