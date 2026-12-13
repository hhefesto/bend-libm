import Base
import ../bend-collections/src/math/f64.bend as D

# hypot(x, y): glibc 2.42's binary64 hypot (sysdeps/ieee754/dbl-64/
# e_hypot.c: Borges' corrected sqrt(x^2 + y^2)), operation for operation on
# software binary64. x86-64's glibc has no FMA build of hypot, so this is
# the one every x86-64 runs (the kernel without __FP_FAST_FMA).
#
# With ax = max(|x|, |y|) and ay = min:
#
#   ax > 2^511         ax + ay if ay <= ax 2^-54, else the kernel on both
#                      times 2^-600, divided by 2^-600
#   ay < 2^-459        ax + ay if ax >= ay 2^54, else the kernel on both
#                      over 2^-600, times 2^-600
#   otherwise          ax + ay if ay <= ax 2^-54, else the kernel
#
# An infinity (with no signaling NaN) gives +inf, else a NaN gives NaN.

def two() -> D.F64:
  D.of_bits(1073741824, 0)

def four() -> D.F64:
  D.of_bits(1074790400, 0)

# SCALE 0x1p-600, LARGE_VAL 0x1p+511, TINY_VAL 0x1p-459, EPS 0x1p-54
def scale() -> D.F64:
  D.of_bits(443547648, 0)

def large() -> D.F64:
  D.of_bits(1608515584, 0)

def tiny() -> D.F64:
  D.of_bits(591396864, 0)

def eps() -> D.F64:
  D.of_bits(1016070144, 0)

# h corrected by (t1 + t2)/(2h); near: h <= 2 ay
def kernel.at(+ax: D.F64, +ay: D.F64, +h: D.F64, near: Bool) -> D.F64:
  match near:
    case True{}:
      +delta = D.sub(h, ay)
      +t1 = D.mul(ax, D.sub(D.mul(two(), delta), ax))
      +t2 = D.mul(D.sub(delta, D.mul(two(), D.sub(ax, ay))), delta)
      D.sub(h, D.div(D.add(t1, t2), D.mul(two(), h)))
    case False{}:
      +delta = D.sub(h, ax)
      +t1 = D.mul(D.mul(two(), delta), D.sub(ax, D.mul(two(), ay)))
      +t2 = D.add(D.mul(D.sub(D.mul(four(), delta), ay), ay), D.mul(delta, delta))
      D.sub(h, D.div(D.add(t1, t2), D.mul(two(), h)))

# ax >= ay >= 0, their squares and (ax - ay)'s neither overflowing nor
# underflowing
def kernel(+ax: D.F64, +ay: D.F64) -> D.F64:
  +h = D.sqrt(D.add(D.mul(ax, ax), D.mul(ay, ay)))
  kernel.at(ax, ay, h, D.le(h, D.mul(two(), ay)))

def big(+ax: D.F64, +ay: D.F64, near: Bool) -> D.F64:
  match near:
    case True{}:
      D.add(ax, ay)
    case False{}:
      D.div(kernel(D.mul(ax, scale()), D.mul(ay, scale())), scale())

def small(+ax: D.F64, +ay: D.F64, far: Bool) -> D.F64:
  match far:
    case True{}:
      D.add(ax, ay)
    case False{}:
      D.mul(kernel(D.div(ax, scale()), D.div(ay, scale())), scale())

def common(+ax: D.F64, +ay: D.F64, near: Bool) -> D.F64:
  match near:
    case True{}:
      D.add(ax, ay)
    case False{}:
      kernel(ax, ay)

def ordered(+ax: D.F64, +ay: D.F64, is_big: Bool, is_small: Bool) -> D.F64:
  match is_big is_small:
    case True{} _:
      big(ax, ay, D.le(ay, D.mul(ax, eps())))
    case False{} True{}:
      small(ax, ay, D.le(D.div(ay, eps()), ax))
    case False{} False{}:
      common(ax, ay, D.le(ay, D.mul(ax, eps())))

# x, y: |x|, |y|
def magnitudes(+x: D.F64, +y: D.F64) -> D.F64:
  +ax = Bool.pick(D.F64, D.lt(x, y), y, x)
  +ay = Bool.pick(D.F64, D.lt(x, y), x, y)
  ordered(ax, ay, D.lt(large(), ax), D.lt(ay, tiny()))

# a NaN whose quiet bit (the fraction's top) is 0
def is_snan(+x: D.F64) -> Bool:
  Bool.and(D.is_nan(x), U32.is_zero(U32.and(D.word_hi(x), 524288)))

def hypot.at(+x: D.F64, +y: D.F64, finite: Bool, inf: Bool) -> D.F64:
  match finite:
    case True{}:
      magnitudes(D.abs(x), D.abs(y))
    case False{}:
      Bool.pick(D.F64, inf, D.inf(False{}), D.add(x, y))

def hypot(+x: D.F64, +y: D.F64) -> D.F64:
  +inf = Bool.and(Bool.or(D.is_inf(x), D.is_inf(y)), Bool.not(Bool.or(is_snan(x), is_snan(y))))
  hypot.at(x, y, Bool.and(D.is_finite(x), D.is_finite(y)), inf)
