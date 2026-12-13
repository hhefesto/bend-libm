import Base
import ../bend-collections/src/math/f64.bend as D
import ./Tab.bend as T
import ./ExpTab.bend as ET

# exp(x): glibc 2.42's generic binary64 exp (sysdeps/ieee754/dbl-64/e_exp.c,
# Szabolcs Nagy's, from Arm's optimized-routines), operation for operation
# on software binary64, so every result has the bits glibc's generic code
# gives (x86-64 without FMA; with FMA glibc runs a variant that differs in
# rare last bits).
#
#   exp(x) = 2^(k/N) * exp(r), x = k ln2/N + r, |r| <= ln2/2N, N = 128
#
# The ulp error is 0.511 at worst, as glibc's.

def w(+hi: U32, +lo: U32) -> D.F64:
  D.of_bits(hi, lo)

# __exp_data's constants
def inv_ln2_n() -> D.F64:
  w(1080497479, 1697350398)

def neg_ln2_hi_n() -> D.F64:
  w(3212193346, 4277796864)

def neg_ln2_lo_n() -> D.F64:
  w(3171743642, 3164486458)

def shift() -> D.F64:
  w(1127743488, 0)

def c2() -> D.F64:
  w(1071644671, 4294966717)

def c3() -> D.F64:
  w(1069897045, 1431655484)

def c4() -> D.F64:
  w(1067799893, 3474402193)

def c5() -> D.F64:
  w(1065423121, 1738854423)

# the sign and exponent bits
def top12(+x: D.F64) -> U32:
  U32.shrn(D.word_hi(x), 20n)

# y < 1: round y before scaling it into the subnormal range (no double
# rounding)
def sc.small(+scale: D.F64, +y: D.F64, +tmp: D.F64, small: Bool) -> D.F64:
  match small:
    case False{}:
      D.mul(w(1048576, 0), y)
    case True{}:
      +lo0 = D.add(D.sub(scale, y), D.mul(scale, tmp))
      +hi = D.add(D.one(), y)
      +lo = D.add(D.add(D.sub(D.one(), hi), y), lo0)
      +y2 = D.sub(D.add(hi, lo), D.one())
      D.mul(w(1048576, 0), Bool.pick(D.F64, D.eq(y2, D.zero(False{})), D.zero(False{}), y2))

def specialcase.at(+tmp: D.F64, +sh: U32, +sl: U32, positive: Bool) -> D.F64:
  match positive:
    case True{}:
      +scale = w((sh - 1058013184 : U32), sl)
      D.mul(w(2130706432, 0), D.add(scale, D.mul(scale, tmp)))
    case False{}:
      +scale = w((sh + 1071644672 : U32), sl)
      +y = D.add(scale, D.mul(scale, tmp))
      sc.small(scale, y, tmp, D.lt(y, D.one()))

# glibc's specialcase: k > 0 may overflow, k < 0 may underflow
def specialcase(+tmp: D.F64, +sh: U32, +sl: U32, +kil: U32) -> D.F64:
  specialcase.at(tmp, sh, sl, U32.is_zero(U32.and(kil, 2147483648)))

def poly(+tail: D.F64, +r: D.F64) -> D.F64:
  +r2 = D.mul(r, r)
  D.add(D.add(D.add(tail, r), D.mul(r2, D.add(c2(), D.mul(r, c3())))), D.mul(D.mul(r2, r2), D.add(c4(), D.mul(r, c5()))))

def finish(+tmp: D.F64, +sh: U32, +sl: U32, +kil: U32, special: Bool) -> D.F64:
  match special:
    case True{}:
      specialcase(tmp, sh, sl, kil)
    case False{}:
      +scale = w(sh, sl)
      D.add(scale, D.mul(scale, tmp))

def table(+r: D.F64, +kil: U32, row: T.R2, special: Bool) -> D.F64:
  T.R2{+ah, +al, +bh, +bl} = row
  finish(poly(w(ah, al), r), (bh + U32.shln(kil, 13n) : U32), bl, kil, special)

# x = k ln2/N + r; kd rounds through the 1.5*2^52 shift, ki is its bits
def main(+x: D.F64, special: Bool) -> D.F64:
  +kd0 = D.add(D.mul(inv_ln2_n(), x), shift())
  +kil = D.word_lo(kd0)
  +kd = D.sub(kd0, shift())
  +r = D.add(D.add(x, D.mul(kd, neg_ln2_hi_n())), D.mul(kd, neg_ln2_lo_n()))
  table(r, kil, ET.exp_tab(U32.and(kil, 127)), special)

def huge.at(+x: D.F64, minf: Bool, naninf: Bool, neg: Bool) -> D.F64:
  match minf naninf neg:
    case True{} _ _:
      D.zero(False{})
    case False{} True{} _:
      D.add(D.one(), x)
    case False{} False{} True{}:
      D.mul(w(268435456, 0), w(268435456, 0))
    case False{} False{} False{}:
      D.mul(w(1879048192, 0), w(1879048192, 0))

# |x| >= 1024: -inf gives 0, inf and NaN give themselves (1 + x), others
# overflow or underflow as __math_oflow / __math_uflow do
def huge(+x: D.F64, +abstop: U32) -> D.F64:
  +minf = Bool.and(U32.is_eq(D.word_hi(x), 4293918720), U32.is_zero(D.word_lo(x)))
  huge.at(x, minf, U32.is_ge(abstop, 2047), D.signbit(x))

def big(+x: D.F64, +abstop: U32, huge_x: Bool) -> D.F64:
  match huge_x:
    case True{}:
      huge(x, abstop)
    case False{}:
      main(x, True{})

def special(+x: D.F64, +abstop: U32, tiny: Bool) -> D.F64:
  match tiny:
    case True{}:
      D.add(D.one(), x)
    case False{}:
      big(x, abstop, U32.is_ge(abstop, 1033))

def range(+x: D.F64, +abstop: U32, out: Bool) -> D.F64:
  match out:
    case True{}:
      special(x, abstop, U32.is_ge((abstop - 969 : U32), 2147483648))
    case False{}:
      main(x, False{})

# e^x
def exp(+x: D.F64) -> D.F64:
  +abstop = U32.and(top12(x), 2047)
  range(x, abstop, U32.is_ge((abstop - 969 : U32), 63))
