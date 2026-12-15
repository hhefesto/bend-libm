import Base
import ../bend-collections/src/math/f64.bend as D
import ./Sse.bend as S

# Exact IEEE-754 binary32 (C float) conversion and arithmetic on software
# binary64 (bend-collections' F64), bit for bit with x86-64 SSE
# (cvtsd2ss, cvtss2sd, addss, subss, mulss, divss).
#
# For binary32 (p = 24) computed in binary64 (q = 53 >= 2p + 2), rounding
# the binary64 sum, difference, product or quotient of exact binary32
# values back to binary32 never double-rounds, normal or subnormal
# (Figueroa 1995 / Roux 2014). NaN payloads and the real indefinite
# (-nan) follow Sse.bend.
#
#   to_bits(x)    binary64 -> IEEE-754 binary32 bits (round to nearest even)
#   of_bits(w)    IEEE-754 binary32 bits -> exact binary64
#   round(x)      of_bits(to_bits(x)) = (double)(float)x
#   add(a, b)     (double)((float)a + (float)b)
#   sub(a, b)     (double)((float)a - (float)b)
#   mul(a, b)     (double)((float)a * (float)b)
#   div(a, b)     (double)((float)a / (float)b)

def round_sub_in(+sign: U32, +e64: U32, +f_hi: U32, +f_lo: U32) -> U32:
  # 874 <= e64 <= 896 => shift = 897 - e64 in 1..23
  +shift_u = U32.sub(897, e64)
  +shift = U32.to_nat(shift_u)
  +sh1 = U32.to_nat(U32.sub(shift_u, 1))
  +sig24 = U32.or(8388608, U32.or(U32.shln(f_hi, 3n), U32.shrn(f_lo, 29n)))
  +rem29 = U32.and(f_lo, 536870911)
  +q = U32.shrn(sig24, shift)
  +half_bit = U32.and(U32.shrn(sig24, sh1), 1)
  +below_mask = U32.sub(U32.shln(1, sh1), 1)
  +sticky = Bool.or(U32.is_ne(U32.and(sig24, below_mask), 0), U32.is_ne(rem29, 0))
  +up = Bool.and(U32.is_eq(half_bit, 1), Bool.or(sticky, U32.is_eq(U32.and(q, 1), 1)))
  U32.add(U32.or(sign, q), Bool.pick(U32, up, 1, 0))

def round_sub_at(under: Bool, half: Bool, +sign: U32, +e64: U32, +f_hi: U32, +f_lo: U32) -> U32:
  match under half:
    case True{} _:
      sign
    case False{} True{}:
      # |x| = (1 + frac) * 2^-150; exact tie to 0 (even) when frac == 0
      +nz = Bool.or(U32.is_ne(f_hi, 0), U32.is_ne(f_lo, 0))
      Bool.pick(U32, nz, U32.or(sign, 1), sign)
    case False{} False{}:
      round_sub_in(sign, e64, f_hi, f_lo)

def round_subnormal(+sign: U32, +e64: U32, +f_hi: U32, +f_lo: U32) -> U32:
  round_sub_at(U32.is_lt(e64, 873), U32.is_eq(e64, 873), sign, e64, f_hi, f_lo)

def round_normal(+sign: U32, +e64: U32, +f_hi: U32, +f_lo: U32) -> U32:
  +e32 = U32.sub(e64, 896)
  +m = U32.or(U32.shln(f_hi, 3n), U32.shrn(f_lo, 29n))
  +rem = U32.and(f_lo, 536870911)
  +above = U32.is_gt(rem, 268435456)
  +tie_odd = Bool.and(U32.is_eq(rem, 268435456), U32.is_eq(U32.and(m, 1), 1))
  +raw = U32.or(U32.or(sign, U32.shln(e32, 23n)), m)
  U32.add(raw, Bool.pick(U32, Bool.or(above, tie_odd), 1, 0))

def to_bits_fin_at(over: Bool, norm: Bool, +sign: U32, +e64: U32, +f_hi: U32, +f_lo: U32) -> U32:
  match over norm:
    case True{} _:
      U32.or(sign, 2139095040)
    case False{} True{}:
      round_normal(sign, e64, f_hi, f_lo)
    case False{} False{}:
      round_subnormal(sign, e64, f_hi, f_lo)

def to_bits_special(+sign: U32, +f_hi: U32, +f_lo: U32) -> U32:
  +is_inf = Bool.and(U32.is_eq(f_hi, 0), U32.is_eq(f_lo, 0))
  +nan_bits = U32.or(U32.or(sign, 2143289344), U32.or(U32.shln(f_hi, 3n), U32.shrn(f_lo, 29n)))
  Bool.pick(U32, is_inf, U32.or(sign, 2139095040), nan_bits)

def to_bits_at(spec: Bool, zr: Bool, +sign: U32, +e64: U32, +f_hi: U32, +f_lo: U32) -> U32:
  match spec zr:
    case True{} _:
      to_bits_special(sign, f_hi, f_lo)
    case False{} True{}:
      sign
    case False{} False{}:
      to_bits_fin_at(U32.is_gt(e64, 1150), U32.is_ge(e64, 897), sign, e64, f_hi, f_lo)

def to_bits(+x: D.F64) -> U32:
  +hi = D.word_hi(x)
  +lo = D.word_lo(x)
  +sign = U32.and(hi, 2147483648)
  +e64 = U32.and(U32.shrn(hi, 20n), 2047)
  +f_hi = U32.and(hi, 1048575)
  to_bits_at(U32.is_eq(e64, 2047), U32.is_eq(e64, 0), sign, e64, f_hi, lo)

def norm_sub_step(low: Bool, +m: U32, +e: U32, rec: U32 -> U32 -> U32 & U32) -> U32 & U32:
  match low:
    case True{}:
      rec(U32.shl(m), U32.sub(e, 1))
    case False{}:
      (m, e)

def norm_sub(fuel: Nat, +m: U32, +e: U32) -> U32 & U32:
  match fuel:
    case 0n:
      (m, e)
    case 1n+p:
      norm_sub_step(U32.is_lt(m, 8388608), m, e, mm => ee => norm_sub(p, mm, ee))

def of_bits_sub_pack(+sign: U32, r: U32 & U32) -> D.F64:
  match r:
    case (+nm, +ne):
      +f23 = U32.and(nm, 8388607)
      +hi = U32.or(U32.or(sign, U32.shln(ne, 20n)), U32.shrn(f23, 3n))
      +lo = U32.shln(f23, 29n)
      D.of_bits(hi, lo)

def of_bits_sub_at(zr: Bool, +sign: U32, +m32: U32) -> D.F64:
  match zr:
    case True{}:
      D.of_bits(sign, 0)
    case False{}:
      of_bits_sub_pack(sign, norm_sub(23n, m32, 897))

def of_bits_spec_at(inf: Bool, +sign: U32, +m32: U32) -> D.F64:
  match inf:
    case True{}:
      D.of_bits(U32.or(sign, 2146435072), 0)
    case False{}:
      +hi = U32.or(U32.or(sign, 2146959360), U32.shrn(m32, 3n))
      +lo = U32.shln(m32, 29n)
      D.of_bits(hi, lo)

def of_bits_at(spec: Bool, sub: Bool, +sign: U32, +e32: U32, +m32: U32) -> D.F64:
  match spec sub:
    case True{} _:
      of_bits_spec_at(U32.is_eq(m32, 0), sign, m32)
    case False{} True{}:
      of_bits_sub_at(U32.is_eq(m32, 0), sign, m32)
    case False{} False{}:
      +e64 = U32.add(e32, 896)
      +hi = U32.or(U32.or(sign, U32.shln(e64, 20n)), U32.shrn(m32, 3n))
      +lo = U32.shln(m32, 29n)
      D.of_bits(hi, lo)

def of_bits(+w: U32) -> D.F64:
  +sign = U32.and(w, 2147483648)
  +e32 = U32.and(U32.shrn(w, 23n), 255)
  +m32 = U32.and(w, 8388607)
  of_bits_at(U32.is_eq(e32, 255), U32.is_eq(e32, 0), sign, e32, m32)

def round(+x: D.F64) -> D.F64:
  of_bits(to_bits(x))

# Bend's own F32 with the binary32 bits w (an F32 can be read as bits,
# F32.bits, but not made from them): (2^23 + f) 2^(e - 150), f 2^-149 for
# e = 0; each a power of two times a whole number below 2^24, so exact.
# A NaN comes back as a NaN, not with w's payload.
def native.mag(+e: U32, +f: U32) -> F32:
  Bool.pick(F32, U32.is_eq(e, 0), (U32.to_f32(f) * F32.pow(2.0, F32.neg(149.0)) : F32), (U32.to_f32(U32.add(f, 8388608)) * F32.pow(2.0, (U32.to_f32(e) - 150.0 : F32)) : F32))

def native.nan(nan: Bool, +m: F32) -> F32:
  Bool.pick(F32, nan, (0.0 / 0.0 : F32), m)

def native(+w: U32) -> F32:
  +e = U32.and(U32.shrn(w, 23n), 255)
  +f = U32.and(w, 8388607)
  +m = native.nan(U32.is_eq(e, 255) && U32.is_ne(f, 0), Bool.pick(F32, U32.is_eq(e, 255), (1.0 / 0.0 : F32), native.mag(e, f)))
  Bool.pick(F32, U32.is_eq(U32.and(w, 2147483648), 0), m, F32.neg(m))

# a binary64 rounded to Bend's own F32 (cvtsd2ss), for drawing or
# anything else F32 is enough for
def to_f32(+x: D.F64) -> F32:
  native(to_bits(x))

def add(+a: D.F64, +b: D.F64) -> D.F64:
  round(S.add(round(a), round(b)))

def sub(+a: D.F64, +b: D.F64) -> D.F64:
  round(S.sub(round(a), round(b)))

def mul(+a: D.F64, +b: D.F64) -> D.F64:
  round(S.mul(round(a), round(b)))

def div(+a: D.F64, +b: D.F64) -> D.F64:
  round(S.div(round(a), round(b)))
