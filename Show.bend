import Base
import ../bend-collections/src/math/f64.bend as D
import ../bend-collections/src/math/num.bend as N
import ../bend-json/Double.bend as DB
import ./Fmt.bend as Fmt

# A binary64 as Haskell writes it: GHC's floatToDigits (Burger and Dybvig's
# shortest digits that read back to the same number, the nearest of them
# when there are several), and the two texts built on them.
#
#   digits(x)   x's shortest digits and exponent: x = 0.d1 d2 ... dn 10^e
#               (x finite, not zero; the sign is not looked at), with e
#               offset by 1000 as Double.bend's db.digits has it
#   show(x)     Haskell's show :: Double -> String: "0.1", "5.0",
#               "1.0e-2", "1.2345678e7", "-0.0", "NaN", "Infinity"
#               (formatRealFloat FFGeneric: fixed for 0.1 <= |x| < 10^7,
#               d.ddde<n> otherwise)
#   aeson(x)    aeson's encoding of toJSON x: null for a NaN or an
#               infinity, "0" for a zero, the digits followed by zeros when
#               x is a whole number below 10^1025 whose shortest digits are
#               the leading ones (Scientific's base10Exponent from 0 to
#               1024), and Scientific's Generic text otherwise ("0.15",
#               "1388.2130084863541", "1.5e-2")
#   gfloat(d, x)  showGFloat (Just d) x "": d decimals, fixed for
#               0.1 <= |x| < 10^7, d.ddde<n> otherwise, the shortest
#               digits rounded half to even (GHC's roundTo)
#   ffloat(d, x)  showFFloat (Just d) x "": d decimals, always fixed
#   efloat(d, x)  showEFloat (Just d) x "": always d.ddde<n>
#               (Haskell's printf "%.<d>g", "%.<d>f" and "%.<d>e" are
#               these three)
#
# The digits are worked out exactly on bend-json's big naturals, as
# Double.bend's db.digits does for the normal numbers. Subnormals, and the
# least normal number 2^-1022, take Burger and Dybvig's symmetric bounds
# (GHC's floatToDigits takes them at the least exponent, where both
# neighbours are 2^-1074 away), with an estimate of the exponent from the
# significand's own length.
#
# The short way: a normal number that is a decimal of few digits, m 10^-k
# with m below 2^50 and k at most 22 (a datum typed with up to 15 digits:
# most of what a project's file and its answers hold), has its digits
# from three operations on doubles a k instead of the big naturals (which
# take a hundred microseconds a number). For k = 0, 1, ...: t = x 10^k
# (10^k is a double exactly up to 10^22), m = t rounded to a whole
# number, and m / 10^k = x, one correctly rounded division of two
# doubles, says that the text m 10^-k reads back as x. The first k that
# passes gives the shortest digits and the only ones of their length:
# x's rounding interval is at most x 2^-52 wide, less than a quarter of
# 10^-k while x 10^k is below 2^50, so at most one decimal of k places
# lies in it, never on its edge (a midpoint has 54 bits and m below 2^50
# cannot make one), and the product's own rounding (below an eighth)
# cannot hide it from the rounding to a whole number. So every k below
# the first that passes has no such text, and the digits are Burger and
# Dybvig's. A number the loop does not settle (t reaches 2^50, or k
# passes 22) goes the exact way, as before.

type Digits is Data:
  Digits{ds: List<&2, Nat>, k: Nat}

# x = m 2^(e - 4000), Double.bend's offset
def db_e(+x: D.F64) -> Nat:
  Nat.sub(Nat.add(Fmt.exp2(x), 4000n), Fmt.Z())

# a k not past the least, from m's length: (e + bits(m) - 1 - 4000) log10 2,
# rounded down, less 2
def guess(+e: Nat, +b: Nat) -> Nat:
  +t = Nat.add(e, Nat.sub(b, 1n))
  Bool.pick(Nat, Nat.is_ge(t, 4000n), Nat.sub(Nat.add(1000n, Nat.div(Nat.mul(Nat.sub(t, 4000n), 30103n), 100000n)), 2n), Nat.sub(Nat.sub(1000n, Nat.div(Nat.add(Nat.mul(Nat.sub(4000n, t), 30103n), 99999n), 100000n)), 2n))

# the least exponent's bounds: both neighbours 2^(e - 4000) away
def low(+m: List<&2, Nat>, +e: Nat) -> DB.db.Dg:
  +r = DB.db.n.shl(m, 1n)
  +s = DB.db.n.shl([1n], Nat.sub(4001n, e))
  DB.db.digits.at(DB.db.k.fix(60n, guess(e, DB.db.n.bits(m)), DB.db.n.add(r, [1n], 0n), s), r, s, [1n], [1n])

def of_dg(g: DB.db.Dg) -> Digits:
  match g:
    case DB.db.Dg{ds, k}:
      Digits{ds, k}

# the digits on the big naturals (every finite number but zero)
def digits.exact(+x: D.F64) -> Digits:
  +m = Fmt.mant(x)
  +e = db_e(x)
  of_dg(DB.db.if(DB.db.Dg, Nat.is_ge(1n, D.exp_field(x)), u => low(m, e), u => DB.db.digits(m, e)))

# ---- the short way ----

# 2^50
def two50() -> D.F64:
  D.of_bits(1125122048, 0)

# 10
def ten() -> D.F64:
  D.of_bits(1076101120, 0)

# 10^8
def e8() -> D.F64:
  D.of_bits(1100470148, 0)

def u32_of(r: Result<&2, &2, N.NumError, U32>) -> U32:
  match r:
    case Done{u}:
      u
    case Fail{_}:
      0

# n's decimal digits before acc, the first digit first (stop: n is used up)
def dig.go(f: Nat, stop: Bool, +n: U32, acc: List<&2, Nat>) -> List<&2, Nat>:
  match f stop:
    case 0n _:
      acc
    case 1n+g True{}:
      acc
    case 1n+g False{}:
      +q = U32.div(n, 10)
      dig.go(g, U32.is_eq(q, 0), q, U32.to_nat(U32.mod(n, 10)) <> acc)

# n's last f decimal digits before acc (zeros in front of a short n)
def dig.pad(f: Nat, +n: U32, acc: List<&2, Nat>) -> List<&2, Nat>:
  match f:
    case 0n:
      acc
    case 1n+g:
      dig.pad(g, U32.div(n, 10), U32.to_nat(U32.mod(n, 10)) <> acc)

# the digits of a 10^8 + b (b below 10^8)
def short.ds(none: Bool, +a: U32, +b: U32) -> List<&2, Nat>:
  match none:
    case True{}:
      dig.go(10n, False{}, b, [])
    case False{}:
      dig.go(10n, False{}, a, dig.pad(8n, b, []))

# m 10^-k (m a whole number from 1 to 2^50) as 0.d1 d2 ... 10^(K - 1000):
# m's digits, less the zeros at their end; m = a 10^8 + b, the quotient
# and the remainder exact (a 10^8 is below 2^53, and m / 10^8 is a
# hundred-millionth or more from a whole number when it is not one, its
# rounding 2^-53 of it)
def short.of(+m: D.F64, +k: Nat) -> Digits:
  +a = D.trunc(D.div(m, e8()))
  +au = u32_of(D.to_u32(a))
  +ds = short.ds(U32.is_eq(au, 0), au, u32_of(D.to_u32(D.sub(m, D.mul(a, e8())))))
  Digits{DB.db.n.norm(ds), Nat.sub(Nat.add(1000n, List.length(&2, Nat, ds)), k)}

# m 10^-k reads back as x (p = 10^k)
def short.hit(+x: D.F64, +p: D.F64, +m: D.F64) -> Bool:
  Bool.and(D.lt(D.zero(False{}), m), D.eq(D.div(m, p), x))

# k's trial is in: small (x 10^k below 2^50), hit and m; f more k's to go
def short.go(f: Nat, small: Bool, hit: Bool, +x: D.F64, +p: D.F64, +k: Nat, +m: D.F64) -> Maybe<&2, Digits>:
  match f small hit:
    case _ False{} _:
      None{}
    case _ True{} True{}:
      Some{short.of(m, k)}
    case 0n True{} False{}:
      None{}
    case 1n+g True{} False{}:
      +p2 = D.mul(p, ten())
      +t = D.mul(x, p2)
      +m2 = D.round(t)
      short.go(g, D.lt(t, two50()), short.hit(x, p2, m2), x, p2, Nat.add(k, 1n), m2)

# x positive and normal: its digits when it is m 10^-k, m below 2^50, k
# from 0 to 22
def short(+x: D.F64) -> Maybe<&2, Digits>:
  +m = D.round(x)
  short.go(22n, D.lt(x, two50()), short.hit(x, D.one(), m), x, D.one(), 0n, m)

def digits.pick(s: Maybe<&2, Digits>, +x: D.F64) -> Digits:
  match s:
    case Some{d}:
      d
    case None{}:
      digits.exact(x)

def digits.try(normal: Bool, +x: D.F64) -> Digits:
  match normal:
    case True{}:
      digits.pick(short(D.abs(x)), x)
    case False{}:
      digits.exact(x)

def digits(+x: D.F64) -> Digits:
  digits.try(D.is_normal(x), x)

# ---- the texts ----

def dstr(ds: List<&2, Nat>) -> String:
  DB.db.dstr(ds, "")

def zeros(n: Nat) -> String:
  match n:
    case 0n:
      ""
    case 1n+p:
      "0" ++ zeros(p)

# a signed exponent, offset by 1000
def signed(+k: Nat) -> String:
  Bool.pick(String, Nat.is_ge(k, 1000n), Nat.show(Nat.sub(k, 1000n)), "-" ++ Nat.show(Nat.sub(1000n, k)))

# d.ddd e<n>: the exponent one less than k's
def exponent(ds: List<&2, Nat>, +k: Nat) -> String:
  match ds:
    case Nil{}:
      "0.0e0"
    case Con{d, Nil{}}:
      Nat.show(d) ++ ".0e" ++ signed(Nat.sub(k, 1n))
    case Con{d, t}:
      Nat.show(d) ++ "." ++ dstr(t) ++ "e" ++ signed(Nat.sub(k, 1n))

def or0(+s: String) -> String:
  Bool.pick(String, String.eq(s, ""), "0", s)

# the first n digits, padded with zeros
def lead(n: Nat, ds: List<&2, Nat>) -> String:
  match n ds:
    case 0n _:
      ""
    case 1n+p Nil{}:
      "0" ++ lead(p, [])
    case 1n+p Con{d, t}:
      Nat.show(d) ++ lead(p, t)

def fixed(+ds: List<&2, Nat>, +k: Nat) -> String:
  Bool.pick(String, Nat.is_ge(1000n, k), "0." ++ zeros(Nat.sub(1000n, k)) ++ dstr(ds), or0(lead(Nat.sub(k, 1000n), ds)) ++ "." ++ or0(dstr(List.drop(&2, Nat, ds, Nat.sub(k, 1000n)))))

# FFGeneric (and Scientific's Generic): fixed when 0 <= e <= 7
def generic(+ds: List<&2, Nat>, +k: Nat) -> String:
  Bool.pick(String, Nat.is_ge(k, 1000n) && Nat.is_ge(1007n, k), fixed(ds, k), exponent(ds, k))

def generic_of(+d: Digits) -> String:
  Digits{+ds, +k} = d
  generic(ds, k)

def sign(+x: D.F64) -> String:
  Bool.pick(String, D.signbit(x), "-", "")

# show :: Double -> String
def show(+x: D.F64) -> String:
  DB.db.if(String, D.is_nan(x), u => "NaN", u => DB.db.if(String, D.is_finite(x), v => sign(x) ++ DB.db.if(String, D.is_zero(x), w => "0.0", w => generic_of(digits(x))), v => sign(x) ++ "Infinity"))

# the digits as a whole number, b zeros after them
def whole(+d: Digits) -> String:
  Digits{+ds, +k} = d
  +n = List.length(&2, Nat, ds)
  +b = Nat.sub(Nat.sub(k, 1000n), n)
  Bool.pick(String, Nat.is_ge(Nat.sub(k, 1000n), n) && Nat.is_ge(1024n, b), dstr(ds) ++ zeros(b), generic(ds, k))

# aeson's encode of toJSON x
def aeson(+x: D.F64) -> String:
  DB.db.if(String, D.is_finite(x), u => DB.db.if(String, D.is_zero(x), v => "0", v => sign(x) ++ whole(digits(x))), u => "null")

# ---- a number of decimals ----

# GHC's roundTo: ds to n digits (zeros after the last), rounded half to
# even, with the carry out of the first digit (1: the digits are 1 and the
# n that follow)
type Rounded is Data:
  Rounded{carry: Nat, ds: List<&2, Nat>}

def zero_digits(n: Nat) -> List<&2, Nat>:
  match n:
    case 0n:
      []
    case 1n+p:
      0n <> zero_digits(p)

def all_zero(ds: List<&2, Nat>) -> Bool:
  match ds:
    case Nil{}:
      True{}
    case Con{d, t}:
      Nat.is_eq(d, 0n) && all_zero(t)

# digit i, the carry from the digits after it added
def carry_into(+i: Nat, r: Rounded) -> Rounded:
  Rounded{+c, +t} = r
  +j = Nat.add(c, i)
  Bool.pick(Rounded, Nat.is_eq(j, 10n), Rounded{1n, 0n <> t}, Rounded{0n, j <> t})

# ev: the digit before is even (GHC starts with True)
def round_go(n: Nat, +ev: Bool, ds: List<&2, Nat>) -> Rounded:
  match n ds:
    case _ Nil{}:
      Rounded{0n, zero_digits(n)}
    case 0n Con{+x, t}:
      Rounded{Bool.pick(Nat, Nat.is_eq(x, 5n) && ev && all_zero(t), 0n, Bool.pick(Nat, Nat.is_ge(x, 5n), 1n, 0n)), []}
    case 1n+p Con{+i, t}:
      carry_into(i, round_go(p, Nat.is_eq(Nat.mod(i, 2n), 0n), t))

def lead_one(r: Rounded) -> Rounded:
  Rounded{+c, +t} = r
  Bool.pick(Rounded, Nat.is_eq(c, 0n), Rounded{0n, t}, Rounded{1n, 1n <> t})

def round_to(n: Nat, ds: List<&2, Nat>) -> Rounded:
  lead_one(round_go(n, True{}, ds))

def init(ds: List<&2, Nat>) -> List<&2, Nat>:
  match ds:
    case Nil{}:
      []
    case Con{d, Nil{}}:
      []
    case Con{d, t}:
      d <> init(t)

def fixed_r(+e: Nat, r: Rounded) -> String:
  Rounded{+c, +ds} = r
  +rs = dstr(List.drop(&2, Nat, ds, Nat.add(e, c)))
  or0(dstr(List.take(&2, Nat, ds, Nat.add(e, c)))) ++ Bool.pick(String, String.eq(rs, ""), "", "." ++ rs)

# FFFixed with dec decimals, e (k - 1000) at least 0
def fixed_at(+dec: Nat, ds: List<&2, Nat>, +e: Nat) -> String:
  fixed_r(e, round_to(Nat.add(dec, e), ds))

def exponent_ds(+one: Bool, +k2: Nat, kept: List<&2, Nat>) -> String:
  match kept:
    case Nil{}:
      "0e0"
    case Con{+d, t}:
      Nat.show(d) ++ Bool.pick(String, one, "", "." ++ dstr(t)) ++ "e" ++ signed(k2)

def exponent_r(+one: Bool, +k: Nat, r: Rounded) -> String:
  Rounded{+c, +r2} = r
  exponent_ds(one, Nat.sub(Nat.add(k, c), 1n), Bool.pick(List<&2, Nat>, Nat.is_eq(c, 0n), r2, init(r2)))

# FFExponent with dec decimals (GHC takes at least one; none writes the
# one digit and no point)
def exponent_at(+dec: Nat, ds: List<&2, Nat>, +k: Nat) -> String:
  +one = Nat.is_eq(dec, 0n)
  exponent_r(one, k, round_to(Bool.pick(Nat, one, 1n, Nat.add(Nat.max(dec, 1n), 1n)), ds))

def gfloat_of(+dec: Nat, d: Digits) -> String:
  Digits{+ds, +k} = d
  Bool.pick(String, Nat.is_ge(k, 1000n) && Nat.is_ge(1007n, k), fixed_at(dec, ds, Nat.sub(k, 1000n)), exponent_at(dec, ds, k))

# showGFloat (Just dec) :: Double -> ShowS, applied to "": fixed with dec
# decimals for 0.1 <= |x| < 10^7 (and zero), d.ddddde<n> otherwise, the
# shortest digits rounded half to even ("0.12" for 0.125 at two, "0.14"
# for 0.135); "-" before a negative number or a negative zero
def gfloat(+dec: Nat, +x: D.F64) -> String:
  DB.db.if(String, D.is_nan(x), u => "NaN", u => sign(x) ++ DB.db.if(String, D.is_finite(x), v => DB.db.if(String, D.is_zero(x), w => fixed_at(dec, [0n], 0n), w => gfloat_of(dec, digits(x))), v => "Infinity"))

# the first digit, then a point and the rest when there is a rest
def point_rest(t: List<&2, Nat>) -> String:
  match t:
    case Nil{}:
      ""
    case Con{d, u}:
      "." ++ dstr(d <> u)

def first_rest(ds: List<&2, Nat>) -> String:
  match ds:
    case Nil{}:
      "0"
    case Con{d, t}:
      Nat.show(d) ++ point_rest(t)

# GHC keeps the carried 1 in front, or puts a 0 there
def below_r(r: Rounded) -> String:
  Rounded{+c, +ds} = r
  first_rest(Bool.pick(List<&2, Nat>, Nat.is_eq(c, 0n), 0n <> ds, ds))

# FFFixed with dec decimals for 0.ds 10^(k - 1000), k below 1000: the
# digits after 1000 - k zeros, rounded to dec of them
def fixed_below(+dec: Nat, ds: List<&2, Nat>, +k: Nat) -> String:
  below_r(round_to(dec, List.append(&2, Nat, zero_digits(Nat.sub(1000n, k)), ds)))

def ffloat_of(+dec: Nat, d: Digits) -> String:
  Digits{+ds, +k} = d
  Bool.pick(String, Nat.is_ge(k, 1000n), fixed_at(dec, ds, Nat.sub(k, 1000n)), fixed_below(dec, ds, k))

# showFFloat (Just dec) x "" (Haskell's printf "%.<dec>f"): dec decimals
# (none and no point at 0), the shortest digits rounded half to even;
# "-" before a negative number or a negative zero ("-0.00")
def ffloat(+dec: Nat, +x: D.F64) -> String:
  DB.db.if(String, D.is_nan(x), u => "NaN", u => sign(x) ++ DB.db.if(String, D.is_finite(x), v => DB.db.if(String, D.is_zero(x), w => fixed_at(dec, [0n], 0n), w => ffloat_of(dec, digits(x))), v => "Infinity"))

def efloat_zero(+dec: Nat) -> String:
  Bool.pick(String, Nat.is_eq(dec, 0n), "0e0", "0." ++ zeros(dec) ++ "e0")

def efloat_of(+dec: Nat, d: Digits) -> String:
  Digits{+ds, +k} = d
  exponent_at(dec, ds, k)

# showEFloat (Just dec) x "" (Haskell's printf "%.<dec>e"): d.ddde<n>
# with dec decimals ("1e4", no point, at 0)
def efloat(+dec: Nat, +x: D.F64) -> String:
  DB.db.if(String, D.is_nan(x), u => "NaN", u => sign(x) ++ DB.db.if(String, D.is_finite(x), v => DB.db.if(String, D.is_zero(x), w => efloat_zero(dec), w => efloat_of(dec, digits(x))), v => "Infinity"))
