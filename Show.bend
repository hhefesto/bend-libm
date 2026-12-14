import Base
import ../bend-collections/src/math/f64.bend as D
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
#
# The digits are worked out exactly on bend-json's big naturals, as
# Double.bend's db.digits does for the normal numbers. Subnormals, and the
# least normal number 2^-1022, take Burger and Dybvig's symmetric bounds
# (GHC's floatToDigits takes them at the least exponent, where both
# neighbours are 2^-1074 away), with an estimate of the exponent from the
# significand's own length.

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

def digits(+x: D.F64) -> Digits:
  +m = Fmt.mant(x)
  +e = db_e(x)
  of_dg(DB.db.if(DB.db.Dg, Nat.is_ge(1n, D.exp_field(x)), u => low(m, e), u => DB.db.digits(m, e)))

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
