import Base
import ../bend-collections/src/math/f64.bend as D
import ./Tab.bend as T
import ./AtanTab.bend as AT

# atan(x): glibc 2.42's generic binary64 atan (sysdeps/ieee754/dbl-64/
# s_atan.c, IBM's Accurate Mathematical Library), operation for operation
# on software binary64, so every result has the bits glibc's generic code
# gives (x86-64 without FMA: EMULV is Dekker's product).
#
#   |x| < 1.29e-8        x
#   below 1/16           an odd polynomial
#   1/16 to 1            the table cij at the nearest i/256 and a polynomial
#                        in what is left
#   1 to 16              pi/2 less the same at 1/|x|
#   16 to 5.8e15         pi/2 less the odd polynomial at 1/|x|
#   beyond               +-pi/2
#
# The ulp error is 0.56 at worst, as glibc's.

def w(+hi: U32, +lo: U32) -> D.F64:
  D.of_bits(hi, lo)

def d3() -> D.F64:
  AT.atan_c0()

def d5() -> D.F64:
  AT.atan_c1()

def d7() -> D.F64:
  AT.atan_c2()

def d9() -> D.F64:
  AT.atan_c3()

def d11() -> D.F64:
  AT.atan_c4()

def d13() -> D.F64:
  AT.atan_c5()

def bound_a() -> D.F64:
  AT.atan_c6()

def bound_b() -> D.F64:
  AT.atan_c7()

def bound_c() -> D.F64:
  AT.atan_c8()

def bound_d() -> D.F64:
  AT.atan_c9()

def bound_e() -> D.F64:
  AT.atan_c10()

def hpi() -> D.F64:
  AT.atan_c11()

def mhpi() -> D.F64:
  AT.atan_c12()

def hpi1() -> D.F64:
  AT.atan_c13()

def two52() -> D.F64:
  AT.atan_c14()

def cn() -> D.F64:
  AT.atan_c15()

# 256 (the literal of i's computation)
def k256() -> D.F64:
  w(1081081856, 0)

# d3 + v (d5 + v (d7 + v (d9 + v (d11 + v d13)))), as the code's steps
def poly(+v: D.F64) -> D.F64:
  +y1 = D.add(d11(), D.mul(v, d13()))
  +y2 = D.add(d9(), D.mul(v, y1))
  +y3 = D.add(d7(), D.mul(v, y2))
  +y4 = D.add(d5(), D.mul(v, y3))
  D.add(d3(), D.mul(v, y4))

# the row of cij for t in [1/16, 1]: (TWO52 + 256 t) - TWO52 - 16, read off
# the low word of TWO52 + 256 t
def row(+t: D.F64) -> T.R7:
  AT.atan_tab((D.word_lo(D.add(two52(), D.mul(k256(), t))) - 16 : U32))

# c2 + z (c3 + z (c4 + z (c5 + z c6))), as the code's steps
def tail(+z: D.F64, +c2: D.F64, +c3: D.F64, +c4: D.F64, +c5: D.F64, +c6: D.F64) -> D.F64:
  +y1 = D.add(c5, D.mul(z, c6))
  +y2 = D.add(c4, D.mul(z, y1))
  +y3 = D.add(c3, D.mul(z, y2))
  D.add(c2, D.mul(z, y3))

# EMULV (w, u, t1, t2): w u = t1 + t2 exactly, by Dekker's split (CN = 2^27 + 1)
type Duo is Data:
  Duo{+hi: D.F64, +lo: D.F64}

def emulv(+x: D.F64, +y: D.F64) -> Duo:
  +p = D.mul(cn(), x)
  +hx = D.add(D.sub(x, p), p)
  +tx = D.sub(x, hx)
  +q = D.mul(cn(), y)
  +hy = D.add(D.sub(y, q), q)
  +ty = D.sub(y, hy)
  +z = D.mul(x, y)
  Duo{z, D.add(D.add(D.add(D.sub(D.mul(hx, hy), z), D.mul(hx, ty)), D.mul(tx, hy)), D.mul(tx, ty))}

# ww = w ((1 - t1) - t2): 1/u's error
def werr(+w: D.F64, p: Duo) -> D.F64:
  match p:
    case Duo{+t1, +t2}:
      D.mul(w, D.sub(D.sub(D.one(), t1), t2))

# B <= u < C
def mid(+x: D.F64, +u: D.F64, r: T.R7) -> D.F64:
  match r:
    case T.R7{+ah, +al, +bh, +bl, +ch, +cl, +dh, +dl, +eh, +el, +fh, +fl, +gh, +gl}:
      +z = D.sub(u, w(ah, al))
      +yy = D.mul(tail(z, w(ch, cl), w(dh, dl), w(eh, el), w(fh, fl), w(gh, gl)), z)
      D.copysign(D.add(w(bh, bl), yy), x)

# C <= u < D: at w = 1/u
def high.row(+x: D.F64, +v: D.F64, +ww: D.F64, r: T.R7) -> D.F64:
  match r:
    case T.R7{+ah, +al, +bh, +bl, +ch, +cl, +dh, +dl, +eh, +el, +fh, +fl, +gh, +gl}:
      +z = D.add(D.sub(v, w(ah, al)), ww)
      +yy = D.sub(hpi1(), D.mul(z, tail(z, w(ch, cl), w(dh, dl), w(eh, el), w(fh, fl), w(gh, gl))))
      +t1 = D.sub(hpi(), w(bh, bl))
      D.copysign(D.add(t1, yy), x)

def high(+x: D.F64, +u: D.F64) -> D.F64:
  +v = D.div(D.one(), u)
  high.row(x, v, werr(v, emulv(v, u)), row(v))

# ESUB (x, y, z, zz): z = x - y, zz its error
def esub(+a: D.F64, +b: D.F64) -> Duo:
  +z = D.sub(a, b)
  Duo{z, Bool.pick(D.F64, D.lt(D.abs(b), D.abs(a)), D.sub(D.sub(a, z), b), D.sub(a, D.add(b, z)))}

def huge.at(+x: D.F64, +yy: D.F64, +ww: D.F64, e: Duo) -> D.F64:
  match e:
    case Duo{+t3, +cor}:
      +y2 = D.sub(D.sub(D.add(hpi1(), cor), ww), yy)
      D.copysign(D.add(t3, y2), x)

# D <= u < E: pi/2 less the odd polynomial at w = 1/u
def huge(+x: D.F64, +u: D.F64) -> D.F64:
  +v = D.div(D.one(), u)
  +vv = D.mul(v, v)
  +yy = D.mul(poly(vv), D.mul(v, vv))
  huge.at(x, yy, werr(v, emulv(v, u)), esub(hpi(), v))

# A <= u < B
def small(+x: D.F64) -> D.F64:
  +v = D.mul(x, x)
  D.add(x, D.mul(poly(v), D.mul(x, v)))

def finite(+x: D.F64, +u: D.F64, lt_a: Bool, lt_b: Bool, lt_c: Bool, lt_d: Bool, lt_e: Bool) -> D.F64:
  match lt_a lt_b lt_c lt_d lt_e:
    case True{} _ _ _ _:
      x
    case False{} True{} _ _ _:
      small(x)
    case False{} False{} True{} _ _:
      mid(x, u, row(u))
    case False{} False{} False{} True{} _:
      high(x, u)
    case False{} False{} False{} False{} True{}:
      huge(x, u)
    case False{} False{} False{} False{} False{}:
      Bool.pick(D.F64, D.lt(D.zero(False{}), x), hpi(), mhpi())

def regular(+x: D.F64) -> D.F64:
  +u = Bool.pick(D.F64, D.lt(x, D.zero(False{})), D.neg(x), x)
  finite(x, u, D.lt(u, bound_a()), D.lt(u, bound_b()), D.lt(u, bound_c()), D.lt(u, bound_d()), D.lt(u, bound_e()))

def atan.at(+x: D.F64, nan: Bool) -> D.F64:
  match nan:
    case True{}:
      D.add(x, x)
    case False{}:
      regular(x)

def atan(+x: D.F64) -> D.F64:
  +ux = D.word_hi(x)
  atan.at(x, Bool.and(U32.is_eq(U32.and(ux, 2146435072), 2146435072), Bool.not(U32.is_eq(U32.or(U32.and(ux, 1048575), D.word_lo(x)), 0))))
