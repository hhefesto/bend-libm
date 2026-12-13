import Base
import ../bend-collections/src/math/f64.bend as D
import ./Tab.bend as T
import ./SinTab.bend as ST

# sin(x) and cos(x): glibc 2.42's generic binary64 sin and cos
# (sysdeps/ieee754/dbl-64/s_sin.c, IBM's Accurate Mathematical Library, with
# branred.c's reduction of large arguments), operation for operation on
# software binary64, so every result has the bits glibc's generic code gives
# (x86-64 without FMA).
#
#   |x| < 0.855469        a Taylor polynomial (|x| < 0.126) or the table
#                         __sincostab at the nearest i/128 and a polynomial
#                         in what is left
#   0.855469 to 2.426265  the other function at pi/2 - |x|
#   up to 105414350       x less n pi/2 to 136 bits (reduce_sincos)
#   beyond                x less n pi/2 with 2/pi in base 2^24 (__branred)
#   inf, NaN              NaN
#
# The ulp error is 0.548 at worst, as glibc's.

def w(+hi: U32, +lo: U32) -> D.F64:
  D.of_bits(hi, lo)

def zero() -> D.F64:
  D.zero(False{})

def half() -> D.F64:
  w(1071644672, 0)

# usncs.h's constants
def s1() -> D.F64:
  ST.sin_c0()

def s2() -> D.F64:
  ST.sin_c1()

def s3() -> D.F64:
  ST.sin_c2()

def s4() -> D.F64:
  ST.sin_c3()

def s5() -> D.F64:
  ST.sin_c4()

def big() -> D.F64:
  ST.sin_c7()

def hp0() -> D.F64:
  ST.sin_c8()

def hp1() -> D.F64:
  ST.sin_c9()

def mp1() -> D.F64:
  ST.sin_c10()

def mp2() -> D.F64:
  ST.sin_c11()

def pp3() -> D.F64:
  ST.sin_c13()

def pp4() -> D.F64:
  ST.sin_c14()

def hpinv() -> D.F64:
  ST.sin_c15()

def toint() -> D.F64:
  ST.sin_c16()

# s_sin.c's
def sn3() -> D.F64:
  ST.sin_c17()

def sn5() -> D.F64:
  ST.sin_c18()

def cs2() -> D.F64:
  ST.sin_c19()

def cs4() -> D.F64:
  ST.sin_c20()

def cs6() -> D.F64:
  ST.sin_c21()

def taylor_bound() -> D.F64:
  ST.sin_c22()

# ---- the table and the polynomials ----

# TAYLOR_SIN (x * x, x, dx): x - x^3/3! + x^5/5! - x^7/7! + x^9/9! - dx x^2/2 + dx
def taylor(+x: D.F64, +dx: D.F64) -> D.F64:
  +xx = D.mul(x, x)
  +p = D.add(D.mul(D.add(D.mul(D.add(D.mul(D.add(D.mul(s5(), xx), s4()), xx), s3()), xx), s2()), xx), s1())
  +t = D.add(D.mul(D.sub(D.mul(p, x), D.mul(half(), dx)), xx), dx)
  D.add(x, t)

# (sn, ssn, cs, ccs: sin and cos at i/128, each in two parts)
def do_cos.row(+s: D.F64, +c: D.F64, r: T.R4) -> D.F64:
  match r:
    case T.R4{+snh, +snl, +ssnh, +ssnl, +csh, +csl, +ccsh, +ccsl}:
      +sn = w(snh, snl)
      +ssn = w(ssnh, ssnl)
      +cs = w(csh, csl)
      +ccs = w(ccsh, ccsl)
      +cor = D.sub(D.sub(D.sub(ccs, D.mul(s, ssn)), D.mul(cs, c)), D.mul(sn, s))
      D.add(cs, cor)

# do_cos's work, dx's sign already fixed: u = big + |x| holds the table's
# row in its low word
def do_cos.at(+x: D.F64, +dx: D.F64) -> D.F64:
  +ax = D.abs(x)
  +u = D.add(big(), ax)
  +y = D.add(D.sub(ax, D.sub(u, big())), dx)
  +xx = D.mul(y, y)
  +s = D.add(y, D.mul(D.mul(y, xx), D.add(sn3(), D.mul(xx, sn5()))))
  +c = D.mul(xx, D.add(cs2(), D.mul(xx, D.add(cs4(), D.mul(xx, cs6())))))
  do_cos.row(s, c, ST.sin_tab(D.word_lo(u)))

# cos(x + dx)
def do_cos(+x: D.F64, +dx: D.F64) -> D.F64:
  do_cos.at(x, Bool.pick(D.F64, D.lt(x, zero()), D.neg(dx), dx))

def do_sin.row(+xold: D.F64, +s: D.F64, +c: D.F64, r: T.R4) -> D.F64:
  match r:
    case T.R4{+snh, +snl, +ssnh, +ssnl, +csh, +csl, +ccsh, +ccsl}:
      +sn = w(snh, snl)
      +ssn = w(ssnh, ssnl)
      +cs = w(csh, csl)
      +ccs = w(ccsh, ccsl)
      +cor = D.add(D.sub(D.add(ssn, D.mul(s, ccs)), D.mul(sn, c)), D.mul(cs, s))
      D.copysign(D.add(sn, cor), xold)

def do_sin.table(+xold: D.F64, +x: D.F64, +dx: D.F64) -> D.F64:
  +ax = D.abs(x)
  +u = D.add(big(), ax)
  +y = D.sub(ax, D.sub(u, big()))
  +xx = D.mul(y, y)
  +s = D.add(y, D.add(dx, D.mul(D.mul(y, xx), D.add(sn3(), D.mul(xx, sn5())))))
  +c = D.add(D.mul(y, dx), D.mul(xx, D.add(cs2(), D.mul(xx, D.add(cs4(), D.mul(xx, cs6()))))))
  do_sin.row(xold, s, c, ST.sin_tab(D.word_lo(u)))

def do_sin.at(+x: D.F64, +dx: D.F64, small: Bool) -> D.F64:
  match small:
    case True{}:
      taylor(x, dx)
    case False{}:
      do_sin.table(x, x, Bool.pick(D.F64, D.le(x, zero()), D.neg(dx), dx))

# sin(x + dx)
def do_sin(+x: D.F64, +dx: D.F64) -> D.F64:
  do_sin.at(x, dx, D.lt(D.abs(x), taylor_bound()))

# ---- range reduction ----

# x = n pi/2 + a + da, n mod 4
type Red is Data:
  Red{+a: D.F64, +da: D.F64, +n: U32}

# reduce_sincos: |x| < 105414350, pi/2 in four parts (mp1, mp2, pp3, pp4)
def reduce(+x: D.F64) -> Red:
  +t = D.add(D.mul(x, hpinv()), toint())
  +xn = D.sub(t, toint())
  +y = D.sub(D.sub(x, D.mul(xn, mp1())), D.mul(xn, mp2()))
  +n = U32.and(D.word_lo(t), 3)
  +t1 = D.mul(xn, pp3())
  +t2 = D.sub(y, t1)
  +db = D.sub(D.sub(y, t2), t1)
  +t3 = D.mul(xn, pp4())
  +b = D.sub(t2, t3)
  Red{b, D.add(db, D.sub(D.sub(t2, b), t3)), n}

# branred.c's constants
def br_t576() -> D.F64:
  ST.br_c0()

def br_tm600() -> D.F64:
  ST.br_c1()

def br_tm24() -> D.F64:
  ST.br_c2()

def br_big() -> D.F64:
  ST.br_c3()

def br_big1() -> D.F64:
  ST.br_c4()

def br_hp0() -> D.F64:
  ST.br_c5()

def br_hp1() -> D.F64:
  ST.br_c6()

def br_mp1() -> D.F64:
  ST.br_c7()

def br_mp2() -> D.F64:
  ST.br_c8()

def split() -> D.F64:
  ST.br_c9()

def r1(r: T.R1) -> D.F64:
  match r:
    case T.R1{+h, +l}:
      w(h, l)

def toverp(+i: U32) -> D.F64:
  r1(ST.toverp(i))

# one part's sum (whole quarters, a multiple of 4 taken out), and its b + bb
type Part is Data:
  Part{+b: D.F64, +bb: D.F64, +sum: D.F64}

# s = (r + big) - big, r's nearest integer
def whole(+r: D.F64) -> D.F64:
  D.sub(D.add(r, br_big()), br_big())

# (r0..r5 the products; the first three made fractions, their integers in
# sum)
def part.r(+r0: D.F64, +r1: D.F64, +r2: D.F64, +r3: D.F64, +r4: D.F64, +r5: D.F64, +sum: D.F64) -> Part:
  +t = D.add(D.add(D.add(D.add(D.add(D.add(zero(), r5), r4), r3), r2), r1), r0)
  +bb = D.add(D.add(D.add(D.add(D.add(D.sub(r0, t), r1), r2), r3), r4), r5)
  +s = whole(t)
  +sum1 = D.add(sum, s)
  +t1 = D.sub(t, s)
  +b = D.add(t1, bb)
  +bb1 = D.add(D.sub(t1, b), bb)
  +s1 = D.sub(D.add(sum1, br_big1()), br_big1())
  Part{b, bb1, D.sub(sum1, s1)}

# x times 2/pi from toverp[k] on, k from x's exponent: six products
def part(+x: D.F64) -> Part:
  +e = U32.and(U32.shrn(D.word_hi(x), 20n), 2047)
  +k = Bool.pick(U32, U32.is_lt(e, 450), 0, U32.div((e - 450 : U32), 24))
  +g0 = w((D.word_hi(br_t576()) - U32.shln((k * 24 : U32), 20n) : U32), D.word_lo(br_t576()))
  +g1 = D.mul(g0, br_tm24())
  +g2 = D.mul(g1, br_tm24())
  +g3 = D.mul(g2, br_tm24())
  +g4 = D.mul(g3, br_tm24())
  +g5 = D.mul(g4, br_tm24())
  +r0 = D.mul(D.mul(x, toverp(k)), g0)
  +r1 = D.mul(D.mul(x, toverp((k + 1 : U32))), g1)
  +r2 = D.mul(D.mul(x, toverp((k + 2 : U32))), g2)
  +r3 = D.mul(D.mul(x, toverp((k + 3 : U32))), g3)
  +r4 = D.mul(D.mul(x, toverp((k + 4 : U32))), g4)
  +r5 = D.mul(D.mul(x, toverp((k + 5 : U32))), g5)
  +s0 = whole(r0)
  +s1 = whole(r1)
  +s2 = whole(r2)
  +sum = D.add(D.add(D.add(zero(), s0), s1), s2)
  part.r(D.sub(r0, s0), D.sub(r1, s1), D.sub(r2, s2), r3, r4, r5, sum)

# __branred's end: the two parts joined, the fraction taken to [-1/2, 1/2],
# times pi/2
def branred.join(+p1: Part, +p2: Part) -> Red:
  Part{+b1, +bb1, +sum1} = p1
  Part{+b2, +bb2, +sum2} = p2
  +sum = D.add(sum1, sum2)
  +b = D.add(b1, b2)
  +bb = Bool.pick(D.F64, D.lt(D.abs(b2), D.abs(b1)), D.add(D.sub(b1, b), b2), D.add(D.sub(b2, b), b1))
  +up = D.lt(half(), b)
  +down = D.lt(b, D.neg(half()))
  +bf = Bool.pick(D.F64, up, D.sub(b, D.one()), Bool.pick(D.F64, down, D.add(b, D.one()), b))
  +sumf = Bool.pick(D.F64, up, D.add(sum, D.one()), Bool.pick(D.F64, down, D.sub(sum, D.one()), sum))
  +s = D.add(bf, D.add(D.add(bb, bb1), bb2))
  +t = D.add(D.add(D.sub(bf, s), bb), D.add(bb1, bb2))
  +sp = D.mul(s, split())
  +t1 = D.sub(sp, D.sub(sp, s))
  +t2 = D.sub(s, t1)
  +bh = D.mul(s, br_hp0())
  +bl = D.add(D.add(D.add(D.sub(D.mul(t1, br_mp1()), bh), D.mul(t1, br_mp2())), D.mul(t2, br_mp1())), D.add(D.add(D.mul(t2, br_mp2()), D.mul(s, br_hp1())), D.mul(t, br_hp0())))
  +a = D.add(bh, bl)
  +aa = D.add(D.sub(bh, a), bl)
  Red{a, aa, U32.and(D.word_lo(D.add(sumf, toint())), 3)}

# __branred: |x| from 105414350 to 2^1024, x = x1 + x2 (27 bits each, after
# x 2^-600) reduced part by part
def branred(+x: D.F64) -> Red:
  +xs = D.mul(x, br_tm600())
  +t = D.mul(xs, split())
  +x1 = D.sub(t, D.sub(t, xs))
  +x2 = D.sub(xs, x1)
  branred.join(part(x1), part(x2))

# do_sincos: sin (n even) or cos (n odd) of a + da, negated for n & 2
def do_sincos.at(+a: D.F64, +da: D.F64, odd: Bool, neg: Bool) -> D.F64:
  match odd neg:
    case True{} True{}:
      D.neg(do_cos(a, da))
    case True{} False{}:
      do_cos(a, da)
    case False{} True{}:
      D.neg(do_sin(a, da))
    case False{} False{}:
      do_sin(a, da)

def do_sincos(r: Red, +q: U32) -> D.F64:
  Red{+a, +da, +n} = r
  +m = (n + q : U32)
  do_sincos.at(a, da, U32.is_eq(U32.and(m, 1), 1), U32.is_eq(U32.and(m, 2), 2))

# ---- sin and cos ----

# k = |x|'s high word below 0x3e500000 (2^-26), 0x3feb6000 (0.855469),
# 0x400368fd (2.426265), 0x419921fb (105414350), 0x7ff00000 (inf)
def sin.at(+x: D.F64, tiny: Bool, small: Bool, mid: Bool, red: Bool, fin: Bool) -> D.F64:
  match tiny small mid red fin:
    case True{} _ _ _ _:
      x
    case False{} True{} _ _ _:
      do_sin(x, zero())
    case False{} False{} True{} _ _:
      D.copysign(do_cos(D.sub(hp0(), D.abs(x)), hp1()), x)
    case False{} False{} False{} True{} _:
      do_sincos(reduce(x), 0)
    case False{} False{} False{} False{} True{}:
      do_sincos(branred(x), 0)
    case False{} False{} False{} False{} False{}:
      D.div(x, x)

def sin.k(+x: D.F64, +k: U32) -> D.F64:
  sin.at(x, U32.is_lt(k, 1045430272), U32.is_lt(k, 1072390144), U32.is_lt(k, 1073965309), U32.is_lt(k, 1100554747), U32.is_lt(k, 2146435072))

def sin(+x: D.F64) -> D.F64:
  sin.k(x, U32.and(D.word_hi(x), 2147483647))

def cos.mid(+x: D.F64) -> D.F64:
  +y = D.sub(hp0(), D.abs(x))
  +a = D.add(y, hp1())
  do_sin(a, D.add(D.sub(y, a), hp1()))

# (tiny: below 0x3e400000, 2^-27)
def cos.at(+x: D.F64, tiny: Bool, small: Bool, mid: Bool, red: Bool, fin: Bool) -> D.F64:
  match tiny small mid red fin:
    case True{} _ _ _ _:
      D.one()
    case False{} True{} _ _ _:
      do_cos(x, zero())
    case False{} False{} True{} _ _:
      cos.mid(x)
    case False{} False{} False{} True{} _:
      do_sincos(reduce(x), 1)
    case False{} False{} False{} False{} True{}:
      do_sincos(branred(x), 1)
    case False{} False{} False{} False{} False{}:
      D.div(x, x)

def cos.k(+x: D.F64, +k: U32) -> D.F64:
  cos.at(x, U32.is_lt(k, 1044381696), U32.is_lt(k, 1072390144), U32.is_lt(k, 1073965309), U32.is_lt(k, 1100554747), U32.is_lt(k, 2146435072))

def cos(+x: D.F64) -> D.F64:
  cos.k(x, U32.and(D.word_hi(x), 2147483647))
