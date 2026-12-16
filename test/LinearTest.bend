import Base
import ../../bend-collections/src/math/f64.bend as D
import ../Dec.bend as Dec
import ../Linear.bend as L

# Formal laws (checked by BendTT --verdict) and numerical checks for Linear.bend.

def law_empty_solve() -> {L.solve(0n, [], []) == Done{L.Solved{[], []}} : Result<&2, &2, L.Err, L.Solved>}:
  {==}

def law_empty_solve_spd() -> {L.solve_spd(0n, [], []) == Done{L.Solved{[], []}} : Result<&2, &2, L.Err, L.Solved>}:
  {==}

def law_bad_dim() -> {L.solve(2n, [D.one()], [D.one(), D.one()]) == Fail{L.BadDim{}} : Result<&2, &2, L.Err, L.Solved>}:
  {==}

def law_clamp_fixed(+v: D.F64, +x: D.F64) -> {L.clamp_param(L.Param{v, L.Fixed{}}, x) == v : D.F64}:
  {==}

def law_clamp_free(+v: D.F64, +x: D.F64) -> {L.clamp_param(L.Param{v, L.Free{}}, x) == x : D.F64}:
  {==}

def law_empty_bounded() -> {L.bounded_linear([], [], [], []) == Fail{L.BadInput{}} : Result<&2, &2, L.Err, L.Bounded>}:
  {==}

def law_mismatched_bounded(+y: List<&2, D.F64>, +w: List<&2, D.F64>) -> {L.bounded_linear([], y, w, [L.Param{D.one(), L.Free{}}]) == Fail{L.BadDim{}} : Result<&2, &2, L.Err, L.Bounded>}:
  {==}

# Each rejected matrix must be rejected before allocating a packed
# array. In particular a short column is not an implicit row of zeros.
def law_ragged() -> {L.normal_equations([[D.one()]], [D.one(), D.one()], [D.one(), D.one()]) == Fail{L.BadDim{}} : Result<&2, &2, L.Err, L.Normal>}:
  {==}

def law_weights() -> {L.normal_equations([], [D.one()], []) == Fail{L.BadDim{}} : Result<&2, &2, L.Err, L.Normal>}:
  {==}

def law_frozen_variance(+vs: List<&2, D.F64>) -> {L.scatter_var([False{}], vs) == [L.zero()] : List<&2, D.F64>}:
  {==}

# ---- Numerical verification ----

def f(s: String) -> D.F64:
  Dec.read(s)

def close(a: D.F64, b: D.F64) -> Bool:
  D.lt(D.abs(D.sub(a, b)), f("1e-12"))

def near_list(xs: List<&2, D.F64>, ys: List<&2, D.F64>) -> Bool:
  match xs ys:
    case Nil{} Nil{}:
      True{}
    case Con{a, ta} Con{b, tb}:
      Bool.and(close(a, b), near_list(ta, tb))
    case _ _:
      False{}

def check_solved(r: Result<&2, &2, L.Err, L.Solved>, ex: List<&2, D.F64>, einv: List<&2, D.F64>) -> Bool:
  match r:
    case Done{L.Solved{x, inv}}:
      Bool.and(near_list(x, ex), near_list(inv, einv))
    case Fail{_}:
      False{}

def is_singular(r: Result<&2, &2, L.Err, L.Solved>) -> Bool:
  match r:
    case Fail{L.Singular{}}:
      True{}
    case _:
      False{}

def is_nonfinite(r: Result<&2, &2, L.Err, L.Solved>) -> Bool:
  match r:
    case Fail{L.NonFinite{}}:
      True{}
    case _:
      False{}

def check_bounded(r: Result<&2, &2, L.Err, L.Bounded>, ec: List<&2, D.F64>, ep: List<&2, D.F64>, ev: List<&2, D.F64>) -> Bool:
  match r:
    case Done{L.Bounded{c, pred, v}}:
      near_list(c, ec) && near_list(pred, ep) && near_list(v, ev)
    case Fail{_}:
      False{}

def is_bounded_err(r: Result<&2, &2, L.Err, L.Bounded>) -> Bool:
  match r:
    case Fail{_}:
      True{}
    case Done{_}:
      False{}

def check_param_eq(a: L.Param, b: L.Param) -> Bool:
  match a b:
    case L.Param{va, L.Fixed{}} L.Param{vb, L.Fixed{}}:
      D.eq(va, vb)
    case L.Param{va, L.Free{}} L.Param{vb, L.Free{}}:
      D.eq(va, vb)
    case L.Param{va, L.Limited{la, ha}} L.Param{vb, L.Limited{lb, hb}}:
      Bool.and(D.eq(va, vb), Bool.and(D.eq(la, lb), D.eq(ha, hb)))
    case _ _:
      False{}

# Matrix-vector multiply for residual checks
def mv_row(row: List<&2, D.F64>, x: List<&2, D.F64>, +acc: D.F64) -> D.F64:
  match row x:
    case Con{a, ta} Con{b, tb}:
      mv_row(ta, tb, D.add(acc, D.mul(a, b)))
    case _ _:
      acc

def take_n(k: Nat, xs: List<&2, D.F64>) -> List<&2, D.F64>:
  match k xs:
    case 0n _:
      []
    case 1n+p Con{h, t}:
      h <> take_n(p, t)
    case _ Nil{}:
      []

def drop_n(k: Nat, xs: List<&2, D.F64>) -> List<&2, D.F64>:
  match k xs:
    case 0n xs0:
      xs0
    case 1n+p Con{_, t}:
      drop_n(p, t)
    case _ Nil{}:
      []

def mv_rows(rem: Nat, +n: Nat, +a: List<&2, D.F64>, +x: List<&2, D.F64>) -> List<&2, D.F64>:
  match rem:
    case 0n:
      []
    case 1n+p:
      mv_row(take_n(n, a), x, L.zero()) <> mv_rows(p, n, drop_n(n, a), x)

def check_residual(r: Result<&2, &2, L.Err, L.Solved>, +n: Nat, +a: List<&2, D.F64>, +b: List<&2, D.F64>) -> Bool:
  match r:
    case Done{L.Solved{x, inv}}:
      near_list(mv_rows(n, n, a, x), b)
    case Fail{_}:
      False{}

def same_bits(xs: List<&2, D.F64>, ys: List<&2, D.F64>) -> Bool:
  match xs ys:
    case Nil{} Nil{}:
      True{}
    case Con{+a, ta} Con{+b, tb}:
      Bool.and(Bool.and(U32.is_eq(D.word_hi(a), D.word_hi(b)), U32.is_eq(D.word_lo(a), D.word_lo(b))), same_bits(ta, tb))
    case _ _:
      False{}

def same_solved(g: Result<&2, &2, L.Err, L.GaussJ>, s: Result<&2, &2, L.Err, L.Solved>) -> Bool:
  match g s:
    case Done{L.GaussJ{a, b, None{}}} Done{L.Solved{x, inv}}:
      Bool.and(same_bits(a, inv), same_bits(b, x))
    case _ _:
      False{}

def stop_code(m: Maybe<&2, L.Stop>) -> U32:
  match m:
    case None{}:
      0
    case Some{L.Small{}}:
      1
    case Some{L.Twice{}}:
      2
    case Some{L.Unset{}}:
      3

def check_stop(g: Result<&2, &2, L.Err, L.GaussJ>, +code: U32) -> Bool:
  match g:
    case Done{L.GaussJ{a, b, s}}:
      U32.is_eq(stop_code(s), code)
    case Fail{_}:
      False{}

def check_stopped(g: Result<&2, &2, L.Err, L.GaussJ>, ea: List<&2, D.F64>, eb: List<&2, D.F64>, +code: U32) -> Bool:
  match g:
    case Done{L.GaussJ{a, b, s}}:
      same_bits(a, ea) && same_bits(b, eb) && U32.is_eq(stop_code(s), code)
    case Fail{_}:
      False{}

def check_order(result: Result<&2, &2, L.Err, L.Normal>) -> Bool:
  match result:
    case Done{L.Normal{[a], [b]}}:
      D.eq(a, D.of_nat(4n)) && D.eq(b, D.one())
    case _:
      False{}

def test() -> Bool:
  +z = L.zero()
  +one = D.one()
  +two = D.of_nat(2n)
  +three = D.of_nat(3n)
  +five = D.of_nat(5n)
  +six = D.of_nat(6n)

  # 1. Normal-equation 2x2 solve + inverse curvature: [[3,3],[3,5]] x = [5,6]
  t1 = check_solved(
    L.solve_spd(2n, [three, three, three, five], [five, six]),
    [D.div(D.of_nat(7n), six), D.div(one, two)],
    [D.div(five, six), D.neg(D.div(one, two)), D.neg(D.div(one, two)), D.div(one, two)])

  # 2. General 3x3 with negative diagonal & pivoting required
  +a3 : List<&2, D.F64> = [z, two, one, D.neg(three), one, D.neg(two), two, D.neg(one), three]
  +b3 : List<&2, D.F64> = [D.of_nat(8n), D.neg(D.of_nat(11n)), D.of_nat(3n)]
  t2 = check_residual(L.solve(3n, a3, b3), 3n, a3, b3)

  # 3. Singular system rejected
  t3 = is_singular(L.solve_spd(2n, [one, one, one, one], [one, one]))

  # 4. Non-finite input rejected
  t4 = is_nonfinite(L.solve(1n, [D.inf(False{})], [one]))

  # 5. Agda Examples.OnePeak: cols = [[0,1,0],[1,1,1]], y = [1,3,1] => [2, 1]
  t5 = check_bounded(
    L.bounded_linear([[z, one, z], [one, one, one]], [one, three, one], [one, one, one], [L.Param{z, L.Free{}}, L.Param{z, L.Free{}}]),
    [two, one],
    [one, three, one], [f("1.5"), f("0.5")])

  # 6. Frozen column subtraction: cols = [[1,1,1],[0,1,2]], y = [1,2,2], p0=Fixed 1 => [1, 0.6]
  t6 = check_bounded(
    L.bounded_linear([[one, one, one], [z, one, two]], [one, two, two], [one, one, one], [L.Param{one, L.Fixed{}}, L.Param{z, L.Free{}}]),
    [one, f("0.6")],
    [one, f("1.6"), f("2.2")], [z, f("0.2")])

  # 7. Linear active bound: p1 in [0, 0.25] => [17/12, 0.25]
  +q17 = D.div(D.of_nat(17n), D.of_nat(12n))
  +q025 = f("0.25")
  t7 = check_bounded(
    L.bounded_linear([[one, one, one], [z, one, two]], [one, two, two], [one, one, one], [L.Param{z, L.Free{}}, L.Param{z, L.Limited{z, q025}}]),
    [q17, q025],
    [q17, D.add(q17, q025), D.add(q17, D.mul(two, q025))], [D.div(one, three), z])

  # 8. Parameter normalization: inverted bounds & equal bounds
  t8 = Bool.and(
    check_param_eq(L.normal_param(L.Param{D.of_nat(9n), L.Limited{two, one}}), L.Param{two, L.Limited{one, two}}),
    check_param_eq(L.normal_param(L.Param{D.of_nat(9n), L.Limited{two, two}}), L.Param{two, L.Fixed{}}))

  # 9. Negative weight rejected
  t9 = is_bounded_err(L.bounded_linear([[one, one]], [one, one], [one, D.neg(one)], [L.Param{z, L.Free{}}]))

  # 10. Weights on a quadratic design: X'WX has rows (9,18,48),
  # (18,48,144), (48,144,468). Its determinant is 2160, and the
  # diagonal cofactors are 1728, 1908, 108. Check the inverse, too:
  # the fit alone is exact for *any* positive weights.
  +c0 : List<&2, D.F64> = [one, one, one, one, one]
  +c1 : List<&2, D.F64> = [z, one, two, three, D.of_nat(4n)]
  +c2 : List<&2, D.F64> = [z, one, D.of_nat(4n), D.of_nat(9n), D.of_nat(16n)]
  +y4 : List<&2, D.F64> = [one, f("4.5"), f("11.0"), f("20.5"), f("33.0")]
  +w4 : List<&2, D.F64> = [one, two, three, two, one]
  # exact quadratic y = 1 + 2*x + 1.5*x^2
  t10 = check_bounded(
    L.bounded_linear([c0, c1, c2], y4, w4, [L.Param{z, L.Free{}}, L.Param{z, L.Free{}}, L.Param{z, L.Free{}}]),
    [one, two, f("1.5")],
    y4, [f("0.8"), D.div(D.of_nat(53n), D.of_nat(60n)), f("0.05")])

  # 11. All frozen after one pass: no columns left to solve, but every
  # coefficient must be scattered back, with zero variance.
  t11 = check_bounded(
    L.bounded_linear([[one, z], [z, one]], [D.neg(one), three], [one, one],
      [L.Param{one, L.Limited{z, two}}, L.Param{one, L.Limited{z, two}}]),
    [z, two], [z, two], [z, z])

  # 12. The Haskell normal-equation solver, unlike general solve,
  # rejects negative pivots even when the matrix is invertible.
  t12 = is_singular(L.solve_spd(1n, [D.neg(one)], [one])) &&
        check_solved(L.solve(1n, [D.neg(one)], [one]), [D.neg(one)], [D.neg(one)])

  t13 = is_bounded_err(L.bounded_linear([[one]], [one], [one], [L.Param{one, L.Limited{z, D.inf(False{})}}]))
  t14 = is_bounded_err(L.bounded_linear([[f("1e300")]], [one], [one], [L.Param{f("1e300"), L.Fixed{}}]))

  # 15. A balanced sum across points loses the final 1. Only distinct
  # entries, not terms of a given dot product, may run in parallel.
  +big = f("1e30")
  +unit : List<&2, D.F64> = [one, one, one, one]
  t15 = check_order(L.normal_equations([unit], [big, one, D.neg(big), one], unit))

  # 16-19. gaussj: where solve_spd answers, the same bits; where the C
  # stops, the state it leaves. [[1,1],[1,1]]: the scan's last tie,
  # (1,1), is the first pivot; row 0 becomes [0,-1], b [0,1]; the next
  # pivot, (0,0), is 0 < 1e-34.
  t16 = same_solved(L.gaussj(2n, [three, three, three, five], [five, six]), L.solve_spd(2n, [three, three, three, five], [five, six])) &&
        same_solved(L.gaussj(3n, [D.of_nat(9n), D.of_nat(18n), D.of_nat(48n), D.of_nat(18n), D.of_nat(48n), D.of_nat(144n), D.of_nat(48n), D.of_nat(144n), D.of_nat(468n)], [one, two, three]),
                    L.solve_spd(3n, [D.of_nat(9n), D.of_nat(18n), D.of_nat(48n), D.of_nat(18n), D.of_nat(48n), D.of_nat(144n), D.of_nat(48n), D.of_nat(144n), D.of_nat(468n)], [one, two, three]))
  t17 = check_stopped(L.gaussj(2n, [one, one, one, one], [one, one]), [z, D.neg(one), one, one], [z, one], 1)
  # all NaN: no first pivot; a NaN block after the first pivot: the
  # second scan finds nothing, pivots on (0,0) again, the third meets it
  +nan = D.div(z, z)
  t18 = check_stop(L.gaussj(1n, [nan], [one]), 3)
  t19 = check_stop(L.gaussj(3n, [one, z, z, z, nan, nan, z, nan, nan], [one, one, one]), 2) &&
        check_stop(L.gaussj(1n, [D.neg(one)], [one]), 1) &&
        check_stop(L.gaussj(2n, [three, three, three, five], [five, six]), 0)
  # 20. A stop after a swap is not unscrambled: [[1,2],[0.5,1]] pivots
  # on (0,1), swapping the rows, then meets 0 at (0,0).
  +half = f("0.5")
  t20 = check_stopped(L.gaussj(2n, [one, two, half, one], [one, one]), [z, D.neg(half), half, half], [half, half], 1)

  t1 && t2 && t3 && t4 && t5 && t6 && t7 && t8 && t9 && t10 && t11 && t12 && t13 && t14 && t15 && t16 && t17 && t18 && t19 && t20

def main() -> IO(Unit):
  Bool.pick(IO(Unit), test(), IO.print("Linear: Gauss-Jordan, parallel normal equations, bounded LS and laws OK"), IO.die(Unit, 1, "Linear test failed"))
