import Base
import ../bend-collections/src/math/f64.bend as D

# Dense binary64 linear algebra:
#
#   solve(n, a, b)                 full-pivot Gauss-Jordan (|pivot| >= 1e-34),
#                                  returning solution x and inverse A^-1
#   solve_spd(n, a, b)             same pivot order with signed pivot >= 1e-34
#                                  (Numerical Recipes gaussj / normal equations)
#   normal_equations(cols, y, w)   weighted normal equations (X^T W X, X^T W y),
#                                  accumulated in point order i = 0..m-1, four
#                                  entries a pass on flat columns (normal_kernel_tree:
#                                  the entries as jobs in a tree of halves)
#   bounded_linear(cols, y, w, ps) active-set bounded weighted linear least squares
#                                  (Fixed, Free, Limited bounds)
#
# Internal Gauss-Jordan mutation uses linear Base.Array<T> (no @unsafe);
# all public inputs and outputs are reusable Data lists.

type Err is Data:
  BadDim{}
  BadInput{}
  Singular{}
  NonFinite{}

type Bound is Data:
  Fixed{}
  Free{}
  Limited{lo: D.F64, hi: D.F64}

type Param is Data:
  Param{val: D.F64, bound: Bound}

type Solved is Data:
  Solved{x: List<&2, D.F64>, inv: List<&2, D.F64>}

type Normal is Data:
  Normal{a: List<&2, D.F64>, b: List<&2, D.F64>}

type Bounded is Data:
  Bounded{coeffs: List<&2, D.F64>, curve: List<&2, D.F64>, variances: List<&2, D.F64>}

def zero() -> D.F64:
  D.zero(False{})

# 1e-34 in binary64 (0x38e09d8792fb4c49)
def pivot_eps() -> D.F64:
  D.of_bits(954244487, 2465942601)

def min_f(+a: D.F64, +b: D.F64) -> D.F64:
  Bool.pick(D.F64, D.le(a, b), a, b)

def max_f(+a: D.F64, +b: D.F64) -> D.F64:
  Bool.pick(D.F64, D.le(a, b), b, a)

def normal_lim(eq: Bool, +x: D.F64, +a: D.F64, +b: D.F64) -> Param:
  match eq:
    case True{}:
      Param{a, Fixed{}}
    case False{}:
      +lo = min_f(a, b)
      +hi = max_f(a, b)
      Param{max_f(lo, min_f(hi, x)), Limited{lo, hi}}

def normal_param(p: Param) -> Param:
  match p:
    case Param{+x, Limited{+a, +b}}:
      normal_lim(D.eq(a, b), x, a, b)
    case Param{x, bd}:
      Param{x, bd}

def clamp_param(p: Param, +x: D.F64) -> D.F64:
  match p:
    case Param{v, Fixed{}}:
      v
    case Param{v, Free{}}:
      x
    case Param{v, Limited{+lo, +hi}}:
      max_f(lo, min_f(hi, x))

def is_movable(p: Param) -> Bool:
  match p:
    case Param{v, Fixed{}}:
      False{}
    case Param{v, _}:
      True{}

def all_finite(xs: List<&2, D.F64>) -> Bool:
  match xs:
    case Nil{}:
      True{}
    case Con{x, t}:
      Bool.and(D.is_finite(x), all_finite(t))

def any_negative(xs: List<&2, D.F64>) -> Bool:
  match xs:
    case Nil{}:
      False{}
    case Con{x, t}:
      Bool.or(D.lt(x, zero()), any_negative(t))

# Maximum packed dimension: n*n <= 2^24 entries. This also bounds
# the number of halvings in apack and bpack.
def fits(n: Nat) -> Bool:
  Nat.is_ge(4096n, n)

def columns_fit(cols: List<&2, List<&2, D.F64>>, +m: Nat) -> Bool:
  match cols:
    case Nil{}:
      True{}
    case Con{c, t}:
      Nat.is_eq(List.length(&2, D.F64, c), m) && columns_fit(t, m)

def columns_finite(cols: List<&2, List<&2, D.F64>>) -> Bool:
  match cols:
    case Nil{}:
      True{}
    case Con{c, t}:
      here = all_finite(c)
      rest = columns_finite(t)
      here && rest

def design_fits(+cols: List<&2, List<&2, D.F64>>, +m: Nat, w: List<&2, D.F64>) -> Bool:
  fits(List.length(&2, List<&2, D.F64>, cols)) && Nat.is_eq(List.length(&2, D.F64, w), m) && columns_fit(cols, m)

def valid_data(cols: List<&2, List<&2, D.F64>>, y: List<&2, D.F64>, +w: List<&2, D.F64>) -> Bool:
  left = columns_finite(cols)
  right = all_finite(y)
  left && right && all_finite(w) && Bool.not(any_negative(w))

def all_params_finite(ps: List<&2, Param>) -> Bool:
  match ps:
    case Nil{}:
      True{}
    case Con{Param{v, Limited{lo, hi}}, t}:
      D.is_finite(v) && D.is_finite(lo) && D.is_finite(hi) && all_params_finite(t)
    case Con{Param{v, _}, t}:
      Bool.and(D.is_finite(v), all_params_finite(t))

# ---- Array helpers (power-of-two linear arrays) ----

# No closure in these loops (a loop's next step used to be a lambda its
# step applied): a def that applies a closure is run as tasks, not on the
# stack, once the program forks anywhere and has more than one thread, and
# so is every caller of it, which was every fit. The step answers the
# loop's next state instead.

# small: cap is still under need
def arr_depth_go(fuel: Nat, small: Bool, +d: Nat, +cap: Nat, +need: Nat) -> Nat:
  match fuel small:
    case 1n+p True{}:
      arr_depth_go(p, Nat.is_lt(Nat.add(cap, cap), need), Nat.add(d, 1n), Nat.add(cap, cap), need)
    case _ _:
      d

def arr_depth(+need: Nat) -> Nat:
  arr_depth_go(24n, Nat.is_lt(1n, need), 0n, 1n, need)

def load_f_go(xs: List<&2, D.F64>, +i: U32, a: Array<D.F64>) -> Array<D.F64>:
  match xs:
    case Nil{}:
      a
    case Con{x, t}:
      load_f_go(t, U32.add(i, 1), Array.set(D.F64, a, i, x))

def load_f(+d: Nat, xs: List<&2, D.F64>) -> Array<D.F64>:
  load_f_go(xs, 0, Array.new(D.F64, d, zero()))

# a dump's state: the array, and what was read of it, the last first
type Dump is Type:
  Dump{a: Array<D.F64>, acc: List<&2, D.F64>}

def dump_f_put(r: Array<D.F64> & D.F64, acc: List<&2, D.F64>) -> Dump:
  match r:
    case (a, v):
      Dump{a, v <> acc}

def dump_f_go(rem: Nat, +i: U32, st: Dump) -> List<&2, D.F64>:
  match rem st:
    case 0n Dump{a, acc}:
      List.reverse(&2, D.F64, acc)
    case 1n+p Dump{a, acc}:
      dump_f_go(p, U32.add(i, 1), dump_f_put(Array.get(D.F64, a, i), acc))

def dump_f(+n: Nat, a: Array<D.F64>) -> List<&2, D.F64>:
  dump_f_go(n, 0, Dump{a, []})

def swap_f_finish(+i: U32, +j: U32, vi: D.F64, r: Array<D.F64> & D.F64) -> Array<D.F64>:
  match r:
    case (a2, vj):
      Array.set(D.F64, Array.set(D.F64, a2, i, vj), j, vi)

def swap_f_mid(+i: U32, +j: U32, r: Array<D.F64> & D.F64) -> Array<D.F64>:
  match r:
    case (a1, vi):
      swap_f_finish(i, j, vi, Array.get(D.F64, a1, j))

def swap_f(a: Array<D.F64>, +i: U32, +j: U32) -> Array<D.F64>:
  swap_f_mid(i, j, Array.get(D.F64, a, i))

# ---- Full-pivot Gauss-Jordan ----

type GJ is Type:
  GJ{a: Array<D.F64>, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>, failed: Bool}

type Piv is Data:
  Piv{big: D.F64, r: U32, c: U32, found: Bool, bad: Bool}

def piv_update(ge: Bool, +x: D.F64, +j: U32, +k: U32, p: Piv) -> Piv:
  match ge p:
    case True{} Piv{big, r, c, f, bad}:
      Piv{x, j, k, True{}, bad}
    case False{} p0:
      p0

def piv_check_a(+j: U32, +k: U32, p: Piv, r: Array<D.F64> & D.F64) -> Array<D.F64> & Piv:
  match p:
    case Piv{+big, r0, c0, f0, bad0}:
      match r:
        case (a1, v):
          +x = D.abs(v)
          (a1, piv_update(D.le(big, x), x, j, k, Piv{big, r0, c0, f0, bad0}))

def piv_k_act(z: Bool, gt1: Bool, +n: U32, +j: U32, +k: U32, a: Array<D.F64>, p: Piv) -> Array<D.F64> & Piv:
  match z gt1:
    case True{} _:
      piv_check_a(j, k, p, Array.get(D.F64, a, U32.add(U32.mul(j, n), k)))
    case False{} True{}:
      match p:
        case Piv{big, r0, c0, f0, bad0}:
          (a, Piv{big, r0, c0, f0, True{}})
    case False{} False{}:
      (a, p)

# The scan's loops carry their arrays and the pivot so far as one
# parameter (st), taken apart at each turn and made again by the turn's
# own def: no closure is made (a continuation a cell was, n^3 of them a
# solve).
def piv_k_pack(ap: Array<D.F64> & Piv, piv1: Array<U32>) -> Array<D.F64> & (Array<U32> & Piv):
  match ap:
    case (a1, p1):
      (a1, (piv1, p1))

def piv_k_got(+n: U32, +j: U32, +k: U32, a: Array<D.F64>, p: Piv, r: Array<U32> & U32) -> Array<D.F64> & (Array<U32> & Piv):
  match r:
    case (piv1, +pk):
      piv_k_pack(piv_k_act(U32.is_eq(pk, 0), U32.is_gt(pk, 1), n, j, k, a, p), piv1)

def piv_k_loop(rem: Nat, +n: U32, +j: U32, +k: U32, st: Array<D.F64> & (Array<U32> & Piv)) -> Array<D.F64> & (Array<U32> & Piv):
  match rem:
    case 0n:
      st
    case 1n+q:
      match st:
        case (a, (piv, p)):
          piv_k_loop(q, n, j, U32.add(k, 1), piv_k_got(n, j, k, a, p, Array.get(U32, piv, k)))

def piv_j_run(skip: Bool, +n_nat: Nat, +n: U32, +j: U32, a: Array<D.F64>, piv: Array<U32>, p: Piv) -> Array<D.F64> & (Array<U32> & Piv):
  match skip:
    case True{}:
      (a, (piv, p))
    case False{}:
      piv_k_loop(n_nat, n, j, 0, (a, (piv, p)))

def piv_j_got(+n_nat: Nat, +n: U32, +j: U32, a: Array<D.F64>, p: Piv, r: Array<U32> & U32) -> Array<D.F64> & (Array<U32> & Piv):
  match r:
    case (piv1, +pj):
      piv_j_run(U32.is_eq(pj, 1), n_nat, n, j, a, piv1, p)

def piv_j_go(rem: Nat, +n_nat: Nat, +n: U32, +j: U32, st: Array<D.F64> & (Array<U32> & Piv)) -> Array<D.F64> & (Array<U32> & Piv):
  match rem:
    case 0n:
      st
    case 1n+q:
      match st:
        case (a, (piv, p)):
          piv_j_go(q, n_nat, n, U32.add(j, 1), piv_j_got(n_nat, n, j, a, p, Array.get(U32, piv, j)))

def piv_j_loop(rem: Nat, +n_nat: Nat, +n: U32, +j: U32, a: Array<D.F64>, piv: Array<U32>, p: Piv) -> Array<D.F64> & (Array<U32> & Piv):
  piv_j_go(rem, n_nat, n, j, (a, (piv, p)))

def swap_row_loop(rem: Nat, +n: U32, +r: U32, +c: U32, +k: U32, a: Array<D.F64>) -> Array<D.F64>:
  match rem:
    case 0n:
      a
    case 1n+q:
      swap_row_loop(q, n, r, c, U32.add(k, 1), swap_f(a, U32.add(U32.mul(r, n), k), U32.add(U32.mul(c, n), k)))

def swap_rows_if(diff: Bool, +n_nat: Nat, +n: U32, +r: U32, +c: U32, a: Array<D.F64>, b: Array<D.F64>) -> Array<D.F64> & Array<D.F64>:
  match diff:
    case False{}:
      (a, b)
    case True{}:
      (swap_row_loop(n_nat, n, r, c, 0, a), swap_f(b, r, c))

def scale_f_set(+idx: U32, +inv: D.F64, r: Array<D.F64> & D.F64) -> Array<D.F64>:
  match r:
    case (a1, v):
      Array.set(D.F64, a1, idx, D.mul(v, inv))

def scale_row_loop(rem: Nat, +n: U32, +c: U32, +k: U32, +inv: D.F64, a: Array<D.F64>) -> Array<D.F64>:
  match rem:
    case 0n:
      a
    case 1n+q:
      +idx = U32.add(U32.mul(c, n), k)
      scale_row_loop(q, n, c, U32.add(k, 1), inv, scale_f_set(idx, inv, Array.get(D.F64, a, idx)))

def elim_k_set(+jidx: U32, +x: D.F64, +fac: D.F64, r: Array<D.F64> & D.F64) -> Array<D.F64>:
  match r:
    case (a2, v):
      Array.set(D.F64, a2, jidx, D.sub(v, D.mul(x, fac)))

def elim_k_read(+jidx: U32, +fac: D.F64, r: Array<D.F64> & D.F64) -> Array<D.F64>:
  match r:
    case (a1, x):
      elim_k_set(jidx, x, fac, Array.get(D.F64, a1, jidx))

def elim_k_loop(rem: Nat, +n: U32, +c: U32, +j: U32, +k: U32, +fac: D.F64, a: Array<D.F64>) -> Array<D.F64>:
  match rem:
    case 0n:
      a
    case 1n+q:
      +cidx = U32.add(U32.mul(c, n), k)
      +jidx = U32.add(U32.mul(j, n), k)
      elim_k_loop(q, n, c, j, U32.add(k, 1), fac, elim_k_read(jidx, fac, Array.get(D.F64, a, cidx)))

def elim_b_set(+j: U32, +xc: D.F64, +fac: D.F64, r: Array<D.F64> & D.F64) -> Array<D.F64>:
  match r:
    case (b2, vj):
      Array.set(D.F64, b2, j, D.sub(vj, D.mul(xc, fac)))

def elim_b_read(+j: U32, +fac: D.F64, r: Array<D.F64> & D.F64) -> Array<D.F64>:
  match r:
    case (b1, xc):
      elim_b_set(j, xc, fac, Array.get(D.F64, b1, j))

def elim_j_with_fac(+n_nat: Nat, +n: U32, +c: U32, +j: U32, b: Array<D.F64>, r: Array<D.F64> & D.F64) -> Array<D.F64> & Array<D.F64>:
  match r:
    case (a1, +fac):
      a2 = Array.set(D.F64, a1, U32.add(U32.mul(j, n), c), zero())
      a3 = elim_k_loop(n_nat, n, c, j, 0, fac, a2)
      b1 = elim_b_read(j, fac, Array.get(D.F64, b, c))
      (a3, b1)

def elim_j_if(same: Bool, +n_nat: Nat, +n: U32, +c: U32, +j: U32, a: Array<D.F64>, b: Array<D.F64>) -> Array<D.F64> & Array<D.F64>:
  match same:
    case True{}:
      (a, b)
    case False{}:
      elim_j_with_fac(n_nat, n, c, j, b, Array.get(D.F64, a, U32.add(U32.mul(j, n), c)))

def elim_j_go(rem: Nat, +n_nat: Nat, +n: U32, +c: U32, +j: U32, ab: Array<D.F64> & Array<D.F64>) -> Array<D.F64> & Array<D.F64>:
  match rem:
    case 0n:
      ab
    case 1n+q:
      match ab:
        case (a, b):
          elim_j_go(q, n_nat, n, c, U32.add(j, 1), elim_j_if(U32.is_eq(j, c), n_nat, n, c, j, a, b))

def elim_j_loop(rem: Nat, +n_nat: Nat, +n: U32, +c: U32, +j: U32, a: Array<D.F64>, b: Array<D.F64>) -> Array<D.F64> & Array<D.F64>:
  elim_j_go(rem, n_nat, n, c, j, (a, b))

def pivot_bad(spd: Bool, +piv: D.F64) -> Bool:
  +too_small = Bool.pick(Bool, spd, D.lt(piv, pivot_eps()), D.lt(D.abs(piv), pivot_eps()))
  Bool.or(too_small, Bool.not(D.is_finite(piv)))

def gj_after_elim(ab: Array<D.F64> & Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> GJ:
  match ab:
    case (a1, b1):
      GJ{a1, b1, piv, rows, cols, False{}}

def gj_with_pivot(bad: Bool, +n_nat: Nat, +n: U32, +c: U32, +pivot: D.F64, a: Array<D.F64>, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> GJ:
  match bad:
    case True{}:
      GJ{a, b, piv, rows, cols, True{}}
    case False{}:
      +inv = D.div(D.one(), pivot)
      a1 = Array.set(D.F64, a, U32.add(U32.mul(c, n), c), D.one())
      a2 = scale_row_loop(n_nat, n, c, 0, inv, a1)
      b1 = scale_f_set(c, inv, Array.get(D.F64, b, c))
      gj_after_elim(elim_j_loop(n_nat, n_nat, n, c, 0, a2, b1), piv, rows, cols)

def gj_read_pivot(spd: Bool, +n_nat: Nat, +n: U32, +c: U32, r: Array<D.F64> & D.F64, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> GJ:
  match r:
    case (a1, +pivot):
      gj_with_pivot(pivot_bad(spd, pivot), n_nat, n, c, pivot, a1, b, piv, rows, cols)

def gj_after_swap(spd: Bool, +n_nat: Nat, +n: U32, +step: U32, +row: U32, +col: U32, ab: Array<D.F64> & Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> GJ:
  match ab:
    case (a1, b1):
      rows1 = Array.set(U32, rows, step, row)
      cols1 = Array.set(U32, cols, step, col)
      gj_read_pivot(spd, n_nat, n, col, Array.get(D.F64, a1, U32.add(U32.mul(col, n), col)), b1, piv, rows1, cols1)

def gj_inc_piv(spd: Bool, +n_nat: Nat, +n: U32, +step: U32, +row: U32, +col: U32, a: Array<D.F64>, b: Array<D.F64>, r: Array<U32> & U32, rows: Array<U32>, cols: Array<U32>) -> GJ:
  match r:
    case (piv1, pc):
      piv2 = Array.set(U32, piv1, col, U32.add(pc, 1))
      gj_after_swap(spd, n_nat, n, step, row, col, swap_rows_if(U32.is_ne(row, col), n_nat, n, row, col, a, b), piv2, rows, cols)

def gj_use_piv(ok: Bool, spd: Bool, +n_nat: Nat, +n: U32, +step: U32, +row: U32, +col: U32, a: Array<D.F64>, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> GJ:
  match ok:
    case False{}:
      GJ{a, b, piv, rows, cols, True{}}
    case True{}:
      gj_inc_piv(spd, n_nat, n, step, row, col, a, b, Array.get(U32, piv, col), rows, cols)

def gj_got_piv(spd: Bool, +n_nat: Nat, +n: U32, +step: U32, res: Array<D.F64> & (Array<U32> & Piv), b: Array<D.F64>, rows: Array<U32>, cols: Array<U32>) -> GJ:
  match res:
    case (a1, (piv1, Piv{big, +r, +c, found, bad})):
      gj_use_piv(Bool.and(found, Bool.not(bad)), spd, n_nat, n, step, r, c, a1, b, piv1, rows, cols)

def gj_step(spd: Bool, +n_nat: Nat, +n: U32, +step: U32, st: GJ) -> GJ:
  match st:
    case GJ{a, b, piv, rows, cols, True{}}:
      GJ{a, b, piv, rows, cols, True{}}
    case GJ{a, b, piv, rows, cols, False{}}:
      gj_got_piv(spd, n_nat, n, step, piv_j_loop(n_nat, n_nat, n, 0, a, piv, Piv{zero(), 0, 0, False{}, False{}}), b, rows, cols)

def gj_loop(rem: Nat, +spd: Bool, +n_nat: Nat, +n: U32, +step: U32, st: GJ) -> GJ:
  match rem:
    case 0n:
      st
    case 1n+q:
      gj_loop(q, spd, n_nat, n, U32.add(step, 1), gj_step(spd, n_nat, n, step, st))

def swap_col_loop(rem: Nat, +n: U32, +r: U32, +c: U32, +j: U32, a: Array<D.F64>) -> Array<D.F64>:
  match rem:
    case 0n:
      a
    case 1n+q:
      +base = U32.mul(j, n)
      swap_col_loop(q, n, r, c, U32.add(j, 1), swap_f(a, U32.add(base, r), U32.add(base, c)))

def swap_cols_if(diff: Bool, +n_nat: Nat, +n: U32, +r: U32, +c: U32, a: Array<D.F64>) -> Array<D.F64>:
  match diff:
    case False{}:
      a
    case True{}:
      swap_col_loop(n_nat, n, r, c, 0, a)

def unscramble_col(+n_nat: Nat, +n: U32, +r: U32, a: Array<D.F64>, rows: Array<U32>, rc: Array<U32> & U32) -> Array<D.F64> & (Array<U32> & Array<U32>):
  match rc:
    case (cols1, +c):
      (swap_cols_if(U32.is_ne(r, c), n_nat, n, r, c, a), (rows, cols1))

def unscramble_row(+n_nat: Nat, +n: U32, +idx: U32, a: Array<D.F64>, cols: Array<U32>, rr: Array<U32> & U32) -> Array<D.F64> & (Array<U32> & Array<U32>):
  match rr:
    case (rows1, +r):
      unscramble_col(n_nat, n, r, a, rows1, Array.get(U32, cols, idx))

def unscramble_go(rem: Nat, +n_nat: Nat, +n: U32, st: Array<D.F64> & (Array<U32> & Array<U32>)) -> Array<D.F64> & (Array<U32> & Array<U32>):
  match rem:
    case 0n:
      st
    case 1n++q:
      match st:
        case (a, (rows, cols)):
          +idx = U32.from_nat(q)
          unscramble_go(q, n_nat, n, unscramble_row(n_nat, n, idx, a, cols, Array.get(U32, rows, idx)))

def unscramble_fin(st: Array<D.F64> & (Array<U32> & Array<U32>)) -> Array<D.F64>:
  match st:
    case (a, (rows, cols)):
      a

def unscramble_loop(rem: Nat, +n_nat: Nat, +n: U32, a: Array<D.F64>, rows: Array<U32>, cols: Array<U32>) -> Array<D.F64>:
  unscramble_fin(unscramble_go(rem, n_nat, n, (a, (rows, cols))))

def finish_checked(ok: Bool, x: List<&2, D.F64>, inv: List<&2, D.F64>) -> Result<&2, &2, Err, Solved>:
  match ok:
    case True{}:
      Done{Solved{x, inv}}
    case False{}:
      Fail{NonFinite{}}

def finish_gj(+n_nat: Nat, +n: U32, st: GJ) -> Result<&2, &2, Err, Solved>:
  match st:
    case GJ{a, b, piv, rows, cols, True{}}:
      Fail{Singular{}}
    case GJ{a, b, piv, rows, cols, False{}}:
      a1 = unscramble_loop(n_nat, n_nat, n, a, rows, cols)
      +x = dump_f(n_nat, b)
      +inv = dump_f(Nat.mul(n_nat, n_nat), a1)
      finish_checked(Bool.and(all_finite(x), all_finite(inv)), x, inv)

def solve_nonempty(spd: Bool, +n: Nat, a_list: List<&2, D.F64>, b_list: List<&2, D.F64>) -> Result<&2, &2, Err, Solved>:
  +d1 = arr_depth(n)
  +d2 = arr_depth(Nat.mul(n, n))
  +nu = U32.from_nat(n)
  st : GJ = GJ{load_f(d2, a_list), load_f(d1, b_list), Array.new(U32, d1, 0), Array.new(U32, d1, 0), Array.new(U32, d1, 0), False{}}
  finish_gj(n, nu, gj_loop(n, spd, n, nu, 0, st))

def solve_checked(dim_ok: Bool, fin_ok: Bool, empty: Bool, spd: Bool, +n: Nat, a_list: List<&2, D.F64>, b_list: List<&2, D.F64>) -> Result<&2, &2, Err, Solved>:
  match dim_ok fin_ok empty:
    case False{} _ _:
      Fail{BadDim{}}
    case True{} False{} _:
      Fail{NonFinite{}}
    case True{} True{} True{}:
      Done{Solved{[], []}}
    case True{} True{} False{}:
      solve_nonempty(spd, n, a_list, b_list)

def solve_with(spd: Bool, +n: Nat, +a_list: List<&2, D.F64>, +b_list: List<&2, D.F64>) -> Result<&2, &2, Err, Solved>:
  +dim_ok = fits(n) && Nat.is_eq(List.length(&2, D.F64, a_list), Nat.mul(n, n)) && Nat.is_eq(List.length(&2, D.F64, b_list), n)
  +fin_ok = Bool.and(all_finite(a_list), all_finite(b_list))
  solve_checked(dim_ok, fin_ok, Nat.is_eq(n, 0n), spd, n, a_list, b_list)

# General full-pivot Gauss-Jordan (|pivot| >= 1e-34).
def solve(+n: Nat, +a_list: List<&2, D.F64>, +b_list: List<&2, D.F64>) -> Result<&2, &2, Err, Solved>:
  solve_with(False{}, n, a_list, b_list)

# Symmetric positive-semidefinite Gauss-Jordan (pivot >= 1e-34), matching
# Numerical Recipes gaussj and Spectra2.Linear.solve.
def solve_spd(+n: Nat, +a_list: List<&2, D.F64>, +b_list: List<&2, D.F64>) -> Result<&2, &2, Err, Solved>:
  solve_with(True{}, n, a_list, b_list)

# ---- Numerical Recipes' gaussj, where its C stops ----
#
# gaussj(n, a, b): the full-pivot Gauss-Jordan of solve_spd (same scan,
# swaps, signed pivot test and order of operations) as the C of Numerical
# Recipes runs it, one right-hand side, with nothing checked: no input or
# pivot is required to be finite, and where the C returns early it hands
# back the matrix and the right-hand side as they are then (the C's
# caller goes on with them):
#
#   Small  a pivot < 1e-34 (signed), after its rows were swapped and
#          before they are scaled; nothing is unscrambled;
#   Twice  a scan meets a column pivoted twice (the C's "Singular
#          Matrix-1"). Only a scan that found no pivot, every candidate
#          NaN, leads there: the C then pivots again on the row and
#          column it last picked;
#   Unset  the first scan finds no pivot: the C would read its
#          uninitialized row and column, so there is no answer.
#
# With no stop, a is A^-1 and b the solution. Not parallel: each pivot
# step reads the last one's matrix.

type Stop is Data:
  Small{}
  Twice{}
  Unset{}

type GaussJ is Data:
  GaussJ{a: List<&2, D.F64>, b: List<&2, D.F64>, stop: Maybe<&2, Stop>}

# the state: the last pivot's row and column, and a stop code (0 none,
# 1 Small, 2 Twice, 3 Unset)
type NJ is Type:
  NJ{a: Array<D.F64>, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>, r: U32, c: U32, stop: U32}

def nj_after_elim(ab: Array<D.F64> & Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>, +r: U32, +c: U32) -> NJ:
  match ab:
    case (a1, b1):
      NJ{a1, b1, piv, rows, cols, r, c, 0}

def nj_with_pivot(small: Bool, +n_nat: Nat, +n: U32, +r: U32, +c: U32, +pivot: D.F64, a: Array<D.F64>, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> NJ:
  match small:
    case True{}:
      NJ{a, b, piv, rows, cols, r, c, 1}
    case False{}:
      +inv = D.div(D.one(), pivot)
      a1 = Array.set(D.F64, a, U32.add(U32.mul(c, n), c), D.one())
      a2 = scale_row_loop(n_nat, n, c, 0, inv, a1)
      b1 = scale_f_set(c, inv, Array.get(D.F64, b, c))
      nj_after_elim(elim_j_loop(n_nat, n_nat, n, c, 0, a2, b1), piv, rows, cols, r, c)

def nj_read_pivot(+n_nat: Nat, +n: U32, +r: U32, +c: U32, ra: Array<D.F64> & D.F64, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> NJ:
  match ra:
    case (a1, +pivot):
      nj_with_pivot(D.lt(pivot, pivot_eps()), n_nat, n, r, c, pivot, a1, b, piv, rows, cols)

def nj_after_swap(+n_nat: Nat, +n: U32, +step: U32, +r: U32, +c: U32, ab: Array<D.F64> & Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> NJ:
  match ab:
    case (a1, b1):
      rows1 = Array.set(U32, rows, step, r)
      cols1 = Array.set(U32, cols, step, c)
      nj_read_pivot(n_nat, n, r, c, Array.get(D.F64, a1, U32.add(U32.mul(c, n), c)), b1, piv, rows1, cols1)

def nj_inc_piv(+n_nat: Nat, +n: U32, +step: U32, +r: U32, +c: U32, a: Array<D.F64>, b: Array<D.F64>, rp: Array<U32> & U32, rows: Array<U32>, cols: Array<U32>) -> NJ:
  match rp:
    case (piv1, pc):
      piv2 = Array.set(U32, piv1, c, U32.add(pc, 1))
      nj_after_swap(n_nat, n, step, r, c, swap_rows_if(U32.is_ne(r, c), n_nat, n, r, c, a, b), piv2, rows, cols)

# after a scan: 0 pivot (found, or the last one again), 2 Twice, 3 Unset
def nj_scan_code(found: Bool, bad: Bool, +step: U32) -> U32:
  match found bad:
    case _ True{}:
      2
    case True{} False{}:
      0
    case False{} False{}:
      Bool.pick(U32, U32.is_eq(step, 0), 3, 0)

def nj_use_piv(+code: U32, +n_nat: Nat, +n: U32, +step: U32, +r: U32, +c: U32, a: Array<D.F64>, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>) -> NJ:
  match code:
    case 0:
      nj_inc_piv(n_nat, n, step, r, c, a, b, Array.get(U32, piv, c), rows, cols)
    case _:
      NJ{a, b, piv, rows, cols, r, c, code}

def nj_got_piv(+n_nat: Nat, +n: U32, +step: U32, res: Array<D.F64> & (Array<U32> & Piv), b: Array<D.F64>, rows: Array<U32>, cols: Array<U32>) -> NJ:
  match res:
    case (a1, (piv1, Piv{big, +r, +c, found, bad})):
      nj_use_piv(nj_scan_code(found, bad, step), n_nat, n, step, r, c, a1, b, piv1, rows, cols)

# a scan starts from the last pivot's row and column: no candidate (all
# NaN) leaves them
def nj_go(go: Bool, +n_nat: Nat, +n: U32, +step: U32, a: Array<D.F64>, b: Array<D.F64>, piv: Array<U32>, rows: Array<U32>, cols: Array<U32>, +r: U32, +c: U32, +s: U32) -> NJ:
  match go:
    case False{}:
      NJ{a, b, piv, rows, cols, r, c, s}
    case True{}:
      nj_got_piv(n_nat, n, step, piv_j_loop(n_nat, n_nat, n, 0, a, piv, Piv{zero(), r, c, False{}, False{}}), b, rows, cols)

def nj_step(+n_nat: Nat, +n: U32, +step: U32, st: NJ) -> NJ:
  match st:
    case NJ{a, b, piv, rows, cols, +r, +c, +s}:
      nj_go(U32.is_eq(s, 0), n_nat, n, step, a, b, piv, rows, cols, r, c, s)

def nj_loop(rem: Nat, +n_nat: Nat, +n: U32, +step: U32, st: NJ) -> NJ:
  match rem:
    case 0n:
      st
    case 1n+q:
      nj_loop(q, n_nat, n, U32.add(step, 1), nj_step(n_nat, n, step, st))

def nj_stop(+s: U32) -> Maybe<&2, Stop>:
  match s:
    case 0:
      None{}
    case 1:
      Some{Small{}}
    case 2:
      Some{Twice{}}
    case _:
      Some{Unset{}}

def nj_unscramble(done: Bool, +n_nat: Nat, +n: U32, a: Array<D.F64>, rows: Array<U32>, cols: Array<U32>) -> Array<D.F64>:
  match done:
    case True{}:
      unscramble_loop(n_nat, n_nat, n, a, rows, cols)
    case False{}:
      a

def nj_finish(+n_nat: Nat, +n: U32, st: NJ) -> GaussJ:
  match st:
    case NJ{a, b, piv, rows, cols, r, c, +s}:
      a1 = nj_unscramble(U32.is_eq(s, 0), n_nat, n, a, rows, cols)
      GaussJ{dump_f(Nat.mul(n_nat, n_nat), a1), dump_f(n_nat, b), nj_stop(s)}

def gaussj_nonempty(+n: Nat, a_list: List<&2, D.F64>, b_list: List<&2, D.F64>) -> GaussJ:
  +d1 = arr_depth(n)
  +d2 = arr_depth(Nat.mul(n, n))
  +nu = U32.from_nat(n)
  st : NJ = NJ{load_f(d2, a_list), load_f(d1, b_list), Array.new(U32, d1, 0), Array.new(U32, d1, 0), Array.new(U32, d1, 0), 0, 0, 0}
  nj_finish(n, nu, nj_loop(n, n, nu, 0, st))

def gaussj_checked(dim_ok: Bool, empty: Bool, +n: Nat, a_list: List<&2, D.F64>, b_list: List<&2, D.F64>) -> Result<&2, &2, Err, GaussJ>:
  match dim_ok empty:
    case False{} _:
      Fail{BadDim{}}
    case True{} True{}:
      Done{GaussJ{[], [], None{}}}
    case True{} False{}:
      Done{gaussj_nonempty(n, a_list, b_list)}

# a: n*n row-major, b: n.
def gaussj(+n: Nat, +a_list: List<&2, D.F64>, +b_list: List<&2, D.F64>) -> Result<&2, &2, Err, GaussJ>:
  +dim_ok = fits(n) && Nat.is_eq(List.length(&2, D.F64, a_list), Nat.mul(n, n)) && Nat.is_eq(List.length(&2, D.F64, b_list), n)
  gaussj_checked(dim_ok, Nat.is_eq(n, 0n), n, a_list, b_list)

# ---- Weighted normal equations ----
#
# Each entry A[j, k] (k <= j) and b[j] accumulates in exact point order
# i = 0..m-1:
#   wt = col_j[i] * w[i]
#   A[j, k] += wt * col_k[i]
#   b[j]    += y[i] * wt
# Every entry is independent, so normal_kernel_tree packs them into
# balanced binary trees; it evaluated the halves side by side, and on
# this branch evaluates them one after the other (and columns_finite's
# checks too): normal_kernel falls back on the tree for columns of uneven
# lengths, and a def that can reach a fork runs as tasks, not on the
# stack, once there is more than one thread, with every caller of it (a
# fit's whole pass, in AASpectra). Not parallel, then, for that reason;
# a caller with many fits to do is the grain.
# normal_kernel, what normal_equations and bounded_linear use, runs them
# one after another instead: a job owns its two columns, so every node of
# a column is counted and released once a job, which at a fit's sizes (tens
# of columns, hundreds of points) costs more than the cores give back (an
# AAS fit of 14 spectra: 8.5 s with the tree, 7.1 s in a row, one thread;
# with four threads the tree was slower still).

def dot_a(cj: List<&2, D.F64>, ck: List<&2, D.F64>, w: List<&2, D.F64>, +acc: D.F64) -> D.F64:
  match cj ck w:
    case Con{xj, tj} Con{xk, tk} Con{wi, tw}:
      dot_a(tj, tk, tw, D.add(acc, D.mul(D.mul(xj, wi), xk)))
    case _ _ _:
      acc

def dot_y(cj: List<&2, D.F64>, y: List<&2, D.F64>, w: List<&2, D.F64>, +acc: D.F64) -> D.F64:
  match cj y w:
    case Con{xj, tj} Con{yi, ty} Con{wi, tw}:
      dot_y(tj, ty, tw, D.add(acc, D.mul(yi, D.mul(xj, wi))))
    case _ _ _:
      acc

type AJob is Data:
  AJob{j: U32, k: U32, cj: List<&2, D.F64>, ck: List<&2, D.F64>}

type AVal is Data:
  AVal{j: U32, k: U32, v: D.F64}

type ATree is Data:
  JEmpty{}
  JLeaf{job: AJob}
  JNode{l: ATree, r: ATree}

type BTree is Data:
  CEmpty{}
  CLeaf{col: List<&2, D.F64>}
  CNode{l: BTree, r: BTree}

def apair(xs: List<&2, ATree>) -> List<&2, ATree>:
  match xs:
    case Nil{}:
      []
    case Con{a, Nil{}}:
      [a]
    case Con{a, Con{b, t}}:
      JNode{a, b} <> apair(t)

def apack(fuel: Nat, xs: List<&2, ATree>) -> ATree:
  match fuel xs:
    case _ Nil{}:
      JEmpty{}
    case _ Con{t, Nil{}}:
      t
    case 0n Con{t, _}:
      t
    case 1n+p xs0:
      apack(p, apair(xs0))

def bpair(xs: List<&2, BTree>) -> List<&2, BTree>:
  match xs:
    case Nil{}:
      []
    case Con{a, Nil{}}:
      [a]
    case Con{a, Con{b, t}}:
      CNode{a, b} <> bpair(t)

def bpack(fuel: Nat, xs: List<&2, BTree>) -> BTree:
  match fuel xs:
    case _ Nil{}:
      CEmpty{}
    case _ Con{t, Nil{}}:
      t
    case 0n Con{t, _}:
      t
    case 1n+p xs0:
      bpack(p, bpair(xs0))

def make_row_jobs(ks: List<&2, List<&2, D.F64>>, +j: U32, +k: U32, +cj: List<&2, D.F64>, acc: List<&2, ATree>) -> List<&2, ATree>:
  match ks:
    case Nil{}:
      acc
    case Con{ck, t}:
      make_row_jobs(t, j, U32.add(k, 1), cj, JLeaf{AJob{j, k, cj, ck}} <> acc)

def make_a_jobs(cols: List<&2, List<&2, D.F64>>, +j: U32, seen: List<&2, List<&2, D.F64>>, acc: List<&2, ATree>) -> List<&2, ATree>:
  match cols:
    case Nil{}:
      acc
    case Con{+cj, t}:
      +seen1 = List.append(&2, List<&2, D.F64>, seen, [cj])
      make_a_jobs(t, U32.add(j, 1), seen1, make_row_jobs(seen1, j, 0, cj, acc))

def make_b_leaves(cols: List<&2, List<&2, D.F64>>) -> List<&2, BTree>:
  match cols:
    case Nil{}:
      []
    case Con{c, t}:
      CLeaf{c} <> make_b_leaves(t)

def eval_a(t: ATree, +w: List<&2, D.F64>) -> List<&2, AVal>:
  match t:
    case JEmpty{}:
      []
    case JLeaf{AJob{j, k, cj, ck}}:
      [AVal{j, k, dot_a(cj, ck, w, zero())}]
    case JNode{l, r}:
      a = eval_a(l, w)
      b = eval_a(r, w)
      List.append(&2, AVal, a, b)

def eval_b(t: BTree, +y: List<&2, D.F64>, +w: List<&2, D.F64>) -> List<&2, D.F64>:
  match t:
    case CEmpty{}:
      []
    case CLeaf{c}:
      [dot_y(c, y, w, zero())]
    case CNode{l, r}:
      a = eval_b(l, y, w)
      b = eval_b(r, y, w)
      List.append(&2, D.F64, a, b)

def fill_sym(vs: List<&2, AVal>, +nu: U32, a: Array<D.F64>) -> Array<D.F64>:
  match vs:
    case Nil{}:
      a
    case Con{AVal{+j, +k, +v}, t}:
      a1 = Array.set(D.F64, a, U32.add(U32.mul(j, nu), k), v)
      a2 = Array.set(D.F64, a1, U32.add(U32.mul(k, nu), j), v)
      fill_sym(t, nu, a2)

# The same sums on lent lists (never owned: a column that a job held was
# counted node by node as its sum took it), four sums a pass and no list
# made. Row j's sums all have the factor wt[i] = col_j[i] * w[i]: A[j, k]
# adds wt[i] * col_k[i] and b[j] adds y[i] * wt[i] (the product's two
# orders are the same bits), so a pass walks col_j, w and four of col_0 ..
# col_j, y at once, wt[i] made once a point and each sum in its own
# accumulator in point order: the numbers are the ones the sums made one
# by one, and the four chains of additions run in the machine side by
# side.

# (The compiler lends a list to a def only while no caller hands it the
# list at its last use: one such caller, and the def owns the list for
# all, taking each node apart as it reads. So normal_kernel_even drops
# cols, y and w after the rows are summed: every walk below reads lists
# that have a later use, whoever calls normal_kernel and with what. And
# no walk names a list again after matching it: see nk_dot4.)

# acc + sum (u[i] * w[i]) * v[i], to the first end of the three
def nk_dot(+u: List<&2, D.F64>, +w: List<&2, D.F64>, +v: List<&2, D.F64>, +acc: D.F64) -> D.F64:
  match u w v:
    case Con{x, tu} Con{wi, tw} Con{y, tv}:
      nk_dot(tu, tw, tv, D.add(acc, D.mul(D.mul(x, wi), y)))
    case _ _ _:
      acc

type Q4 is Data:
  Q4{a: D.F64, b: D.F64, c: D.F64, d: D.F64}

# nk_dot of u and w with each of four lists of their length (to the first
# end of the six: normal_kernel sums this way only lists of one length).
# The lists are never used whole after they are matched: a matched list
# named again is put together again from its parts, which makes the def
# its owner.
def nk_dot4(+u: List<&2, D.F64>, +w: List<&2, D.F64>, +v1: List<&2, D.F64>, +v2: List<&2, D.F64>, +v3: List<&2, D.F64>, +v4: List<&2, D.F64>, +a1: D.F64, +a2: D.F64, +a3: D.F64, +a4: D.F64) -> Q4:
  match u w v1 v2 v3 v4:
    case Con{x, tu} Con{wi, tw} Con{y1, t1} Con{y2, t2} Con{y3, t3} Con{y4, t4}:
      +xw = D.mul(x, wi)
      nk_dot4(tu, tw, t1, t2, t3, t4, D.add(a1, D.mul(xw, y1)), D.add(a2, D.mul(xw, y2)), D.add(a3, D.mul(xw, y3)), D.add(a4, D.mul(xw, y4)))
    case _ _ _ _ _ _:
      Q4{a1, a2, a3, a4}

# A[j, k] and its mirror
def nk_seta(a: Array<D.F64>, +j: U32, +k: U32, +nu: U32, +v: D.F64) -> Array<D.F64>:
  Array.set(D.F64, Array.set(D.F64, a, U32.add(U32.mul(j, nu), k), v), U32.add(U32.mul(k, nu), j), v)

def nk_put4(q: Q4, +j: U32, +k: U32, +nu: U32, a: Array<D.F64>) -> Array<D.F64>:
  match q:
    case Q4{+v1, +v2, +v3, +v4}:
      nk_seta(nk_seta(nk_seta(nk_seta(a, j, k, nu, v1), j, U32.add(k, 1), nu, v2), j, U32.add(k, 2), nu, v3), j, U32.add(k, 3), nu, v4)

# the row's last sums: three, two or one of A's, then b[j] (cell bi)
def nk_put3(q: Q4, +j: U32, +k: U32, +nu: U32, +bi: U32, a: Array<D.F64>) -> Array<D.F64>:
  match q:
    case Q4{+v1, +v2, +v3, +vb}:
      Array.set(D.F64, nk_seta(nk_seta(nk_seta(a, j, k, nu, v1), j, U32.add(k, 1), nu, v2), j, U32.add(k, 2), nu, v3), bi, vb)

def nk_put2(q: Q4, +j: U32, +k: U32, +nu: U32, +bi: U32, a: Array<D.F64>) -> Array<D.F64>:
  match q:
    case Q4{+v1, +v2, +vb, _}:
      Array.set(D.F64, nk_seta(nk_seta(a, j, k, nu, v1), j, U32.add(k, 1), nu, v2), bi, vb)

def nk_put1(q: Q4, +j: U32, +k: U32, +nu: U32, +bi: U32, a: Array<D.F64>) -> Array<D.F64>:
  match q:
    case Q4{+v1, +vb, _, _}:
      Array.set(D.F64, nk_seta(a, j, k, nu, v1), bi, vb)

# left of A's sums to go (under four: columns c1 .. c_left, the others
# any list), then b[j]; cj: the row's column
def nk_tail(left: Nat, +c1: List<&2, D.F64>, +c2: List<&2, D.F64>, +c3: List<&2, D.F64>, +y: List<&2, D.F64>, +cj: List<&2, D.F64>, +w: List<&2, D.F64>, +j: U32, +k: U32, +nu: U32, +bi: U32, a: Array<D.F64>) -> Array<D.F64>:
  match left:
    case 3n:
      nk_put3(nk_dot4(cj, w, c1, c2, c3, y, zero(), zero(), zero(), zero()), j, k, nu, bi, a)
    case 2n:
      nk_put2(nk_dot4(cj, w, c1, c2, y, y, zero(), zero(), zero(), zero()), j, k, nu, bi, a)
    case 1n:
      nk_put1(nk_dot4(cj, w, c1, y, y, y, zero(), zero(), zero(), zero()), j, k, nu, bi, a)
    case _:
      Array.set(D.F64, a, bi, nk_dot(cj, w, y, zero()))

# the sums a tail makes of left with have columns in hand: left, or none
# (only b[j]) where the columns ran out first
def nk_few(+left: U32, +have: U32) -> Nat:
  U32.to_nat(Bool.pick(U32, U32.is_le(left, have), left, 0))

# row j's sums A[j, k .. j] (left of them; four: at least four) and b[j].
# The columns are matched one at a time and passed on as they were
# matched (c1 .. c4, never ks again: see nk_dot4).
def nk_row(+ks: List<&2, List<&2, D.F64>>, four: Bool, +left: U32, +y: List<&2, D.F64>, +cj: List<&2, D.F64>, +w: List<&2, D.F64>, +j: U32, +k: U32, +nu: U32, +bi: U32, a: Array<D.F64>) -> Array<D.F64>:
  match ks:
    case Con{c1, t1}:
      match t1:
        case Con{c2, t2}:
          match t2:
            case Con{c3, t3}:
              match t3:
                case Con{c4, t}:
                  match four:
                    case True{}:
                      +l2 = U32.sub(left, 4)
                      nk_row(t, U32.is_le(4, l2), l2, y, cj, w, j, U32.add(k, 4), nu, bi, nk_put4(nk_dot4(cj, w, c1, c2, c3, c4, zero(), zero(), zero(), zero()), j, k, nu, a))
                    case False{}:
                      nk_tail(nk_few(left, 3), c1, c2, c3, y, cj, w, j, k, nu, bi, a)
                case Nil{}:
                  nk_tail(nk_few(left, 3), c1, c2, c3, y, cj, w, j, k, nu, bi, a)
            case Nil{}:
              nk_tail(nk_few(left, 2), c1, c2, y, y, cj, w, j, k, nu, bi, a)
        case Nil{}:
          nk_tail(nk_few(left, 1), c1, y, y, y, cj, w, j, k, nu, bi, a)
    case Nil{}:
      nk_tail(0n, y, y, y, y, cj, w, j, k, nu, bi, a)

# the rows from j on; b[j] goes in cell nn + j
def nk_rows(+js: List<&2, List<&2, D.F64>>, +all: List<&2, List<&2, D.F64>>, +j: U32, +y: List<&2, D.F64>, +w: List<&2, D.F64>, +nu: U32, +nn: U32, a: Array<D.F64>) -> Array<D.F64>:
  match js:
    case Nil{}:
      a
    case Con{cj, t}:
      +left = U32.add(j, 1)
      nk_rows(t, all, left, y, w, nu, nn, nk_row(all, U32.is_le(4, left), left, y, cj, w, j, 0, nu, U32.add(nn, j), a))

def nk_split(+nn: Nat, +xs: List<&2, D.F64>) -> Normal:
  Normal{List.take(&2, D.F64, xs, nn), List.drop(&2, D.F64, xs, nn)}

def nk_cnt(+cols: List<&2, List<&2, D.F64>>, +acc: Nat) -> Nat:
  match cols:
    case Nil{}:
      acc
    case Con{c, t}:
      nk_cnt(t, 1n+acc)

# the sums of lists of one length, on the lists themselves (what
# normal_kernel_even was; test/NormalSame holds the flat one to it)
def normal_kernel_lists(+cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>) -> Normal:
  +n = nk_cnt(cols, 0n)
  +nn = Nat.mul(n, n)
  +all = Nat.add(nn, n)
  mat = nk_rows(cols, cols, 0, y, w, U32.from_nat(n), U32.from_nat(nn), Array.new(D.F64, arr_depth(all), zero()))
  _ = cols
  _ = y
  _ = w
  nk_split(nn, dump_f(all, mat))

# ---- the same sums on flat columns ----

# A list of doubles shared by a fit is read through two cells a number
# (its node's count and the number's own), six lists a pass: most of a
# pass was waiting for memory. So each list is first written once into two
# Array<U32> (its numbers' lo words and hi words), and the sums read
# those. They are nk_dot4's sums, to the bit: u[i] = col_j[i] * w[i], then
# u[i] * v[i] added in point order, each sum in its own accumulator, four
# sums a pass.
#
# An array has one owner and a def reads one word of it a round (the word
# comes back beside the array), so a pass holds each of its arrays once:
# u is an array of its own, made once a row, and row j's other factors
# are the columns j, j - 1 .. 0 taken four at a time off a chain, then one
# at a time (a pass of one sum) for the three or fewer left, then y.

# a list's numbers as words
type Wd is Type:
  Wd{lo: Array<U32>, hi: Array<U32>}

# columns, each a Wd
type Cs is Type:
  CNil{}
  CCon{lo: Array<U32>, hi: Array<U32>, rest: Cs}

def nm_len(+xs: List<&2, D.F64>, +acc: U32) -> U32:
  match xs:
    case Nil{}:
      acc
    case Con{x, t}:
      nm_len(t, U32.add(acc, 1))

def nm_word(lo: Array<U32>, hi: Array<U32>, +i: U32, x: D.F64) -> Wd:
  match x:
    case D.Bits{+l, +h}:
      Wd{Array.set(U32, lo, i, l), Array.set(U32, hi, i, h)}

def nm_load(+xs: List<&2, D.F64>, p: Wd, +i: U32) -> Wd:
  match xs p:
    case Nil{} q:
      q
    case Con{x, t} Wd{lo, hi}:
      nm_load(t, nm_word(lo, hi, i, x), U32.add(i, 1))

def nm_cons(p: Wd, rest: Cs) -> Cs:
  match p:
    case Wd{lo, hi}:
      CCon{lo, hi, rest}

def nm_rev(xs: Cs, acc: Cs) -> Cs:
  match xs:
    case CNil{}:
      acc
    case CCon{lo, hi, r}:
      nm_rev(r, CCon{lo, hi, acc})

# the columns loaded, the last first (d: an array's depth)
def nm_all(+cols: List<&2, List<&2, D.F64>>, +d: Nat, acc: Cs) -> Cs:
  match cols:
    case Nil{}:
      acc
    case Con{c, t}:
      nm_all(t, d, nm_cons(nm_load(c, Wd{[0 : U32^d], [0 : U32^d]}, 0), acc))

type U6 is Type:
  U6{cl: Array<U32>, ch: Array<U32>, wl: Array<U32>, wh: Array<U32>, ul: Array<U32>, uh: Array<U32>}

# u[i] = c[i] * w[i] for the m points from i on (each array comes with
# its word at i)
def nm_u(m: Nat, +i: U32, cl: Array<U32> & U32, ch: Array<U32> & U32, wl: Array<U32> & U32, wh: Array<U32> & U32, ul: Array<U32>, uh: Array<U32>) -> U6:
  match m:
    case 0n:
      (a, xl) = cl
      (b, xh) = ch
      (c, vl) = wl
      (e, vh) = wh
      U6{a, b, c, e, ul, uh}
    case 1n+q:
      (a, +xl) = cl
      (b, +xh) = ch
      (c, +vl) = wl
      (e, +vh) = wh
      +j = U32.add(i, 1)
      +u = D.mul(D.of_bits(xh, xl), D.of_bits(vh, vl))
      nm_u(q, j, a[j], b[j], c[j], e[j], Array.set(U32, ul, i, D.word_lo(u)), Array.set(U32, uh, i, D.word_hi(u)))

type D1 is Type:
  D1{s: D.F64, ul: Array<U32>, uh: Array<U32>, l: Array<U32>, h: Array<U32>}

# acc + sum u[i] * v[i] over the m points from i on
def nm_dot1(m: Nat, +i: U32, ul: Array<U32> & U32, uh: Array<U32> & U32, l: Array<U32> & U32, h: Array<U32> & U32, +acc: D.F64) -> D1:
  match m:
    case 0n:
      (a, xl) = ul
      (b, xh) = uh
      (c, yl) = l
      (e, yh) = h
      D1{acc, a, b, c, e}
    case 1n+q:
      (a, +xl) = ul
      (b, +xh) = uh
      (c, +yl) = l
      (e, +yh) = h
      +j = U32.add(i, 1)
      nm_dot1(q, j, a[j], b[j], c[j], e[j], D.add(acc, D.mul(D.of_bits(xh, xl), D.of_bits(yh, yl))))

type D4 is Type:
  D4{s: Q4, ul: Array<U32>, uh: Array<U32>, l1: Array<U32>, h1: Array<U32>, l2: Array<U32>, h2: Array<U32>, l3: Array<U32>, h3: Array<U32>, l4: Array<U32>, h4: Array<U32>}

# four of those sums at once
def nm_dot4(m: Nat, +i: U32, ul: Array<U32> & U32, uh: Array<U32> & U32, l1: Array<U32> & U32, h1: Array<U32> & U32, l2: Array<U32> & U32, h2: Array<U32> & U32, l3: Array<U32> & U32, h3: Array<U32> & U32, l4: Array<U32> & U32, h4: Array<U32> & U32, +a1: D.F64, +a2: D.F64, +a3: D.F64, +a4: D.F64) -> D4:
  match m:
    case 0n:
      (a, xl) = ul
      (b, xh) = uh
      (c1, y1l) = l1
      (e1, y1h) = h1
      (c2, y2l) = l2
      (e2, y2h) = h2
      (c3, y3l) = l3
      (e3, y3h) = h3
      (c4, y4l) = l4
      (e4, y4h) = h4
      D4{Q4{a1, a2, a3, a4}, a, b, c1, e1, c2, e2, c3, e3, c4, e4}
    case 1n+q:
      (a, +xl) = ul
      (b, +xh) = uh
      (c1, +y1l) = l1
      (e1, +y1h) = h1
      (c2, +y2l) = l2
      (e2, +y2h) = h2
      (c3, +y3l) = l3
      (e3, +y3h) = h3
      (c4, +y4l) = l4
      (e4, +y4h) = h4
      +j = U32.add(i, 1)
      +x = D.of_bits(xh, xl)
      nm_dot4(q, j, a[j], b[j], c1[j], e1[j], c2[j], e2[j], c3[j], e3[j], c4[j], e4[j], D.add(a1, D.mul(x, D.of_bits(y1h, y1l))), D.add(a2, D.mul(x, D.of_bits(y2h, y2l))), D.add(a3, D.mul(x, D.of_bits(y3h, y3l))), D.add(a4, D.mul(x, D.of_bits(y4h, y4l))))

# a row at work: the columns still to multiply (xs: the first is column
# k, the next k - 1 ..), those done (seen: the lowest first), u, the sums
type St is Type:
  St{xs: Cs, seen: Cs, ul: Array<U32>, uh: Array<U32>, a: Array<D.F64>}

# after a pass of four: A[j, k .. k - 3] and their mirrors
def nm_g4(r: D4, xs: Cs, seen: Cs, a: Array<D.F64>, +j: U32, +k: U32, +nu: U32) -> St:
  match r:
    case D4{Q4{+v1, +v2, +v3, +v4}, ul, uh, l1, h1, l2, h2, l3, h3, l4, h4}:
      St{xs, CCon{l4, h4, CCon{l3, h3, CCon{l2, h2, CCon{l1, h1, seen}}}}, ul, uh, nk_seta(nk_seta(nk_seta(nk_seta(a, j, k, nu, v1), j, U32.sub(k, 1), nu, v2), j, U32.sub(k, 2), nu, v3), j, U32.sub(k, 3), nu, v4)}

# after a pass of one: A[j, k] and its mirror
def nm_g1(r: D1, xs: Cs, seen: Cs, a: Array<D.F64>, +j: U32, +k: U32, +nu: U32) -> St:
  match r:
    case D1{+v, ul, uh, l, h}:
      St{xs, CCon{l, h, seen}, ul, uh, nk_seta(a, j, k, nu, v)}

# row j's sums with the columns left: four a pass while four are left,
# then one a pass (fuel: a pass at least a column)
def nm_grp(fuel: Nat, st: St, +j: U32, +k: U32, +m: Nat, +nu: U32) -> St:
  match fuel st:
    case 1n+r St{xs, seen, ul, uh, a}:
      match xs:
        case CNil{}:
          St{CNil{}, seen, ul, uh, a}
        case CCon{l1, h1, x1}:
          match x1:
            case CNil{}:
              nm_grp(r, nm_g1(nm_dot1(m, 0, ul[0], uh[0], l1[0], h1[0], zero()), CNil{}, seen, a, j, k, nu), j, U32.sub(k, 1), m, nu)
            case CCon{l2, h2, x2}:
              match x2:
                case CNil{}:
                  nm_grp(r, nm_g1(nm_dot1(m, 0, ul[0], uh[0], l1[0], h1[0], zero()), CCon{l2, h2, CNil{}}, seen, a, j, k, nu), j, U32.sub(k, 1), m, nu)
                case CCon{l3, h3, x3}:
                  match x3:
                    case CNil{}:
                      nm_grp(r, nm_g1(nm_dot1(m, 0, ul[0], uh[0], l1[0], h1[0], zero()), CCon{l2, h2, CCon{l3, h3, CNil{}}}, seen, a, j, k, nu), j, U32.sub(k, 1), m, nu)
                    case CCon{l4, h4, x4}:
                      nm_grp(r, nm_g4(nm_dot4(m, 0, ul[0], uh[0], l1[0], h1[0], l2[0], h2[0], l3[0], h3[0], l4[0], h4[0], zero(), zero(), zero(), zero()), x4, seen, a, j, k, nu), j, U32.sub(k, 4), m, nu)
    case _ s:
      s

# the rows: the columns not yet a row's (todo: the next row's first),
# those that were (done: the last first), y, w, the sums
type Rw is Type:
  Rw{todo: Cs, done: Cs, yl: Array<U32>, yh: Array<U32>, wl: Array<U32>, wh: Array<U32>, a: Array<D.F64>}

# b[j] in its cell bi
def nm_b(r: D1, rest: Cs, done: Cs, wl: Array<U32>, wh: Array<U32>, a: Array<D.F64>, +bi: U32) -> Rw:
  match r:
    case D1{+v, ul, uh, yl, yh}:
      Rw{rest, done, yl, yh, wl, wh, Array.set(D.F64, a, bi, v)}

# a row's end: its columns back as the done ones, then b[j]
def nm_end(st: St, rest: Cs, yl: Array<U32>, yh: Array<U32>, wl: Array<U32>, wh: Array<U32>, +m: Nat, +bi: U32) -> Rw:
  match st:
    case St{xs, seen, ul, uh, a}:
      nm_b(nm_dot1(m, 0, ul[0], uh[0], yl[0], yh[0], zero()), rest, nm_rev(seen, CNil{}), wl, wh, a, bi)

# row j, its u made: the sums with columns j .. 0, then b[j]
def nm_row(u: U6, rest: Cs, done: Cs, yl: Array<U32>, yh: Array<U32>, a: Array<D.F64>, +j: U32, +m: Nat, +nu: U32, +nn: U32) -> Rw:
  match u:
    case U6{cl, ch, wl, wh, ul, uh}:
      nm_end(nm_grp(Nat.add(U32.to_nat(j), 2n), St{CCon{cl, ch, done}, CNil{}, ul, uh, a}, j, j, m, nu), rest, yl, yh, wl, wh, m, U32.add(nn, j))

def nm_rows(left: Nat, st: Rw, +j: U32, +m: Nat, +d: Nat, +nu: U32, +nn: U32) -> Rw:
  match left st:
    case 1n+r Rw{todo, done, yl, yh, wl, wh, a}:
      match todo:
        case CNil{}:
          Rw{CNil{}, done, yl, yh, wl, wh, a}
        case CCon{cl, ch, rest}:
          nm_rows(r, nm_row(nm_u(m, 0, cl[0], ch[0], wl[0], wh[0], [0 : U32^d], [0 : U32^d]), rest, done, yl, yh, a, j, m, nu, nn), U32.add(j, 1), m, d, nu, nn)
    case _ s:
      s

def nm_start(y: Wd, w: Wd, todo: Cs, a: Array<D.F64>) -> Rw:
  match y w:
    case Wd{yl, yh} Wd{wl, wh}:
      Rw{todo, CNil{}, yl, yh, wl, wh, a}

def nm_out(st: Rw, +nn: Nat, +all: Nat) -> Normal:
  match st:
    case Rw{todo, done, yl, yh, wl, wh, a}:
      nk_split(nn, dump_f(all, a))

# the sums of lists of one length (the lists are read once each, into
# their arrays, and dropped here: see nk_dot4 on who owns a list)
def normal_kernel_even(+cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>) -> Normal:
  +n = nk_cnt(cols, 0n)
  +m = nm_len(y, 0)
  +d = arr_depth(U32.to_nat(m))
  +nn = Nat.mul(n, n)
  +all = Nat.add(nn, n)
  st = nm_start(nm_load(y, Wd{[0 : U32^d], [0 : U32^d]}, 0), nm_load(w, Wd{[0 : U32^d], [0 : U32^d]}, 0), nm_rev(nm_all(cols, d, CNil{}), CNil{}), Array.new(D.F64, arr_depth(all), zero()))
  _ = cols
  _ = y
  _ = w
  nm_out(nm_rows(n, st, 0, U32.to_nat(m), d, U32.from_nat(n), U32.from_nat(nn)), nn, all)

# the entries as a tree of jobs run all at once (what normal_kernel was;
# now only the sums of lists of several lengths, each to its shorter end)
def normal_kernel_tree(+cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>) -> Normal:
  +n = List.length(&2, List<&2, D.F64>, cols)
  +nn = Nat.mul(n, n)
  +nu = U32.from_nat(n)
  at = apack(24n, make_a_jobs(cols, 0, [], []))
  bt = bpack(24n, make_b_leaves(cols))
  av = eval_a(at, w)
  bv = eval_b(bt, y, w)
  mat = fill_sym(av, nu, Array.new(D.F64, arr_depth(nn), zero()))
  Normal{dump_f(nn, mat), bv}

def nk_len(+xs: List<&2, D.F64>, +acc: U32) -> U32:
  match xs:
    case Nil{}:
      acc
    case Con{x, t}:
      nk_len(t, U32.add(acc, 1))

# whether each column has n points
def nk_lens(+cols: List<&2, List<&2, D.F64>>, +n: U32, +ok: Bool) -> Bool:
  match cols:
    case Nil{}:
      ok
    case Con{c, t}:
      nk_lens(t, n, Bool.and(ok, U32.is_eq(nk_len(c, 0), n)))

def nk_pick(even: Bool, +cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>) -> Normal:
  match even:
    case True{}:
      normal_kernel_even(cols, y, w)
    case False{}:
      normal_kernel_tree(cols, y, w)

# Only after dimension and value checks. Bounded fits validate once,
# not once per active set; solve_spd checks their generated A and b.
# (The lengths are counted first, a walk of each list: lists of one
# length, as every caller's are, are summed four sums a pass.)
def normal_kernel(+cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>) -> Normal:
  +n = nk_len(y, 0)
  nk_pick(Bool.and(U32.is_eq(nk_len(w, 0), n), nk_lens(cols, n, True{})), cols, y, w)

def normal_result(ne: Normal) -> Result<&2, &2, Err, Normal>:
  match ne:
    case Normal{+a, +b}:
      Bool.pick(Result<&2, &2, Err, Normal>, all_finite(a) && all_finite(b), Done{Normal{a, b}}, Fail{NonFinite{}})

def normal_checked(dim: Bool, ok: Bool, cols: List<&2, List<&2, D.F64>>, y: List<&2, D.F64>, w: List<&2, D.F64>) -> Result<&2, &2, Err, Normal>:
  match dim ok:
    case False{} _:
      Fail{BadDim{}}
    case True{} False{}:
      Fail{BadInput{}}
    case True{} True{}:
      normal_result(normal_kernel(cols, y, w))

def normal_equations(+cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>) -> Result<&2, &2, Err, Normal>:
  normal_checked(design_fits(cols, List.length(&2, D.F64, y), w), valid_data(cols, y, w), cols, y, w)

# ---- Bounded active-set linear least squares ----

def sub_scaled(y: List<&2, D.F64>, c: List<&2, D.F64>, +q: D.F64) -> List<&2, D.F64>:
  match y c:
    case Con{yi, ty} Con{ci, tc}:
      D.sub(yi, D.mul(q, ci)) <> sub_scaled(ty, tc, q)
    case _ _:
      []

def add_scaled(y: List<&2, D.F64>, c: List<&2, D.F64>, +q: D.F64) -> List<&2, D.F64>:
  match y c:
    case Con{yi, ty} Con{ci, tc}:
      D.add(yi, D.mul(q, ci)) <> add_scaled(ty, tc, q)
    case _ _:
      []

def subtract_frozen(ps: List<&2, Param>, cols: List<&2, List<&2, D.F64>>, act: List<&2, Bool>, target: List<&2, D.F64>) -> List<&2, D.F64>:
  match ps cols act:
    case Con{Param{q, _}, tp} Con{c, tc} Con{False{}, ta}:
      subtract_frozen(tp, tc, ta, sub_scaled(target, c, q))
    case Con{_, tp} Con{_, tc} Con{True{}, ta}:
      subtract_frozen(tp, tc, ta, target)
    case _ _ _:
      target

def select_active(cols: List<&2, List<&2, D.F64>>, act: List<&2, Bool>) -> List<&2, List<&2, D.F64>>:
  match cols act:
    case Con{c, tc} Con{True{}, ta}:
      c <> select_active(tc, ta)
    case Con{_, tc} Con{False{}, ta}:
      select_active(tc, ta)
    case _ _:
      []

def scatter_vals(ps: List<&2, Param>, act: List<&2, Bool>, qs: List<&2, D.F64>) -> List<&2, D.F64>:
  match ps act:
    case Con{Param{v, _}, tp} Con{False{}, ta}:
      v <> scatter_vals(tp, ta, qs)
    case Con{_, tp} Con{True{}, ta}:
      match qs:
        case Con{x, tq}:
          x <> scatter_vals(tp, ta, tq)
        case Nil{}:
          []
    case _ _:
      []

def clamp_all(ps: List<&2, Param>, xs: List<&2, D.F64>) -> List<&2, Param>:
  match ps xs:
    case Con{Param{+v, +bd}, tp} Con{x, tx}:
      Param{clamp_param(Param{v, bd}, x), bd} <> clamp_all(tp, tx)
    case _ _:
      []

def check_violated(xs: List<&2, D.F64>, ps: List<&2, Param>) -> List<&2, Bool>:
  match xs ps:
    case Con{x, tx} Con{Param{v, _}, tp}:
      Bool.not(D.eq(x, v)) <> check_violated(tx, tp)
    case _ _:
      []

def any_true(bs: List<&2, Bool>) -> Bool:
  match bs:
    case Nil{}:
      False{}
    case Con{True{}, _}:
      True{}
    case Con{False{}, t}:
      any_true(t)

def update_active(act: List<&2, Bool>, viol: List<&2, Bool>) -> List<&2, Bool>:
  match act viol:
    case Con{a, ta} Con{v, tv}:
      Bool.and(a, Bool.not(v)) <> update_active(ta, tv)
    case _ _:
      []

def zeros(m: Nat) -> List<&2, D.F64>:
  match m:
    case 0n:
      []
    case 1n+p:
      zero() <> zeros(p)

def predict_go(vals: List<&2, D.F64>, cols: List<&2, List<&2, D.F64>>, acc: List<&2, D.F64>) -> List<&2, D.F64>:
  match vals cols:
    case Con{x, tv} Con{c, tc}:
      predict_go(tv, tc, add_scaled(acc, c, x))
    case _ _:
      acc

def diag_go(rem: Nat, +n: U32, +i: U32, st: Dump) -> List<&2, D.F64>:
  match rem st:
    case 0n Dump{a, acc}:
      List.reverse(&2, D.F64, acc)
    case 1n+p Dump{a, acc}:
      diag_go(p, n, U32.add(i, 1), dump_f_put(Array.get(D.F64, a, U32.add(U32.mul(i, n), i)), acc))

def diag(+n: Nat, inv: List<&2, D.F64>) -> List<&2, D.F64>:
  diag_go(n, U32.from_nat(n), 0, Dump{load_f(arr_depth(Nat.mul(n, n)), inv), []})

def scatter_var(act: List<&2, Bool>, vs: List<&2, D.F64>) -> List<&2, D.F64>:
  match act:
    case Nil{}:
      []
    case Con{False{}, ta}:
      zero() <> scatter_var(ta, vs)
    case Con{True{}, ta}:
      match vs:
        case Con{v, tv}:
          v <> scatter_var(ta, tv)
        case Nil{}:
          []

def norm_params(ps: List<&2, Param>) -> List<&2, Param>:
  match ps:
    case Nil{}:
      []
    case Con{p, t}:
      normal_param(p) <> norm_params(t)

def init_active(ps: List<&2, Param>) -> List<&2, Bool>:
  match ps:
    case Nil{}:
      []
    case Con{p, t}:
      is_movable(p) <> init_active(t)

def bounded_branch(again: Bool, +cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>, +act: List<&2, Bool>, +vals: List<&2, D.F64>, +next_ps: List<&2, Param>, +next_act: List<&2, Bool>, +nf: Nat, inv: List<&2, D.F64>, rec: List<&2, Param> -> List<&2, Bool> -> Result<&2, &2, Err, Bounded>) -> Result<&2, &2, Err, Bounded>:
  match again:
    case True{}:
      rec(next_ps, next_act)
    case False{}:
      +pred = predict_go(vals, cols, zeros(List.length(&2, D.F64, y)))
      vars = scatter_var(act, diag(nf, inv))
      Bool.pick(Result<&2, &2, Err, Bounded>, all_finite(pred), Done{Bounded{vals, pred, vars}}, Fail{NonFinite{}})

def bounded_after_solve(+cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>, +ps: List<&2, Param>, +act: List<&2, Bool>, +nf: Nat, res: Result<&2, &2, Err, Solved>, rec: List<&2, Param> -> List<&2, Bool> -> Result<&2, &2, Err, Bounded>) -> Result<&2, &2, Err, Bounded>:
  match res:
    case Fail{e}:
      Fail{e}
    case Done{Solved{q, inv}}:
      +vals = scatter_vals(ps, act, q)
      +next_ps = clamp_all(ps, vals)
      +viol = check_violated(vals, next_ps)
      +next_act = update_active(act, viol)
      bounded_branch(any_true(viol), cols, y, w, act, vals, next_ps, next_act, nf, inv, rec)

def bounded_after_ne(+cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>, +ps: List<&2, Param>, +act: List<&2, Bool>, +nf: Nat, ne: Normal, rec: List<&2, Param> -> List<&2, Bool> -> Result<&2, &2, Err, Bounded>) -> Result<&2, &2, Err, Bounded>:
  match ne:
    case Normal{a, b}:
      bounded_after_solve(cols, y, w, ps, act, nf, solve_spd(nf, a, b), rec)

def bounded_go(fuel: Nat, +cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>, +ps: List<&2, Param>, +act: List<&2, Bool>) -> Result<&2, &2, Err, Bounded>:
  match fuel:
    case 0n:
      Fail{Singular{}}
    case 1n+p:
      +free_cols = select_active(cols, act)
      +nf = List.length(&2, List<&2, D.F64>, free_cols)
      +target = subtract_frozen(ps, cols, act, y)
      bounded_after_ne(cols, y, w, ps, act, nf, normal_kernel(free_cols, target, w), nps => nact => bounded_go(p, cols, y, w, nps, nact))

def bounded_checked(dim_ok: Bool, val_ok: Bool, +cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>, +ps: List<&2, Param>) -> Result<&2, &2, Err, Bounded>:
  match dim_ok val_ok:
    case False{} _:
      Fail{BadDim{}}
    case True{} False{}:
      Fail{BadInput{}}
    case True{} True{}:
      +nps = norm_params(ps)
      +act = init_active(nps)
      bounded_go(Nat.add(1n, List.length(&2, Param, nps)), cols, y, w, nps, act)

def bounded_linear(+cols: List<&2, List<&2, D.F64>>, +y: List<&2, D.F64>, +w: List<&2, D.F64>, +ps: List<&2, Param>) -> Result<&2, &2, Err, Bounded>:
  +m = List.length(&2, D.F64, y)
  +nc = List.length(&2, List<&2, D.F64>, cols)
  +np = List.length(&2, Param, ps)
  +dim_ok = Nat.is_eq(nc, np) && design_fits(cols, m, w)
  +val_ok = Nat.is_gt(m, 0n) && valid_data(cols, y, w) && all_params_finite(ps)
  bounded_checked(dim_ok, val_ok, cols, y, w, ps)
