#!/usr/bin/env zsh
# Write ExpTab.bend, LogTab.bend, PowTab.bend, SinTab.bend, Log10Tab.bend,
# AtanTab.bend and ErfTab.bend from gen/*.txt (gen/extract.zsh's cut of
# glibc's data files) with tools/Table.bend:
#
#   zsh gen/tables.zsh [OUT_DIR]       (OUT_DIR: the repository by default)
#
# `nix flake check`'s tables check writes them anew and compares.
set -eu
root=${0:A:h:h}
out=${1:-$root}
tmp=$(mktemp -d)
trap 'rm -rf $tmp' EXIT
(cd $root/tools && bend Table.bend -o $tmp/table)
cd $root

{
  print -l 'import Base' 'import ./Tab.bend as T' '' \
    '# glibc 2.42 sysdeps/ieee754/dbl-64/e_exp_data.c, __exp_data.tab (N = 128):' \
    '# row k is (asuint64(T[k]), asuint64(H[k]) - (k << 52)/N), 2^(k/N) ~= H[k]*(1 + T[k])' ''
  $tmp/table gen/exp_tab.txt exp_tab 2 7
} > $out/ExpTab.bend

{
  print -l 'import Base' 'import ./Tab.bend as T' 'import ../bend-collections/src/math/f64.bend as D' '' \
    '# glibc 2.42 sysdeps/ieee754/dbl-64/e_log_data.c (LOG_TABLE_BITS 7, LOG_POLY_ORDER 6,' \
    '# LOG_POLY1_ORDER 12, no __FP_FAST_FMA): log_tab row i = (invc, logc),' \
    '# log_tab2 row i = (chi, clo); log_c0 ln2hi, log_c1 ln2lo, log_c2..log_c12' \
    '# poly1 B[0..10], log_c13..log_c17 poly A[0..4].' ''
  $tmp/table gen/log_tab.txt log_tab 2 7
  print
  $tmp/table gen/log_tab2.txt log_tab2 2 7
  print
  $tmp/table gen/log_consts.txt log_c 0 0
} > $out/LogTab.bend

{
  print -l 'import Base' 'import ./Tab.bend as T' 'import ../bend-collections/src/math/f64.bend as D' '' \
    '# glibc 2.42 sysdeps/ieee754/dbl-64/e_pow_log_data.c (POW_LOG_TABLE_BITS 7,' \
    '# POW_LOG_POLY_ORDER 8): pow_tab row i = (invc, logc, logctail) (the 0 pad' \
    '# dropped); pow_c0 ln2hi, pow_c1 ln2lo, pow_c2..pow_c8 poly A[0..6] (scaled' \
    '# as the initializer writes them).' ''
  $tmp/table gen/pow_tab.txt pow_tab 3 7
  print
  $tmp/table gen/pow_consts.txt pow_c 0 0
} > $out/PowTab.bend

{
  print -l 'import Base' 'import ./Tab.bend as T' 'import ../bend-collections/src/math/f64.bend as D' '' \
    '# glibc 2.42 sysdeps/ieee754/dbl-64: sincostab.c, usncs.h, s_sin.c, branred.h,' \
    '# dla.h. sin_tab row i = __sincostab (sn, ssn, cs, ccs) at |x| = i/128 (rows' \
    '# 110 to 127 are 0, never read); sin_c0..sin_c16 usncs.h (s1..s5, aa, bb, big,' \
    '# hp0, hp1, mp1, mp2, mp3, pp3, pp4, hpinv, toint), sin_c17..sin_c21 s_sin.c' \
    '# (sn3, sn5, cs2, cs4, cs6), sin_c22 do_sin'"'"'s 0.126; br_c0..br_c9 branred.h' \
    '# (t576, tm600, tm24, big, big1, hp0, hp1, mp1, mp2) and dla.h'"'"'s CN; toverp row' \
    '# i = toverp[i] (2/pi in base 2^24; rows 75 to 127 are 0).' ''
  $tmp/table gen/sin_tab.txt sin_tab 4 7
  print
  $tmp/table gen/sin_consts.txt sin_c 0 0
  print
  $tmp/table gen/branred_consts.txt br_c 0 0
  print
  $tmp/table gen/toverp.txt toverp 1 7
} > $out/SinTab.bend

{
  print -l 'import Base' 'import ../bend-collections/src/math/f64.bend as D' '' \
    '# glibc 2.42 sysdeps/ieee754/dbl-64/e_log10.c: log10_c0 two54, log10_c1 ivln10,' \
    '# log10_c2 log10_2hi, log10_c3 log10_2lo.' ''
  $tmp/table gen/log10_consts.txt log10_c 0 0
} > $out/Log10Tab.bend

{
  print -l 'import Base' 'import ./Tab.bend as T' 'import ../bend-collections/src/math/f64.bend as D' '' \
    '# glibc 2.42 sysdeps/ieee754/dbl-64: uatan.tbl, atnat.h, s_atan.c, dla.h.' \
    '# atan_tab row i = cij[i] (x0, then the coefficients about it; rows 241 to' \
    '# 255 are 0, never read); atan_c0..atan_c5 d3, d5, d7, d9, d11, d13, atan_c6..' \
    '# atan_c10 a, b, c, d, e (the branches'"'"' bounds), atan_c11 hpi, atan_c12 mhpi,' \
    '# atan_c13 hpi1, atan_c14 TWO52, atan_c15 CN.' ''
  $tmp/table gen/atan_tab.txt atan_tab 7 8
  print
  $tmp/table gen/atan_consts.txt atan_c 0 0
} > $out/AtanTab.bend

{
  print -l 'import Base' 'import ../bend-collections/src/math/f64.bend as D' '' \
    '# glibc 2.42 sysdeps/ieee754/dbl-64/s_erf.c: erf_c0 tiny, erf_c1 half, erf_c2 one,' \
    '# erf_c3 two, erf_c4 erx, erf_c5 efx; erf_ppI pp[I], erf_qqI qq[I], and so on' \
    '# for pa, qa, ra, sa, rb, sb.' ''
  $tmp/table gen/erf_consts.txt erf_c 0 0
  for a in pp qq pa qa ra sa rb sb; do
    print
    $tmp/table gen/erf_$a.txt erf_$a 0 0
  done
} > $out/ErfTab.bend
