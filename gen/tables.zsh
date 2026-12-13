#!/usr/bin/env zsh
# Write ExpTab.bend, LogTab.bend and PowTab.bend from gen/*.txt (gen/extract.zsh's cut of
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
