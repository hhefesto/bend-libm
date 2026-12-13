#!/usr/bin/env zsh
# Cut the numbers of glibc's data files that bend-libm's tables hold out of a
# glibc source tree (2.42), into gen/*.txt:
#
#   zsh gen/extract.zsh /path/to/glibc-2.42
#
# Only lines that hold numbers, comments dropped; tools/Table.bend turns
# each file into a Bend table (gen/tables.zsh).
set -eu
src=${1:?usage: extract.zsh GLIBC_SOURCE_DIR}
d=$src/sysdeps/ieee754/dbl-64
out=${0:A:h}

# e_exp_data.c: .tab = { ... }, the 2N words of __exp_data.tab
sed -n '/^\.tab = {/,/^},/p' $d/e_exp_data.c | grep '^0x' > $out/exp_tab.txt

# e_log_data.c: .tab (invc, logc) and .tab2 (chi, clo), N = 128 rows each
sed -n '/^\.tab = {/,/^},/p' $d/e_log_data.c | grep '^{' > $out/log_tab.txt
sed -n '/^\.tab2 = {/,/^},/p' $d/e_log_data.c | grep '^{' > $out/log_tab2.txt

# e_log_data.c: ln2hi, ln2lo, poly1 B[0..10], poly A[0..4]
{
  grep '^\.ln2hi\|^\.ln2lo' $d/e_log_data.c | sed 's/^\.[a-z0-9]* = //'
  sed -n '/^\.poly1 = {/,/^},/p' $d/e_log_data.c | grep '^-\?0x'
  sed -n '/^\.poly = {/,/^},/p' $d/e_log_data.c | grep '^-\?0x'
} > $out/log_consts.txt
