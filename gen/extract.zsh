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

# x * f, x a hexadecimal float and f a power of two (maybe negative), as a
# hexadecimal float: the products glibc's initializers leave to the compiler
scaled() {
  local x=$1 f=$2 flip=0 k=0 s
  if [[ $f == -* ]]; then flip=1; f=${f#-}; fi
  while (( f > 1 )); do
    if (( f % 2 != 0 )); then print -u2 "extract: $2 is not a power of two"; return 1; fi
    (( f /= 2, k += 1 ))
  done
  if [[ ! $x =~ '^(-?)(0x[0-9a-f.]+)p([-+]?[0-9]+)$' ]]; then print -u2 "extract: $x"; return 1; fi
  s=$match[1]
  if (( flip )); then
    if [[ $s == - ]]; then s=; else s=-; fi
  fi
  print -r -- "$s$match[2]p$(( match[3] + k ))"
}

# e_pow_log_data.c: .tab A(invc, logc, logctail) (its 0 pad is not kept),
# N = 128 rows
sed -n '/^\.tab = {/,/^},/p' $d/e_pow_log_data.c | grep '^A(' > $out/pow_tab.txt

# e_pow_log_data.c: ln2hi, ln2lo, poly A[0..6] (scaled as written)
{
  grep '^\.ln2hi\|^\.ln2lo' $d/e_pow_log_data.c | sed 's/^\.[a-z0-9]* = //'
  sed -n '/^\.poly = {/,/^},/p' $d/e_pow_log_data.c | grep '^-\?0x' | tr -d ',' |
    while read -r x star f; do
      if [[ -n $star ]]; then scaled $x $f; else print -r -- $x; fi
    done
} > $out/pow_consts.txt
