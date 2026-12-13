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

# sincostab.c: __sincostab, 440 doubles, row i (|x| = i/128, i < 110) =
# (sn, ssn, cs, ccs), each its big-endian words (hi, lo) joined; 18 rows of
# 0 pad it to 128 rows
{
  sed -n '/^#ifdef BIG_ENDI/,/^#else/p' $d/sincostab.c |
    grep -o '0x[0-9A-Fa-f]\{8\}, *0x[0-9A-Fa-f]\{8\}' |
    sed 's/^0x\(........\), *0x\(........\)$/0x\1\2/'
  repeat 72 print 0x0000000000000000
} > $out/sin_tab.txt
(( $(wc -l < $out/sin_tab.txt) == 512 )) || { print -u2 "extract: sincostab.c has not 440 doubles"; exit 1 }

# usncs.h's constants in order (s1..s5, aa, bb, big, hp0, hp1, mp1, mp2,
# mp3, pp3, pp4, hpinv, toint), then s_sin.c's (sn3, sn5, cs2, cs4, cs6, in
# decimal) and the literal of do_sin's branch (0.126)
{
  sed -n 's/^static const double [a-z0-9]* = \(-\{0,1\}0x[0-9A-Fa-f.]*p-\{0,1\}[0-9]*\);.*/\1/p' $d/usncs.h
  sed -n 's/^  \(sn3\|sn5\|cs2\|cs4\|cs6\) = \([-0-9.E]*\)[,;]$/\2/p' $d/s_sin.c
  grep -q 'if (fabs (x) < 0.126)' $d/s_sin.c && print 0.126
} > $out/sin_consts.txt
(( $(wc -l < $out/sin_consts.txt) == 23 )) || { print -u2 "extract: usncs.h, s_sin.c changed"; exit 1 }

# branred.h's constants (big-endian words joined: t576, tm600, tm24, big,
# big1, hp0, hp1, mp1, mp2), dla.h's CN (split, 2^27 + 1)
{
  sed -n '/^#ifdef BIG_ENDI/,/^#else/p' $d/branred.h |
    grep -o '{{0x[0-9A-Fa-f]\{8\}, *0x[0-9A-Fa-f]\{8\}}}' |
    sed 's/^{{0x\(........\), *0x\(........\)}}$/0x\1\2/'
  sed -n 's/^#define  *CN  *\([0-9.]*\)$/\1/p' $d/dla.h
} > $out/branred_consts.txt
(( $(wc -l < $out/branred_consts.txt) == 10 )) || { print -u2 "extract: branred.h, dla.h changed"; exit 1 }

# e_log10.c's constants as the compiler reads them (two54, ivln10,
# log10_2hi, log10_2lo, in decimal; each line's comment gives its bits)
sed -n 's/^static const double [a-z0-9_]* = \([0-9.e+-]*\);.*/\1/p' $d/e_log10.c > $out/log10_consts.txt
(( $(wc -l < $out/log10_consts.txt) == 4 )) || { print -u2 "extract: e_log10.c changed"; exit 1 }

# uatan.tbl: cij[241][7] (x0 and the coefficients about it, for x in
# (1/16, 1)), big-endian words joined, 15 rows of 0 padding it to 256 rows
{
  sed -n '/^#ifdef BIG_ENDI/,/^#else/p' $d/uatan.tbl |
    grep -o '0X[0-9A-Fa-f]\{8\}, *0X[0-9A-Fa-f]\{8\}' |
    sed 's/^0X\(........\), *0X\(........\)$/0x\1\2/'
  repeat 105 print 0x0000000000000000
} > $out/atan_tab.txt
(( $(wc -l < $out/atan_tab.txt) == 1792 )) || { print -u2 "extract: uatan.tbl has not 241 rows"; exit 1 }

# atnat.h's constants that s_atan.c uses (d3..d13, a, b, c, d, e, hpi,
# mhpi, hpi1: big-endian words joined), s_atan.c's TWO52, dla.h's CN
{
  for n in d3 d5 d7 d9 d11 d13 a b c d e hpi mhpi hpi1; do
    sed -n '/^#ifdef BIG_ENDI/,/^#else/p' $d/atnat.h |
      sed -n "s/^\/\*\*\/ $n  *= {{0x\(........\), 0x\(........\)} },.*/0x\1\2/p"
  done
  sed -n 's/^#define  *TWO52  *\(0x[0-9a-f.]*p[0-9]*\)$/\1/p' $d/s_atan.c
  sed -n 's/^#define  *CN  *\([0-9.]*\)$/\1/p' $d/dla.h
} > $out/atan_consts.txt
(( $(wc -l < $out/atan_consts.txt) == 16 )) || { print -u2 "extract: atnat.h, s_atan.c, dla.h changed"; exit 1 }

# branred.h: toverp[75], 2/pi in base 2^24 (decimal), padded with 0 to 128
{
  sed -n '/^static const double toverp\[75\]/,/};/p' $d/branred.h | tail -n +2 |
    grep -o '[0-9]*\.0'
  repeat 53 print 0.0
} > $out/toverp.txt
(( $(wc -l < $out/toverp.txt) == 128 )) || { print -u2 "extract: toverp changed"; exit 1 }

# s_erf.c's constants as the compiler reads them (decimal; each comment
# gives the bits): tiny, half, one, two, erx, efx, then one file for each
# array (pp, qq, pa, qa, ra, sa, rb, sb; qq[0], qa[0], sa[0], sb[0] are 0.0)
sed -n 's/^  *\(tiny\|half\|one\|two\|erx\|efx\) = \([0-9.e+-]*\),.*/\2/p' $d/s_erf.c > $out/erf_consts.txt
(( $(wc -l < $out/erf_consts.txt) == 6 )) || { print -u2 "extract: s_erf.c's constants changed"; exit 1 }
for a n in pp 5 qq 6 pa 7 qa 7 ra 8 sa 9 rb 7 sb 8; do
  sed -n "/^  *$a\[\] = {/,/}/p" $d/s_erf.c | sed 's|/\*.*\*/||' |
    grep -o -- '-\?[0-9][0-9.]*e[+-][0-9]*\|-\?[0-9][0-9]*\.[0-9]*' > $out/erf_$a.txt
  (( $(wc -l < $out/erf_$a.txt) == n )) || { print -u2 "extract: s_erf.c's $a changed"; exit 1 }
done
