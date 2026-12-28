#!/usr/bin/env bash
# chain-mutants.sh [JOBS]: ChainSame.bend against planted mistakes. Each
# line of ChainSame.mutants.txt is a number, a tab and a sed expression,
# one mistake in one line of Spline.bend; each goes on a copy of this
# repo, where ChainSame.bend must fail on one of two seeds (killed). A
# mistake that changes no line, does not check, or passes (SURVIVED)
# makes the exit code 1.
# Needs bend and clang on PATH and bend-collections beside this repo; the
# mistakes are independent, so they run JOBS at a time (default: the cores).
#
# Left out, because they change no answer: chain.above with <= (on a
# knot the segment before gives the knot's y too, in the same bits);
# chain.forward handing chain.back True for the last curvature's
# finiteness (a curvature that is not finite makes the one before it not
# finite, and there is always one before it); fit.chain without valid(l)
# or valid(r), or without a sample's finiteness (a slope or a y that is
# not finite makes curvatures that are not, and a NaN x is in no order).
# And one the drawn cases do not reach: chain.back without its check of
# each curvature (the draws are small numbers: none overflows).
set -u
here=$(cd "$(dirname "$0")" && pwd); repo=$(dirname "$here"); jobs=${1:-$(nproc)}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
one() {
  n=$1; sedx=$2; m=$tmp/$n
  mkdir -p "$m/bend-libm/test"
  cp "$repo"/*.bend "$m/bend-libm/"; cp "$repo"/test/ChainSame.bend "$m/bend-libm/test/"
  ln -s "$(dirname "$repo")/bend-collections" "$m/bend-collections"
  sed -i "$sedx" "$m/bend-libm/Spline.bend"
  ch=$(diff "$repo/Spline.bend" "$m/bend-libm/Spline.bend" | grep -c '^>')
  cd "$m/bend-libm/test" || exit 2
  if [ "$ch" != 1 ]; then echo "$n NOT ONE LINE ($ch)"; return; fi
  if ! bend ../Spline.bend --check-only > "$m/check.log" 2>&1; then echo "$n DOES NOT CHECK"; return; fi
  if ! bend ChainSame.bend -o chain-same > "$m/build.log" 2>&1; then echo "$n DOES NOT BUILD"; return; fi
  rc=0; for s in 15485863 30971726; do ./chain-same 4000 $s > "$m/run.$s.log" 2>&1 || rc=1; done
  if [ $rc = 0 ]; then echo "$n SURVIVED"; else echo "$n killed: $(tail -qn1 "$m"/run.*.log | grep -o '[0-9]* mismatches' | paste -sd' ')"; fi
}
export -f one; export tmp repo
export HOME=${HOME:-$tmp} BEND_NO_TELEMETRY=1
while IFS=$'\t' read -r n s; do printf '%s\0%s\0' "$n" "$s"; done < "$here/ChainSame.mutants.txt" \
  | xargs -0 -n 2 -P "$jobs" bash -c 'one "$0" "$1"' | sort > "$tmp/result.txt"
cat "$tmp/result.txt"
echo "$(grep -c ' killed' "$tmp/result.txt") killed of $(wc -l < "$here/ChainSame.mutants.txt")"
! grep -qv ' killed' "$tmp/result.txt"
