#!/usr/bin/env bash
# fft-mutants.sh [JOBS]: FftSame.bend against planted mistakes. Each line of
# FftSame.mutants.txt is a number, a tab and a sed expression, one mistake
# in one line of Fft.bend; each goes on a copy of this repo, where
# FftSame.bend must fail (killed). A mistake that changes no line, does
# not check, or passes (SURVIVED) makes the exit code 1.
# Needs bend and clang on PATH and bend-collections beside this repo; the
# mistakes are independent, so they run JOBS at a time (default: the cores).
set -u
here=$(cd "$(dirname "$0")" && pwd); repo=$(dirname "$here"); jobs=${1:-$(nproc)}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
one() {
  n=$1; sedx=$2; m=$tmp/$n
  mkdir -p "$m/bend-libm/test"
  cp "$repo"/*.bend "$m/bend-libm/"; cp "$repo"/test/Fft*.bend "$m/bend-libm/test/"
  ln -s "$(dirname "$repo")/bend-collections" "$m/bend-collections"
  sed -i "$sedx" "$m/bend-libm/Fft.bend"
  ch=$(diff "$repo/Fft.bend" "$m/bend-libm/Fft.bend" | grep -c '^>')
  cd "$m/bend-libm/test" || exit 2
  if [ "$ch" != 1 ]; then echo "$n NOT ONE LINE ($ch)"; return; fi
  if ! bend ../Fft.bend --check-only > "$m/check.log" 2>&1; then echo "$n DOES NOT CHECK"; return; fi
  if ! bend FftSame.bend -o fft-same > "$m/build.log" 2>&1; then echo "$n DOES NOT BUILD"; return; fi
  if ./fft-same > "$m/run.log" 2>&1; then echo "$n SURVIVED"; else echo "$n killed: $(tail -1 "$m/run.log" | cut -c1-90)"; fi
}
export -f one; export tmp repo
export HOME=${HOME:-$tmp} BEND_NO_TELEMETRY=1
while IFS=$'\t' read -r n s; do printf '%s\0%s\0' "$n" "$s"; done < "$here/FftSame.mutants.txt" \
  | xargs -0 -n 2 -P "$jobs" bash -c 'one "$0" "$1"' | sort > "$tmp/result.txt"
cat "$tmp/result.txt"
echo "$(grep -c ' killed' "$tmp/result.txt") killed of $(wc -l < "$here/FftSame.mutants.txt")"
! grep -qv ' killed' "$tmp/result.txt"
