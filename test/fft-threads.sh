#!/usr/bin/env bash
# fft-threads.sh BIN "DEPTHS" ["THREADS"]: BIN (test/FftLoop.bend built by
# bendbis) at each depth: microseconds a transform of 2^DEPTH cells, in one
# array on one thread (mode 2), then as Fft chooses by the size (mode 1) at
# each thread count, with the cpu time over the wall time; the least wall
# of 5 runs of 2^(23 - DEPTH) transforms each.
bin=$1; ths=${3:-1 2 4 8 16}
TIMEFORMAT='%3R %3U %3S'
run() { # MODE THREADS: "wall-us cpu/wall"
  for r in 1 2 3 4 5; do { time "$bin" "$d" "$k" "$1" +RTS --threads "$2" > /dev/null 2>&1; } 2>&1; done \
    | sort -n | head -1 | awk -v k="$k" '{printf "%.1f x%.1f", $1 * 1e6 / k, ($2 + $3) / ($1 > 0 ? $1 : 1)}'
}
for d in $2; do
  k=$(( 1 << (23 - d) ))
  line="2^$d cells: one array, 1 thread: $(run 2 1) |"
  for t in $ths; do line="$line t$t $(run 1 "$t") |"; done
  echo "$line"
done
