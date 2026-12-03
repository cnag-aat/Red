#!/usr/bin/env bash
# Benchmark threaded Red against Red 2.0 and check that the output is identical.
#
#   bench/bench_threads.sh genome.fa outdir "1 2 4 8 16 32"
#
# Builds Red 2.0 (commit 8fce7b1) and the current checkout with $CXX (default
# g++, needs OpenMP), then
#   - runs Red 2.0 the way Red2Ensembl.py does (one file per sequence) with
#     the largest thread count,
#   - runs the current Red on the single FASTA file with each thread count,
#   - checks every run's .bed and .msk against the Red 2.0 run.
# Results: outdir/summary.tsv (threads, wall seconds, max RSS in KB).
# The genome may be gzipped; it is decompressed into outdir first.
#
# Note: Red 2.0 ignores -cor values >= the number of cores and then uses
# cores-1 threads, so give it fewer threads than the node has.
set -euo pipefail

fasta=$(readlink -f "$1")
out=$(mkdir -p "$2" && readlink -f "$2")
threads=${3:-"1 2 4 8 16"}
CXX=${CXX:-g++}
repo=$(cd "$(dirname "$0")/.." && pwd)
maxt=$(echo $threads | tr ' ' '\n' | sort -n | tail -1)

if ! command -v "$CXX" >/dev/null; then
	echo "compiler '$CXX' not found in PATH: load a GCC module (needs OpenMP) or set CXX" >&2
	exit 1
fi
echo "compiler: $(command -v "$CXX") ($("$CXX" --version | head -1))"
command -v python3 >/dev/null || { echo "python3 is needed to time the runs" >&2; exit 1; }

build() {  # build <commit|HEAD> <dest-binary>
	local w=$out/build_$1
	rm -rf "$w"
	git -C "$repo" worktree prune
	git -C "$repo" worktree add --force --detach "$w" "$1" >/dev/null
	(cd "$w/src_2.0" && make bin >/dev/null 2>&1; make CXX="$CXX" -j8 > "$out/build_$1.log" 2>&1) ||
		{ echo "build of $1 failed, see $out/build_$1.log" >&2; exit 1; }
	cp "$w/bin/Red" "$2"
	git -C "$repo" worktree remove --force "$w"
}
build 8fce7b1 "$out/Red.orig"
build HEAD "$out/Red.new"

# Red reads plain FASTA only: decompress a gzipped genome once
mkdir -p "$out/split" "$out/single"
if gzip -t "$fasta" 2>/dev/null; then
	gzip -dc "$fasta" > "$out/single/genome.fa"
else
	ln -sf "$fasta" "$out/single/genome.fa"
fi
fasta=$out/single/genome.fa

# one file per sequence for Red 2.0, as Red2Ensembl.py does
awk -v d="$out/split" '/^>/{if(f)close(f); f=d"/"substr($1,2)".fa"} {print > f}' "$fasta"
grep '^>' "$fasta" | cut -c2- | awk '{print $1}' > "$out/order.txt"

# measure <time-file> <command...>: wall seconds and peak RSS (KB) of the
# command. Python instead of GNU time, which compute nodes may not have.
measure() {
	python3 - "$@" <<'PY'
import resource, subprocess, sys, time
out, cmd = sys.argv[1], sys.argv[2:]
t0 = time.time()
rc = subprocess.call(cmd)
rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
if sys.platform == "darwin":
    rss //= 1024  # bytes on macOS, KB on Linux
with open(out, "w") as f:
    f.write("%.1f\t%d\n" % (time.time() - t0, rss))
sys.exit(rc)
PY
}

run() {  # run <tag> <binary> <threads> <genome>
	local o=$out/run_$1
	rm -rf "$o"; mkdir -p "$o/rpt" "$o/msk"
	measure "$o/time.txt" \
		"$2" -cor "$3" -gnm "$4" -rpt "$o/rpt" -msk "$o/msk" -frm 2 > "$o/log.txt"
	printf "%s\t%s\t%s\n" "$1" "$3" "$(cat "$o/time.txt")" | tee -a "$out/summary.tsv"
}

printf "run\tthreads\twall_s\tmaxrss_kb\n" > "$out/summary.tsv"
run orig_split_t$maxt "$out/Red.orig" "$maxt" "$out/split"
while read n; do f=$out/run_orig_split_t$maxt/rpt/$n.bed; [ -f "$f" ] && cat "$f"; done < "$out/order.txt" > "$out/ref.bed"
while read n; do f=$out/run_orig_split_t$maxt/msk/$n.msk; [ -f "$f" ] && cat "$f"; done < "$out/order.txt" > "$out/ref.msk"

status=0
for t in $threads; do
	run new_single_t$t "$out/Red.new" "$t" "$out/single/genome.fa"
	if cmp -s "$out/ref.bed" "$out/run_new_single_t$t/rpt/genome.bed" &&
	   cmp -s "$out/ref.msk" "$out/run_new_single_t$t/msk/genome.msk"; then
		echo "  t=$t: identical to Red 2.0"
	else
		echo "  t=$t: DIFFERS from Red 2.0"; status=1
	fi
done
exit $status
