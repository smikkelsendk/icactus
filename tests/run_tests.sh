#!/bin/sh
# icactus's tests: make test (after make; the web build's test runs too if
# make web has been run and node is installed).
#
# Aligns two small datasets and checks that
#  - every MAF row's bases are its genome's (tools/maf_check.py),
#  - the XMFA's LCBs are consistent with the genomes (tools/xmfa_check.py),
#  - the output is the same, byte for byte, as when these tests were made
#    (tests/expected/*.md5): icactus is deterministic for a given thread count,
#  - the web build gives the native build's MAF.
set -eu
cd "$(dirname "$0")/.."
ICACTUS=${ICACTUS:-build/icactus}
OUT=tests/out
rm -rf "$OUT"
mkdir -p "$OUT"
fail=0
ok() { echo "  ok: $*"; }
bad() { echo "  FAILED: $*"; fail=1; }

# a genome directory for maf_check.py: GENOME.fa for each "name path" line
genome_dir() {
	mkdir -p "$2"
	grep -v '^(' "$1" | while read -r name path; do
		[ -n "$name" ] && ln -sf "$PWD/$path" "$2/$name.fa"
	done
}

run() { # NAME SEQFILE: align, check, compare with the expected output
	name=$1 seqfile=$2
	echo "$name:"
	t0=$(date +%s.%N)
	if ! "$ICACTUS" align -t 4 --xmfa "$OUT/$name.xmfa" "$seqfile" "$OUT/$name.maf" > "$OUT/$name.log" 2>&1; then
		bad "icactus align failed (see $OUT/$name.log)"
		return
	fi
	ok "aligned in $(echo "$(date +%s.%N) - $t0" | bc | xargs printf '%.1f') s"
	genome_dir "$seqfile" "$OUT/$name.genomes"
	if python3 -I tools/maf_check.py "$OUT/$name.maf" "$OUT/$name.genomes" > "$OUT/$name.mafcheck" 2>&1; then
		ok "MAF matches the genomes"
	else
		bad "maf_check: $(tail -3 "$OUT/$name.mafcheck")"
	fi
	if python3 -I tools/xmfa_check.py "$OUT/$name.xmfa" > "$OUT/$name.xmfacheck" 2>&1; then
		ok "XMFA: $(head -1 "$OUT/$name.xmfacheck")"
	else
		bad "xmfa_check: $(tail -3 "$OUT/$name.xmfacheck")"
	fi
	for f in maf xmfa; do
		got=$(md5sum < "$OUT/$name.$f" | cut -d' ' -f1)
		want=$(cat "tests/expected/$name.$f.md5" 2>/dev/null || echo none)
		if [ "$got" = "$want" ]; then ok "$f as expected"; else bad "$f differs from tests/expected/$name.$f.md5"; fi
	done
}

# the web page's example, without a tree (so with a guide tree)
printf 'strainA web/examples/strainA.fa\nstrainB web/examples/strainB.fa\nstrainC web/examples/strainC.fa\nstrainD web/examples/strainD.fa\n' > "$OUT/example.txt"
run example "$OUT/example.txt"
# five simulated mammal chromosome pieces (Cactus's own test data)
run evolverMammals tests/data/evolverMammals.txt

if [ -f web/icactus.js ] && command -v node > /dev/null; then
	echo "web build:"
	if node tests/web_run.mjs "$OUT/example.txt" "$OUT/web" -t 4 > "$OUT/web.log" 2>&1; then
		if cmp -s "$OUT/web/out.maf" "$OUT/example.maf"; then ok "same MAF as the native build"; else bad "the web build's MAF differs from the native one"; fi
	else
		bad "node tests/web_run.mjs failed (see $OUT/web.log)"
	fi
else
	echo "web build: skipped (make web, and node, to run it)"
fi

[ $fail = 0 ] && echo "All tests passed." || echo "Some tests FAILED."
exit $fail
