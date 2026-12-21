#!/bin/sh
# icactus's tests: make test (after make; the web build's test runs too if
# make web has been run and node is installed).
#
# Aligns two small datasets and checks that
#  - every MAF row's bases are its genome's (tools/maf_check.py),
#  - the XMFA's LCBs are consistent with the genomes (tools/xmfa_check.py),
#  - the output is the same, byte for byte, as when these tests were made
#    (tests/expected/*.md5): icactus is deterministic for a given thread count,
#    on every platform; builds with lastz (not Windows) also check it, as
#    the mapper of distant genomes (evolverMammals-lastz),
#  - the web build gives the native build's MAF.
set -eu
cd "$(dirname "$0")/.."
ICACTUS=${ICACTUS:-build/icactus}
OUT=tests/out
rm -rf "$OUT"
mkdir -p "$OUT"
fail=0
EXPECTED=tests/expected
ok() { echo "  ok: $*"; }
# (portable: macOS has BSD tools, Windows MSYS2's)
md5() { if command -v md5sum > /dev/null; then md5sum | cut -d' ' -f1; else md5 -q; fi; }
now() { python3 -c 'import time; print(time.time())'; }
crlf() { awk '{ printf "%s\r\n", $0 }' "$1"; }
bad() { echo "  FAILED: $*"; fail=1; }

# a genome directory for maf_check.py: GENOME.fa for each "name path" line
genome_dir() {
	mkdir -p "$2"
	grep -v '^(' "$1" | while read -r name path; do
		[ -n "$name" ] && ln -sf "$PWD/$path" "$2/$name.fa"
	done
}

run() { # NAME SEQFILE [OPTION...]: align, check, compare with the expected output
	name=$1 seqfile=$2
	shift 2
	echo "$name:"
	t0=$(now)
	if ! "$ICACTUS" align -t 4 "$@" --xmfa "$OUT/$name.xmfa" "$seqfile" "$OUT/$name.maf" > "$OUT/$name.log" 2>&1; then
		bad "icactus align failed (see $OUT/$name.log)"
		return
	fi
	ok "aligned in $(python3 -c "print('%.1f' % ($(now) - $t0))") s"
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
		got=$(md5 < "$OUT/$name.$f")
		want=$(cat "$EXPECTED/$name.$f.md5" 2>/dev/null || echo none)
		if [ "$got" = "$want" ]; then ok "$f as expected"; else bad "$f differs from $EXPECTED/$name.$f.md5"; fi
	done
}

# the web page's example, without a tree (so with a guide tree)
printf 'strainA web/examples/strainA.fa\nstrainB web/examples/strainB.fa\nstrainC web/examples/strainC.fa\nstrainD web/examples/strainD.fa\n' > "$OUT/example.txt"
run example "$OUT/example.txt"
# five simulated mammal chromosome pieces (Cactus's own test data)
run evolverMammals tests/data/evolverMammals.txt
if "$ICACTUS" --help 2>&1 | grep -q '^  lastz '; then
	run evolverMammals-lastz tests/data/evolverMammals.txt --set blast.autoFarMapper=lastz
else
	echo "(a build without lastz: evolverMammals-lastz not run)"
fi

# inputs that once failed or went wrong
echo "inputs:"
I=$OUT/inputs
mkdir -p "$I"
three() { printf 'strainA %s\nstrainB %s\nstrainC %s\n' "$1" "$2" "$3"; }
three web/examples/strainA.fa web/examples/strainB.fa web/examples/strainC.fa > "$I/plain.txt"
"$ICACTUS" align -t 4 "$I/plain.txt" "$I/plain.maf" > "$I/plain.log" 2>&1 || bad "three genomes failed (see $I/plain.log)"
same_maf() { grep -v '^#' "$1" | cmp -s - "$2.nohead" ; }
grep -v '^#' "$I/plain.maf" > "$I/plain.maf.nohead"
for g in A B C; do
	gzip -c web/examples/strain$g.fa > "$I/$g.fa.gz"
	crlf web/examples/strain$g.fa > "$I/$g.crlf.fa"
done
three "$I/A.fa.gz" "$I/B.fa.gz" "$I/C.fa.gz" > "$I/gz.txt"
three "$I/A.crlf.fa" "$I/B.crlf.fa" "$I/C.crlf.fa" > "$I/crlf.txt"
for kind in gz crlf; do
	if "$ICACTUS" align -t 4 "$I/$kind.txt" "$I/$kind.maf" > "$I/$kind.log" 2>&1 && same_maf "$I/$kind.maf" "$I/plain.maf"; then
		ok "$kind genomes: the same MAF as plain ones"
	else
		bad "$kind genomes (see $I/$kind.log)"
	fi
done
# identical genomes: a guide tree with all of them
three web/examples/strainA.fa web/examples/strainA.fa web/examples/strainA.fa > "$I/same.txt"
if "$ICACTUS" align -t 4 "$I/same.txt" "$I/same.maf" > "$I/same.log" 2>&1; then
	ok "identical genomes"
else
	bad "identical genomes (see $I/same.log)"
fi
# a genome not in the tree: a warning
{ echo '(strainA:0.1,strainB:0.1);'; cat "$I/plain.txt"; } > "$I/extra.txt"
if "$ICACTUS" align -t 4 "$I/extra.txt" "$I/extra.maf" > "$I/extra.log" 2>&1 && grep -q 'strainC is not in the tree' "$I/extra.log"; then
	ok "a genome not in the tree: warned"
else
	bad "a genome not in the tree (see $I/extra.log)"
fi
# a FASTA that is not one: its error on the screen
printf 'not a fasta\n' > "$I/bad.fa"
three "$I/bad.fa" web/examples/strainB.fa web/examples/strainC.fa > "$I/bad.txt"
if "$ICACTUS" align -t 4 "$I/bad.txt" "$I/bad.maf" > "$I/bad.log" 2>&1; then
	bad "a file that is not FASTA was accepted"
elif grep -q 'No fasta sequences found' "$I/bad.log"; then
	ok "not FASTA: the reason is shown"
else
	bad "not FASTA: no reason shown (see $I/bad.log)"
fi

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
