#!/bin/bash
# Copy the upstream C sources icactus is built from into vendor/.
#
# Needs a Cactus checkout at cactus-upstream/ (tag v4.0.0, with the
# submodules sonLib pinchesAndCacti matchingAndOrdering cPecan abPOA paffy
# initialised) and minimap2 at minimap2-upstream/ (tag v2.30). Both are
# git-ignored. vendor/ is what gets built and patched; rerunning this script
# overwrites local patches, so keep them in tools/patches/ (applied at the end).
set -euo pipefail
cd "$(dirname "$0")/.."
C=cactus-upstream
S=$C/submodules
M=minimap2-upstream
V=vendor
rm -rf $V
mkdir -p $V

copy() { # copy <src dir> <dst dir> <files...>
    local src=$1 dst=$2; shift 2
    mkdir -p "$dst"
    for f in "$@"; do cp "$src/$f" "$dst/"; done
}
copydir() { # copy all .c/.h of a directory (not recursive)
    mkdir -p "$2"
    find "$1" -maxdepth 1 \( -name '*.c' -o -name '*.h' \) -exec cp {} "$2/" \;
}

# sonLib: everything but the key-value database back ends
copydir $S/sonLib/C/inc $V/sonLib/inc
copydir $S/sonLib/C/impl $V/sonLib/impl
rm -f $V/sonLib/impl/sonLibKVDatabase*.c $V/sonLib/impl/sonLibKVDatabasePrivate.h
# quicktree (neighbour joining, used by stPhylogeny)
mkdir -p $V/quicktree/src $V/quicktree/include $V/licenses
Q=$S/sonLib/externalTools/quicktree_1.1
for f in buildtree cluster distancemat options sequence tree util; do cp $Q/src/$f.c $V/quicktree/src/; done
cp $Q/include/*.h $V/quicktree/include/
cp $Q/README $V/licenses/quicktree-README.txt
# CuTest.h is included by the library headers (only the tests use it)
cp $S/sonLib/externalTools/cutest/CuTest.h $V/sonLib/inc/

for d in pinchesAndCacti matchingAndOrdering cPecan; do
    copydir $S/$d/inc $V/$d/inc
    copydir $S/$d/impl $V/$d/impl
done

copydir $S/abPOA/include $V/abPOA/include
copydir $S/abPOA/src $V/abPOA/src
copydir $S/paffy/inc $V/paffy/inc
copydir $S/paffy/impl $V/paffy/impl
cp $S/paffy/paffy_main.c $S/paffy/faffy_main.c $V/paffy/

for d in api setup caf bar reference hal pipeline; do
    copydir $C/$d/inc $V/cactus/$d/inc
    copydir $C/$d/impl $V/cactus/$d/impl
done
cp $C/pipeline/cactus_consolidated.c $V/cactus/pipeline/
cp $C/src/cactus/cactus_progressive_config.xml $V/cactus/
mkdir -p $V/cactus/preprocessor
cp $C/preprocessor/cactus_sanitizeFastaHeaders.c $V/cactus/preprocessor/
# replaced by src/cactus_params_parser.[ch] (no libxml2)
rm $V/cactus/api/impl/cactus_params_parser.c $V/cactus/api/inc/cactus_params_parser.h

# lastz (upstream's default mapper; Cactus's fork, with PAF output)
mkdir -p $V/lastz
for f in lastz infer_scores seeds pos_table quantum seed_search diag_hash chain gapped_extend tweener masking \
         segment edit_script identity_dist coverage_dist continuity_dist output gfa lav axt maf cigar sam \
         genpaf text_align align_diffs utilities dna_utilities sequences capsule; do
    cp $S/lastz/src/$f.c $V/lastz/
    [ -e $S/lastz/src/$f.h ] && cp $S/lastz/src/$f.h $V/lastz/
done
cp $S/lastz/src/version.mak $S/lastz/src/build_options.h $V/lastz/
cp $S/lastz/LICENSE $V/licenses/lastz.txt 2>/dev/null || { mkdir -p $V/licenses; cp $S/lastz/LICENSE $V/licenses/lastz.txt; }

mkdir -p $V/minimap2
cp $M/*.c $M/*.h $V/minimap2/
mkdir -p $V/minimap2/sse2neon && cp $M/sse2neon/emmintrin.h $V/minimap2/sse2neon/ # (arm64)

# licences
mkdir -p $V/licenses
cp $C/LICENSE.txt $V/licenses/cactus.txt
cp $S/pinchesAndCacti/LICENSE.txt $V/licenses/pinchesAndCacti.txt
cp $S/matchingAndOrdering/LICENSE.txt $V/licenses/matchingAndOrdering.txt
cp $S/cPecan/LICENSE $V/licenses/cPecan.txt
cp $S/abPOA/LICENSE $V/licenses/abPOA.txt
cp $M/LICENSE.txt $V/licenses/minimap2.txt
for f in $S/sonLib/LICENSE* $S/paffy/LICENSE*; do
    [ -e "$f" ] && cp "$f" $V/licenses/$(basename $(dirname "$f")).txt
done

{
    echo "cactus $(git -C $C describe --tags) $(git -C $C rev-parse HEAD)"
    for d in sonLib pinchesAndCacti matchingAndOrdering cPecan abPOA paffy lastz; do
        echo "$d $(git -C $S/$d rev-parse HEAD)"
    done
    echo "minimap2 $(git -C $M describe --tags) $(git -C $M rev-parse HEAD)"
} > $V/VERSIONS

if [ -d tools/patches ]; then
    for p in tools/patches/*.patch; do
        [ -e "$p" ] && patch -s -p1 -d $V < "$p"
    done
fi
echo "vendored into $V/"; cat $V/VERSIONS
