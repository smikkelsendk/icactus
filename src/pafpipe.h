/* The chaining pipeline of a level, in memory (see pafpipe.c). */
#ifndef ICACTUS_PAFPIPE_H
#define ICACTUS_PAFPIPE_H

#include <stdbool.h>
#include <stdint.h>
#include "sonLib.h"

typedef struct {
    int64_t max_gap_length;   // <blast chainMaxGapLength>
    int64_t chain_gap_open;   // chainGapOpen
    int64_t chain_gap_extend; // chainGapExtend
    float trim_fraction;      // chainTrimFraction
    float trim_identity;      // pafTrimIdentity
    int64_t min_chain_score;  // minPrimaryChainScore
} PafChainParams;

/* chain, tile, trim and filter the alignments of the files (and their
 * inverses, if include_inverted), as upstream's chain_alignments; the
 * primary alignments go to out_path */
void paf_chain_pipeline(stList *input_files, bool include_inverted, const PafChainParams *p, const char *out_path);

/* minimap2's alignments (minimap2 -c target_fa query_fa), made fit for the
 * pipeline: each is cut at its indels longer than max_gap (asm presets
 * bridge rearranged stretches of up to 100 kb, which outgroup trimming,
 * keeping only aligned bases and their flanks, cannot follow; chaining joins
 * the pieces again); each is rescored as lastz scores in Cactus (HOXD70),
 * since Cactus's chain and filter thresholds are on that scale; and the
 * inversion type tp:A:i becomes paffy's tp:A:I. out_path may be in_path;
 * n_split (if not NULL) counts the cuts. */
void paf_fit_minimap2(const char *in_path, const char *out_path, const char *target_fa, const char *query_fa,
                      int64_t max_gap, int64_t *n_split);

#endif
