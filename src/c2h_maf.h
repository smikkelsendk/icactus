/* Compose cactus_consolidated .c2h outputs into MAF (see c2h_maf.c). */
#ifndef ICACTUS_C2H_MAF_H
#define ICACTUS_C2H_MAF_H

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

typedef struct {
    char *c2h_path;    // cactus_consolidated --outputFile
    char *fasta_path;  // --outputHalFastaFile (headers "<genome>.<sequence>"), or NULL
    char **outgroups;  // genomes skipped in this level
    int64_t n_outgroups;
} C2hLevel;

/* a leaf genome, for XMFA: Mauve numbers genomes and joins each genome's
 * sequences, in the order of its FASTA */
typedef struct {
    const char *name;
    const char *fasta;   // to read the order of its sequences (NULL: by name)
    const char *display; // the file named in the XMFA
} C2hGenome;

typedef struct {
    bool include_ancestors; // ancestral genomes as rows (MAF)
    const char *only_top;   // only alignments whose highest sequence is in this genome
    FILE *maf;              // MAF output, or NULL
    int64_t max_gap;        // MAF: merge consecutive collinear blocks across at most this many
                            // unaligned bases per row (-1: gapless blocks)
    FILE *xmfa;             // Mauve XMFA output (leaf genomes, one row per genome), or NULL
    int64_t lcb_min_weight; // XMFA: its blocks are LCBs, collinear in every genome; LCBs of fewer
                            // aligned columns are dropped (Mauve's breakpoint elimination)
    int64_t *n_lcbs;        // if not NULL, set to the number of LCBs written
    FILE *backbone;         // Mauve backbone output (the LCBs' gapless pieces), or NULL
    const char *backbone_name; // named in the XMFA header
    const C2hGenome *genomes; // XMFA genome order; NULL: every leaf genome, by name
    int64_t n_genomes;
} C2hOutput;

void c2h_maf_write(C2hLevel *levels, int64_t n_levels, const C2hOutput *opt);

int c2h2maf_main(int argc, char *argv[]);

#endif
