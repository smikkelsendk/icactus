/* Cactus seqfiles: a newick tree line, then "<genome> <path>" lines
 * ("*<genome>": preferred outgroup). As upstream's SeqFile. */
#ifndef ICACTUS_SEQFILE_H
#define ICACTUS_SEQFILE_H

#include "species_tree.h"

typedef struct {
    Tree *tree;       // named (ancestors "Anc<k>"), missing lengths filled in
    char **names;     // genomes with a path, in file order
    char **paths;
    bool *preferred;  // '*' marks, parallel to names
    int n;
} SeqFile;

/* default_branch_len: used for missing branch lengths and for the star tree
 * of one or two genomes when the file has no tree; three or more get a
 * guide tree from their sequences (src/guidetree.c) */
SeqFile *seqfile_read(const char *path, double default_branch_len);
/* the genomes only: the tree as in the file, NULL if none, not named */
SeqFile *seqfile_read_genomes(const char *path);
void seqfile_free(SeqFile *sf);
const char *seqfile_path(const SeqFile *sf, const char *genome); // NULL if none

#endif
