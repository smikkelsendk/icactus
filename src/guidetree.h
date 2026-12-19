/* A guide tree from the sequences: Mash distances, neighbour joining, the
 * root at the midpoint (src/guidetree.c). */
#ifndef ICACTUS_GUIDETREE_H
#define ICACTUS_GUIDETREE_H

#include <stdbool.h>

#define GUIDETREE_K 21
#define GUIDETREE_K_FAR 15
#define GUIDETREE_FAR 0.25
#define GUIDETREE_SKETCH 10000

/* newick ("...;") of genomes names[i] in FASTA paths[i]; k 0: chosen
 * (GUIDETREE_K, or GUIDETREE_K_FAR for distant genomes); with verbose, the
 * distances on stderr */
char *guidetree_newick(char **names, char **paths, int n, int k, int s, bool verbose);
int guidetree_main(int argc, char *argv[]);

#endif
