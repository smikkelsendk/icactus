/*
 * icactus outgroups SEQFILE [CONFIG]: the scaled tree and every ancestor's
 * outgroups, in the format of tools/ref_outgroups.py (for testing the port
 * of upstream's outgroup choice).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sonLib.h"
#include "cactus_params_parser.h"
#include "seqfile.h"
#include "species_tree.h"
#include "config.h"
#include "level.h"

int outgroups_main(int argc, char *argv[]) {
    if (argc < 2) {
        fprintf(stderr, "Usage: icactus outgroups SEQFILE [CONFIG]\n");
        return 1;
    }
    CactusParams *params = argc > 2 ? cactusParams_load(argv[2]) : cactusParams_load_default();
    if (params == NULL) return 1;
    SeqFile *sf = seqfile_read(argv[1], config_default_branch_len(params));
    Tree *t = sf->tree;
    int **og = st_calloc(t->n, sizeof(int *));
    int *n_og = st_calloc(t->n, sizeof(int));
    config_outgroups(params, sf, og, n_og);
    Tree *scaled = config_scaled_tree(params, t);
    char *nw = tree_newick(scaled);
    printf("tree: %s\n", nw);
    free(nw);
    int *post = st_malloc(t->n * sizeof(int));
    int n = tree_post_order(t, 0, post);
    for (int i = 0; i < n; i++) {
        int v = post[i];
        if (tree_is_leaf(t, v)) continue;
        printf("%s", t->nodes[v].name);
        for (int k = 0; k < n_og[v]; k++) printf(" %s", t->nodes[og[v][k]].name);
        printf("\n");
    }
    for (int i = 0; i < n; i++) { // the tree each level is aligned with
        int v = post[i];
        if (tree_is_leaf(t, v)) continue;
        Tree *span = level_spanning_tree(scaled, v, og[v], n_og[v]);
        char *s = tree_newick(span);
        printf("span %s: %s\n", t->nodes[v].name, s);
        free(s);
        tree_free(span);
    }
    free(post);
    for (int v = 0; v < t->n; v++) free(og[v]);
    free(og), free(n_og);
    tree_free(scaled);
    seqfile_free(sf);
    cactusParams_destruct(params);
    return 0;
}
