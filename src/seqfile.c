/* Cactus seqfiles: see seqfile.h. */
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sonLib.h"
#include "seqfile.h"
#include "guidetree.h"

static char *strip(char *s) {
    while (isspace((unsigned char)*s)) s++;
    char *e = s + strlen(s);
    while (e > s && isspace((unsigned char)e[-1])) *--e = '\0';
    return s;
}

SeqFile *seqfile_read_genomes(const char *path) {
    FILE *fh = fopen(path, "r");
    if (fh == NULL) st_errAbort("File not found: %s", path);
    SeqFile *sf = st_calloc(1, sizeof(SeqFile));
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, fh) > 0) {
        char *l = strip(line);
        if (!*l || *l == '#') continue;
        stList *toks = stString_split(l);
        int64_t nt = stList_length(toks);
        if (sf->tree == NULL && (nt == 1 || l[0] == '(')) {
            sf->tree = tree_parse(l);
        } else if (nt > 0 && strcmp(stList_get(toks, 0), "*") == 0) {
            fprintf(stderr, "Skipping line %s\n", l);
        } else if (l[0] != '(' && nt >= 2) {
            char *name = stList_get(toks, 0);
            bool pref = name[0] == '*';
            if (pref) name++;
            if (seqfile_path(sf, name) != NULL) st_errAbort("Duplicate name found: %s", name);
            stList *rest = stList_construct();
            for (int64_t i = 1; i < nt; i++) stList_append(rest, stList_get(toks, i));
            sf->names = st_realloc(sf->names, (sf->n + 1) * sizeof(char *));
            sf->paths = st_realloc(sf->paths, (sf->n + 1) * sizeof(char *));
            sf->preferred = st_realloc(sf->preferred, (sf->n + 1) * sizeof(bool));
            sf->names[sf->n] = stString_copy(name);
            sf->paths[sf->n] = stString_join2(" ", rest);
            sf->preferred[sf->n] = pref;
            sf->n++;
            stList_destruct(rest);
        } else if (nt > 0) {
            fprintf(stderr, "Skipping line %s\n", l);
        }
        stList_destruct(toks);
    }
    free(line);
    fclose(fh);
    return sf;
}

SeqFile *seqfile_read(const char *path, double default_branch_len) {
    SeqFile *sf = seqfile_read_genomes(path);
    if (sf->tree == NULL && sf->n >= 3) { // icactus: a guide tree from the sequences
        char *nw = guidetree_newick(sf->names, sf->paths, sf->n, 0, GUIDETREE_SKETCH, false);
        fprintf(stderr, "No tree in %s: a guide tree from the sequences (icactus guidetree): %s\n", path, nw);
        sf->tree = tree_parse(nw);
        free(nw);
    }
    if (sf->tree == NULL) { // star tree (upstream's, for want of a tree; here for one or two genomes)
        stList *parts = stList_construct3(0, free);
        for (int i = 0; i < sf->n; i++) stList_append(parts, stString_print("%s:%.17g", sf->names[i], default_branch_len));
        char *body = stString_join2(",", parts);
        char *nw = stString_print("(%s);", body);
        sf->tree = tree_parse(nw);
        free(nw), free(body);
        stList_destruct(parts);
    }
    // leaves without a sequence are removed (none inside the root is kept
    // either: there is no --root here), and missing lengths get the default
    Tree *t = sf->tree;
    int n_leaves = 0, n_missing = 0;
    for (int v = 0; v < t->n; v++) {
        if (!tree_is_leaf(t, v)) continue;
        n_leaves++;
        if (seqfile_path(sf, t->nodes[v].name) == NULL) {
            n_missing++;
            fprintf(stderr, "icactus: warning: no sequence path for leaf %s\n", t->nodes[v].name);
        }
    }
    for (int i = 0; i < sf->n; i++) // (upstream ignores them without a word)
        if (tree_find(t, sf->names[i]) < 0)
            fprintf(stderr, "icactus: warning: %s is not in the tree, so it is not aligned\n", sf->names[i]);
    if (n_leaves < 2) st_errAbort("At least two valid leaf genomes required in input tree");
    if (n_missing == n_leaves) st_errAbort("No sequence path specified for any leaves in the tree");
    if (n_missing > 0) st_errAbort("icactus: leaves without sequences are not supported yet");
    for (int v = 1; v < t->n; v++) {
        if (!t->nodes[v].has_length) {
            fprintf(stderr, "No branch length for %s: setting to %g\n", t->nodes[v].name, default_branch_len);
            t->nodes[v].length = default_branch_len;
            t->nodes[v].has_length = true;
        }
    }
    for (int v = 0; v < t->n; v++)
        for (int u = v + 1; u < t->n; u++)
            if (t->nodes[v].name[0] && strcmp(t->nodes[v].name, t->nodes[u].name) == 0)
                st_errAbort("icactus: the name %s is used twice in the tree", t->nodes[v].name);
    tree_name_internal(t, "Anc");
    return sf;
}

void seqfile_free(SeqFile *sf) {
    if (sf == NULL) return;
    for (int i = 0; i < sf->n; i++) free(sf->names[i]), free(sf->paths[i]);
    free(sf->names), free(sf->paths), free(sf->preferred);
    if (sf->tree) tree_free(sf->tree);
    free(sf);
}

const char *seqfile_path(const SeqFile *sf, const char *genome) {
    for (int i = 0; i < sf->n; i++)
        if (strcmp(sf->names[i], genome) == 0) return sf->paths[i];
    return NULL;
}
