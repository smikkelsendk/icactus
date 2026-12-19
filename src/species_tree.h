/*
 * Species trees for icactus: what Cactus does with sonLib's NXTree and
 * MultiCactusTree (newick in and out, naming of ancestors, distances,
 * branch scaling, spanning trees) and its outgroup choice (outgroup.py).
 */
#ifndef ICACTUS_SPECIES_TREE_H
#define ICACTUS_SPECIES_TREE_H

#include <stdbool.h>
#include <stdint.h>

typedef struct {
    char *name;
    int parent;        // -1 at the root
    int *children;
    int n_children;
    double length;     // branch to the parent (0 at the root, or as given)
    bool has_length;
} TreeNode;

typedef struct {
    TreeNode *nodes;   // node ids are indices; node 0 is the root
    int n;
} Tree;

Tree *tree_parse(const char *newick);  // aborts on a syntax error
Tree *tree_copy(const Tree *t);
void tree_free(Tree *t);

/* name unnamed internal nodes <prefix><k> in breadth-first order, k from 0,
 * zero-padded to the digits of the number of internal nodes, skipping
 * names in use (MultiCactusTree.nameUnlabeledInternalNodes) */
void tree_name_internal(Tree *t, const char *prefix);

int tree_find(const Tree *t, const char *name);       // -1 if missing
bool tree_is_leaf(const Tree *t, int node);
int tree_post_order(const Tree *t, int root, int *out); // returns count
int tree_bfs(const Tree *t, int root, int *out);
double tree_distance(const Tree *t, int a, int b);    // path length
bool tree_is_ancestor(const Tree *t, int anc, int node); // anc == node counts

/* newick like sonLib's NXNewick.writeString (lengths as Python's str(float)) */
char *tree_newick(const Tree *t);

/* the minimal tree connecting the given nodes (with root_node when all are
 * its children), with unary nodes not in the list removed
 * (MultiCactusTree.extractSpanningTree) */
Tree *tree_spanning(const Tree *t, const int *nodes, int n_nodes, int root_node);

/* add each node's height (longest path to a leaf below it) to its branch,
 * capped at max_div, for branches shorter than max_div
 * (get_ancestor_scaled_tree with upweight_ancestors) */
void tree_upweight_ancestors(Tree *t, double max_div);

/* outgroups of every internal node, by upstream's greedy choice
 * (GreedyOutgroup.greedy, called as compute_outgroups does for the
 * "greedyPreference" strategy). og[node] is a list of up to max_outgroups
 * node ids, n_og[node] its length. candidates: leaves that may be used in
 * the first (preferred) pass, or NULL for all leaves. */
typedef struct {
    double threshold;          // <outgroup threshold>, < 0 for none
    double ancestor_quality_fraction;
    int max_num_outgroups;
    double overlap_penalty;
    double clade_discount;
} OutgroupParams;

void tree_outgroups(const Tree *t, const OutgroupParams *p, const bool *candidates, int **og, int *n_og);

#endif
