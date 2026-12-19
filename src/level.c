/* One level of the progressive alignment: see level.h. */
#include <stdlib.h>

#include "sonLib.h"
#include "level.h"

Tree *level_spanning_tree(const Tree *t, int ancestor, const int *outgroups, int n_outgroups) {
    const TreeNode *a = &t->nodes[ancestor];
    int *nodes = st_malloc((a->n_children + n_outgroups + 1) * sizeof(int));
    int n = 0;
    for (int i = 0; i < n_outgroups; i++) nodes[n++] = outgroups[i];
    for (int i = 0; i < a->n_children; i++) nodes[n++] = a->children[i];
    Tree *s = tree_spanning(t, nodes, n, ancestor);
    free(nodes);
    return s;
}
