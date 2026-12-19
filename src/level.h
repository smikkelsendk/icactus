/* One level of the progressive alignment: an ancestor, its children
 * (ingroups) and its outgroups. */
#ifndef ICACTUS_LEVEL_H
#define ICACTUS_LEVEL_H

#include "species_tree.h"

/* the tree of a level (get_spanning_subtree): the part of t that spans
 * the ancestor's children and outgroups, unary nodes removed */
Tree *level_spanning_tree(const Tree *t, int ancestor, const int *outgroups, int n_outgroups);

#endif
