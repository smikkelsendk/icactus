/* Reading the Cactus config for the driver (icactus's counterpart of the
 * Python ConfigWrapper bits it needs). */
#ifndef ICACTUS_CONFIG_H
#define ICACTUS_CONFIG_H

#include "cactus_params_parser.h"
#include "seqfile.h"
#include "species_tree.h"

double config_default_branch_len(CactusParams *p);

/* outgroups of every node of sf->tree (compute_outgroups) */
void config_outgroups(CactusParams *p, const SeqFile *sf, int **og, int *n_og);

/* the tree the levels are aligned with: with <divergences
 * upweightAncestorDistances>, ancestors' branches lengthened by their height,
 * capped at <divergences five> (a new tree) */
Tree *config_scaled_tree(CactusParams *p, const Tree *t);

/* "one" ... "five" or "default": the divergence class of a distance */
const char *config_divergence_class(CactusParams *p, double distance);

/* an attribute, or def if missing */
const char *config_attr(CactusParams *p, const char *element, const char *attr, const char *def);

#endif
