/* Reading the Cactus config for the driver: see config.h. */
#include <stdlib.h>
#include <string.h>

#include "sonLib.h"
#include "config.h"

const char *config_attr(CactusParams *p, const char *element, const char *attr, const char *def) {
    XmlNode *n = xmlNode_child(p->root, element);
    const char *v = n ? xmlNode_attr(n, attr) : NULL;
    return v ? v : def;
}

static XmlNode *path2(CactusParams *p, const char *a, const char *b) {
    XmlNode *n = xmlNode_child(p->root, a);
    return n ? xmlNode_child(n, b) : NULL;
}

static double attr_f(XmlNode *n, const char *name, double def) {
    const char *v = n ? xmlNode_attr(n, name) : NULL;
    return v ? atof(v) : def;
}

static bool attr_b(XmlNode *n, const char *name, bool def) {
    const char *v = n ? xmlNode_attr(n, name) : NULL;
    if (v == NULL) return def;
    return strcmp(v, "1") == 0 || strcasecmp(v, "true") == 0;
}

double config_default_branch_len(CactusParams *p) {
    return attr_f(path2(p, "multi_cactus", "decomposition"), "default_branch_len", 1.0);
}

void config_outgroups(CactusParams *p, const SeqFile *sf, int **og, int *n_og) {
    XmlNode *o = path2(p, "multi_cactus", "outgroup");
    const char *strategy = o && xmlNode_attr(o, "strategy") ? xmlNode_attr(o, "strategy") : "greedyPreference";
    if (strcmp(strategy, "greedyPreference") != 0 && strcmp(strategy, "greedy") != 0 && strcmp(strategy, "none") != 0)
        st_errAbort("icactus: outgroup strategy %s is not supported yet", strategy);
    const Tree *t = sf->tree;
    for (int v = 0; v < t->n; v++) og[v] = NULL, n_og[v] = 0;
    if (strcmp(strategy, "none") == 0) return;
    const char *th = o ? xmlNode_attr(o, "threshold") : NULL;
    OutgroupParams op = {
        .threshold = th ? atof(th) : -1,
        .ancestor_quality_fraction = attr_f(o, "ancestor_quality_fraction", 0.75),
        .max_num_outgroups = (int)attr_f(o, "max_num_outgroups", 1),
        .overlap_penalty = attr_f(o, "overlap_penalty", 0),
        .clade_discount = attr_f(o, "clade_discount", 0),
    };
    bool *cand = NULL;
    if (strcmp(strategy, "greedyPreference") == 0) {
        cand = st_calloc(t->n, sizeof(bool));
        for (int i = 0; i < sf->n; i++) {
            int v = tree_find(t, sf->names[i]);
            if (v >= 0 && sf->preferred[i]) cand[v] = true;
        }
    }
    tree_outgroups(t, &op, cand, og, n_og);
    free(cand);
}

Tree *config_scaled_tree(CactusParams *p, const Tree *t) {
    Tree *s = tree_copy(t);
    XmlNode *d = path2(p, "constants", "divergences");
    if (attr_b(d, "upweightAncestorDistances", false)) tree_upweight_ancestors(s, attr_f(d, "five", 0.25));
    return s;
}

const char *config_divergence_class(CactusParams *p, double distance) {
    XmlNode *d = path2(p, "constants", "divergences");
    if (attr_b(d, "useDefault", false)) return "default";
    static const char *classes[] = { "one", "two", "three", "four", "five" };
    for (int i = 0; i < 5; i++)
        if (distance <= attr_f(d, classes[i], 0)) return classes[i];
    return "default";
}
