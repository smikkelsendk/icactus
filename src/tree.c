/*
 * Species trees: see tree.h.
 *
 * Node ids are assigned in preorder, as sonLib's NXNewick parser does, and
 * children keep their newick order. That is also the order NetworkX
 * iterates nodes and edges in upstream, which the outgroup choice depends on
 * where distances tie; the port below reproduces those orders.
 */
#include <assert.h>
#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sonLib.h"
#include "species_tree.h"

/* ------------------------------------------------------------------ */
/* basics                                                              */

static int add_node(Tree *t, const char *name, int parent, double length, bool has_length) {
    t->nodes = st_realloc(t->nodes, (t->n + 1) * sizeof(TreeNode));
    TreeNode *n = &t->nodes[t->n];
    memset(n, 0, sizeof(*n));
    n->name = stString_copy(name ? name : "");
    n->parent = parent;
    n->length = length;
    n->has_length = has_length;
    if (parent >= 0) {
        TreeNode *p = &t->nodes[parent];
        p->children = st_realloc(p->children, (p->n_children + 1) * sizeof(int));
        p->children[p->n_children++] = t->n;
    }
    return t->n++;
}

void tree_free(Tree *t) {
    if (t == NULL) return;
    for (int i = 0; i < t->n; i++) {
        free(t->nodes[i].name);
        free(t->nodes[i].children);
    }
    free(t->nodes);
    free(t);
}

Tree *tree_copy(const Tree *t) {
    Tree *c = st_calloc(1, sizeof(Tree));
    c->n = t->n;
    c->nodes = st_malloc(t->n * sizeof(TreeNode));
    for (int i = 0; i < t->n; i++) {
        c->nodes[i] = t->nodes[i];
        c->nodes[i].name = stString_copy(t->nodes[i].name);
        c->nodes[i].children = st_malloc((t->nodes[i].n_children + 1) * sizeof(int));
        if (t->nodes[i].n_children > 0) // (leaves have no children array)
            memcpy(c->nodes[i].children, t->nodes[i].children, t->nodes[i].n_children * sizeof(int));
    }
    return c;
}

int tree_find(const Tree *t, const char *name) {
    for (int i = 0; i < t->n; i++)
        if (strcmp(t->nodes[i].name, name) == 0) return i;
    return -1;
}

bool tree_is_leaf(const Tree *t, int node) { return t->nodes[node].n_children == 0; }

static void post_rec(const Tree *t, int node, int *out, int *k) {
    for (int i = 0; i < t->nodes[node].n_children; i++) post_rec(t, t->nodes[node].children[i], out, k);
    out[(*k)++] = node;
}

int tree_post_order(const Tree *t, int root, int *out) {
    int k = 0;
    post_rec(t, root, out, &k);
    return k;
}

int tree_bfs(const Tree *t, int root, int *out) {
    int head = 0, tail = 0;
    out[tail++] = root;
    while (head < tail) {
        int v = out[head++];
        for (int i = 0; i < t->nodes[v].n_children; i++) out[tail++] = t->nodes[v].children[i];
    }
    return tail;
}

bool tree_is_ancestor(const Tree *t, int anc, int node) {
    for (int v = node; v >= 0; v = t->nodes[v].parent)
        if (v == anc) return true;
    return false;
}

static int depth(const Tree *t, int v) {
    int d = 0;
    while (t->nodes[v].parent >= 0) v = t->nodes[v].parent, d++;
    return d;
}

static int lca(const Tree *t, int a, int b) {
    int da = depth(t, a), db = depth(t, b);
    while (da > db) a = t->nodes[a].parent, da--;
    while (db > da) b = t->nodes[b].parent, db--;
    while (a != b) a = t->nodes[a].parent, b = t->nodes[b].parent;
    return a;
}

double tree_distance(const Tree *t, int a, int b) {
    int c = lca(t, a, b);
    double d = 0;
    for (int v = a; v != c; v = t->nodes[v].parent) d += t->nodes[v].length;
    for (int v = b; v != c; v = t->nodes[v].parent) d += t->nodes[v].length;
    return d;
}

/* ------------------------------------------------------------------ */
/* newick                                                              */

typedef struct {
    const char *s;
    size_t i;
} Reader;

static void skip_ws(Reader *r) {
    while (isspace((unsigned char)r->s[r->i])) r->i++;
}

static char *read_label(Reader *r) {
    skip_ws(r);
    stList *chars = stList_construct3(0, free);
    char buf[2] = { 0, 0 };
    if (r->s[r->i] == '"' || r->s[r->i] == '\'') {
        char q = r->s[r->i++];
        while (r->s[r->i] && r->s[r->i] != q) buf[0] = r->s[r->i++], stList_append(chars, stString_copy(buf));
        if (r->s[r->i] == q) r->i++;
    } else {
        while (r->s[r->i] && !strchr("(),:;", r->s[r->i]) && !isspace((unsigned char)r->s[r->i]))
            buf[0] = r->s[r->i++], stList_append(chars, stString_copy(buf));
    }
    char *label = stString_join2("", chars);
    stList_destruct(chars);
    return label;
}

static int parse_node(Tree *t, Reader *r, int parent) {
    skip_ws(r);
    // the node is created before its children (preorder ids), so read the
    // children first into a temporary tree position: remember where they go
    int self = add_node(t, "", parent, 0, false);
    if (r->s[r->i] == '(') {
        r->i++;
        for (;;) {
            parse_node(t, r, self);
            skip_ws(r);
            if (r->s[r->i] == ',') { r->i++; continue; }
            if (r->s[r->i] == ')') { r->i++; break; }
            st_errAbort("newick: expected ',' or ')' at position %zu", r->i);
        }
    }
    char *name = read_label(r);
    free(t->nodes[self].name);
    t->nodes[self].name = name;
    skip_ws(r);
    if (r->s[r->i] == ':') {
        r->i++;
        skip_ws(r);
        char *end;
        t->nodes[self].length = strtod(r->s + r->i, &end);
        if (end == r->s + r->i) st_errAbort("newick: bad branch length at position %zu", r->i);
        t->nodes[self].has_length = true;
        r->i = end - r->s;
    }
    return self;
}

Tree *tree_parse(const char *newick) {
    Tree *t = st_calloc(1, sizeof(Tree));
    Reader r = { newick, 0 };
    parse_node(t, &r, -1);
    skip_ws(&r);
    if (r.s[r.i] != ';') st_errAbort("newick: expected ';' at position %zu", r.i);
    return t;
}

void tree_name_internal(Tree *t, const char *prefix) {
    int *order = st_malloc(t->n * sizeof(int));
    int n = tree_bfs(t, 0, order);
    int n_internal = 0;
    for (int i = 0; i < n; i++) n_internal += !tree_is_leaf(t, order[i]);
    int width = n_internal > 0 ? (int)log10(n_internal) + 1 : 0;
    int count = 0;
    for (int i = 0; i < n; i++) {
        TreeNode *v = &t->nodes[order[i]];
        if (tree_is_leaf(t, order[i]) || v->name[0]) continue;
        for (;;) {
            char *name = stString_print("%s%0*d", prefix, width, count++);
            if (tree_find(t, name) < 0) {
                free(v->name);
                v->name = name;
                break;
            }
            free(name);
        }
    }
    free(order);
}

/* Python's str(float): the shortest repr that reads back the same, with ".0"
 * for whole numbers and exponent form outside [1e-4, 1e16) */
static char *py_float(double x) {
    char buf[64];
    for (int p = 1; p <= 17; p++) {
        snprintf(buf, sizeof(buf), "%.*g", p, x);
        if (strtod(buf, NULL) == x) break;
    }
    // %g uses exponent form below 1e-4 and at or above 10^p; Python's repr
    // switches at 1e16. Rewrite the mantissa/exponent the Python way.
    char *e = strchr(buf, 'e');
    if (e != NULL) {
        int exp = atoi(e + 1);
        if (exp >= -5 && exp < 16) { // Python prints these positionally
            char digits[32];
            int nd = 0, neg = buf[0] == '-';
            for (char *c = buf + neg; c < e; c++)
                if (isdigit((unsigned char)*c)) digits[nd++] = *c;
            digits[nd] = '\0';
            char out[64];
            int k = 0;
            if (neg) out[k++] = '-';
            int point = exp + 1; // digits before the decimal point
            if (point <= 0) {
                out[k++] = '0', out[k++] = '.';
                for (int i = 0; i < -point; i++) out[k++] = '0';
                for (int i = 0; i < nd; i++) out[k++] = digits[i];
            } else {
                for (int i = 0; i < point; i++) out[k++] = i < nd ? digits[i] : '0';
                out[k++] = '.';
                if (nd > point) for (int i = point; i < nd; i++) out[k++] = digits[i];
                else out[k++] = '0';
            }
            out[k] = '\0';
            return stString_copy(out);
        }
        // Python writes e-05 as e-05 and e+16 as e+16: same as C
        return stString_copy(buf);
    }
    if (!strchr(buf, '.') && !strchr(buf, 'n') && !strchr(buf, 'i')) strcat(buf, ".0");
    return stString_copy(buf);
}

static void write_node(const Tree *t, int v, stList *out) {
    const TreeNode *n = &t->nodes[v];
    if (n->n_children > 0) {
        stList_append(out, stString_copy("("));
        for (int i = 0; i < n->n_children; i++) {
            if (i) stList_append(out, stString_copy(","));
            write_node(t, n->children[i], out);
        }
        stList_append(out, stString_copy(")"));
    }
    stList_append(out, stString_copy(n->name));
    if (n->parent >= 0 && n->has_length) {
        char *f = py_float(n->length);
        stList_append(out, stString_print(":%s", f));
        free(f);
    }
}

char *tree_newick(const Tree *t) {
    stList *out = stList_construct3(0, free);
    write_node(t, 0, out);
    stList_append(out, stString_copy(";"));
    char *s = stString_join2("", out);
    stList_destruct(out);
    return s;
}

/* ------------------------------------------------------------------ */
/* scaling and spanning trees                                          */

void tree_upweight_ancestors(Tree *t, double max_div) {
    // height: longest path from a node down to a leaf (get_node_heights)
    double *height = st_calloc(t->n, sizeof(double));
    int *post = st_malloc(t->n * sizeof(int));
    int n = tree_post_order(t, 0, post);
    for (int i = 0; i < n; i++) {
        TreeNode *v = &t->nodes[post[i]];
        for (int c = 0; c < v->n_children; c++) {
            TreeNode *ch = &t->nodes[v->children[c]];
            double h = height[v->children[c]] + ch->length;
            if (h > height[post[i]]) height[post[i]] = h;
        }
    }
    int *bfs = st_malloc(t->n * sizeof(int));
    tree_bfs(t, 0, bfs);
    for (int i = 0; i < n; i++) {
        TreeNode *v = &t->nodes[bfs[i]];
        if (v->parent < 0 || tree_is_leaf(t, bfs[i])) continue; // leaves have height 0
        if (v->length < max_div) {
            double l = v->length + height[bfs[i]];
            v->length = l < max_div ? l : max_div;
        }
    }
    free(height);
    free(post);
    free(bfs);
}

Tree *tree_spanning(const Tree *t, const int *nodes, int n_nodes, int root_node) {
    bool *keep = st_calloc(t->n, sizeof(bool));
    bool *listed = st_calloc(t->n, sizeof(bool));
    for (int i = 0; i < n_nodes; i++) listed[nodes[i]] = true;
    bool star = root_node >= 0;
    for (int i = 0; i < n_nodes && star; i++) star = t->nodes[nodes[i]].parent == root_node;
    if (star) {
        for (int i = 0; i < n_nodes; i++) keep[nodes[i]] = true;
        keep[root_node] = true;
    } else { // union of the paths from the first node to the others
        for (int i = 1; i < n_nodes; i++) {
            int c = lca(t, nodes[0], nodes[i]);
            for (int v = nodes[0]; v != c; v = t->nodes[v].parent) keep[v] = true;
            for (int v = nodes[i]; v != c; v = t->nodes[v].parent) keep[v] = true;
            keep[c] = true;
        }
    }
    // kept parent of each kept node, with summed branch lengths
    int top = -1;
    Tree *s = st_calloc(1, sizeof(Tree));
    int *new_id = st_malloc(t->n * sizeof(int));
    for (int i = 0; i < t->n; i++) new_id[i] = -1;
    // build in preorder of t; drop unary kept nodes that are not listed
    // (their two edges merge). Root: the kept node with no kept parent.
    for (int i = 0; i < t->n; i++) {
        if (!keep[i]) continue;
        int p = t->nodes[i].parent;
        while (p >= 0 && !keep[p]) p = t->nodes[p].parent;
        if (p < 0 || !keep[p]) { top = i; break; }
    }
    assert(top >= 0);
    // count kept children
    int *kept_children = st_calloc(t->n, sizeof(int));
    for (int i = 0; i < t->n; i++) {
        if (!keep[i] || i == top) continue;
        int p = t->nodes[i].parent;
        while (!keep[p]) p = t->nodes[p].parent;
        kept_children[p]++;
    }
    // preorder walk of t restricted to kept nodes
    int *stack = st_malloc(t->n * sizeof(int));
    double *acc = st_malloc(t->n * sizeof(double));
    int *parent_new = st_malloc(t->n * sizeof(int));
    int sp = 0;
    stack[sp] = top, acc[sp] = 0, parent_new[sp] = -1, sp++;
    while (sp > 0) {
        sp--;
        int v = stack[sp];
        double len = acc[sp];
        int pn = parent_new[sp];
        bool unary_drop = keep[v] && v != top && kept_children[v] == 1 && !listed[v];
        int me = pn;
        if (keep[v] && !unary_drop) {
            me = add_node(s, t->nodes[v].name, pn, len, pn >= 0);
            new_id[v] = me;
        }
        // push children in reverse so they come out in order
        for (int c = t->nodes[v].n_children - 1; c >= 0; c--) {
            int ch = t->nodes[v].children[c];
            if (!keep[ch]) continue;
            stack[sp] = ch;
            acc[sp] = t->nodes[ch].length + (unary_drop ? len : 0);
            parent_new[sp] = me;
            sp++;
        }
    }
    free(stack);
    free(acc);
    free(parent_new);
    free(kept_children);
    free(new_id);
    free(keep);
    free(listed);
    return s;
}

/* ------------------------------------------------------------------ */
/* outgroups: port of GreedyOutgroup (outgroup.py)                     */

typedef struct {
    int n;
    int **adj;      // undirected adjacency, NetworkX order
    int *n_adj;
    double **w;     // weights, parallel to adj
    int **succ;     // directed successors (children, then outgroup edges)
    double **succ_w;
    int *n_succ;
} Graph;

static void graph_free(Graph *g) {
    for (int i = 0; i < g->n; i++) free(g->adj[i]), free(g->w[i]), free(g->succ[i]), free(g->succ_w[i]);
    free(g->adj), free(g->w), free(g->n_adj), free(g->succ), free(g->succ_w), free(g->n_succ);
}

static void push_int(int **a, double **w, int *n, int v, double weight) {
    *a = st_realloc(*a, (*n + 1) * sizeof(int));
    *w = st_realloc(*w, (*n + 1) * sizeof(double));
    (*a)[*n] = v;
    (*w)[*n] = weight;
    (*n)++;
}

/* NX.Graph(dag): nodes in order; edges enumerated by source node then
 * successor order, each appended to both ends' adjacency (once) */
static void build_undirected(Graph *g) {
    for (int i = 0; i < g->n; i++) {
        free(g->adj[i]);
        free(g->w[i]);
        g->adj[i] = NULL, g->w[i] = NULL, g->n_adj[i] = 0;
    }
    for (int u = 0; u < g->n; u++) {
        for (int k = 0; k < g->n_succ[u]; k++) {
            int v = g->succ[u][k];
            double wt = g->succ_w[u][k];
            bool present = false;
            for (int j = 0; j < g->n_adj[u]; j++)
                if (g->adj[u][j] == v) { present = true; g->w[u][j] = wt; }
            if (present) { // undirected: a second edge between the same nodes updates the weight
                for (int j = 0; j < g->n_adj[v]; j++)
                    if (g->adj[v][j] == u) g->w[v][j] = wt;
                continue;
            }
            push_int(&g->adj[u], &g->w[u], &g->n_adj[u], v, wt);
            if (u != v) push_int(&g->adj[v], &g->w[v], &g->n_adj[v], u, wt);
        }
    }
}

/* NetworkX single-source Dijkstra: nodes in the order they are settled */
typedef struct { double d; long c; int v; } HeapItem;

static void heap_push(HeapItem *h, int *n, HeapItem x) {
    int i = (*n)++;
    h[i] = x;
    while (i > 0) {
        int p = (i - 1) / 2;
        if (h[p].d < h[i].d || (h[p].d == h[i].d && h[p].c < h[i].c)) break;
        HeapItem t = h[p]; h[p] = h[i]; h[i] = t;
        i = p;
    }
}

static HeapItem heap_pop(HeapItem *h, int *n) {
    HeapItem top = h[0];
    h[0] = h[--(*n)];
    int i = 0;
    for (;;) {
        int l = 2 * i + 1, r = l + 1, m = i;
        if (l < *n && (h[l].d < h[m].d || (h[l].d == h[m].d && h[l].c < h[m].c))) m = l;
        if (r < *n && (h[r].d < h[m].d || (h[r].d == h[m].d && h[r].c < h[m].c))) m = r;
        if (m == i) break;
        HeapItem t = h[m]; h[m] = h[i]; h[i] = t;
        i = m;
    }
    return top;
}

/* settled order into order[], distances into dist[] (INFINITY if not reached) */
static int dijkstra(int n, int **adj, double **w, int *n_adj, int src, int *order, double *dist) {
    double *seen = st_malloc(n * sizeof(double));
    bool *done = st_calloc(n, sizeof(bool));
    for (int i = 0; i < n; i++) seen[i] = INFINITY, dist[i] = INFINITY;
    int cap = 16 * n + 16, hn = 0, k = 0;
    HeapItem *h = st_malloc(cap * sizeof(HeapItem));
    long c = 0;
    seen[src] = 0;
    heap_push(h, &hn, (HeapItem){ 0, c++, src });
    while (hn > 0) {
        HeapItem x = heap_pop(h, &hn);
        if (done[x.v]) continue;
        done[x.v] = true;
        dist[x.v] = x.d;
        order[k++] = x.v;
        for (int j = 0; j < n_adj[x.v]; j++) {
            int u = adj[x.v][j];
            double vu = dist[x.v] + w[x.v][j];
            if (done[u]) continue;
            if (vu < seen[u]) {
                seen[u] = vu;
                if (hn + 1 >= cap) cap *= 2, h = st_realloc(h, cap * sizeof(HeapItem));
                heap_push(h, &hn, (HeapItem){ vu, c++, u });
            }
        }
    }
    free(h);
    free(seen);
    free(done);
    return k;
}

/* NetworkX unweighted shortest_path (bidirectional BFS), as a node list */
static int bidirectional_path(Graph *g, int s, int t, int *path) {
    if (s == t) { path[0] = s; return 1; }
    int n = g->n;
    int *pred = st_malloc(n * sizeof(int)), *succ = st_malloc(n * sizeof(int));
    bool *in_pred = st_calloc(n, sizeof(bool)), *in_succ = st_calloc(n, sizeof(bool));
    pred[s] = -1, in_pred[s] = true;
    succ[t] = -1, in_succ[t] = true;
    int *forward = st_malloc(n * sizeof(int)), *reverse = st_malloc(n * sizeof(int)), *next = st_malloc(n * sizeof(int));
    int nf = 1, nr = 1, w = -1;
    forward[0] = s, reverse[0] = t;
    while (nf && nr && w < 0) {
        if (nf <= nr) {
            int nn = 0;
            for (int i = 0; i < nf && w < 0; i++) {
                int v = forward[i];
                for (int j = 0; j < g->n_adj[v]; j++) {
                    int u = g->adj[v][j];
                    if (!in_pred[u]) { next[nn++] = u; pred[u] = v; in_pred[u] = true; }
                    if (in_succ[u]) { w = u; break; }
                }
            }
            memcpy(forward, next, nn * sizeof(int));
            nf = nn;
        } else {
            int nn = 0;
            for (int i = 0; i < nr && w < 0; i++) {
                int v = reverse[i];
                for (int j = 0; j < g->n_adj[v]; j++) {
                    int u = g->adj[v][j];
                    if (!in_succ[u]) { next[nn++] = u; succ[u] = v; in_succ[u] = true; }
                    if (in_pred[u]) { w = u; break; }
                }
            }
            memcpy(reverse, next, nn * sizeof(int));
            nr = nn;
        }
    }
    int len = 0;
    if (w >= 0) {
        int tmp[4096], k = 0;
        for (int v = w; v >= 0; v = pred[v]) tmp[k++] = v;
        for (int i = k - 1; i >= 0; i--) path[len++] = tmp[i];
        for (int v = succ[w]; v >= 0; v = succ[v]) path[len++] = v;
    }
    free(pred), free(succ), free(in_pred), free(in_succ), free(forward), free(reverse), free(next);
    return len;
}

static double edge_weight(Graph *g, int a, int b) {
    for (int j = 0; j < g->n_adj[a]; j++)
        if (g->adj[a][j] == b) return g->w[a][j];
    return 0;
}

static bool reaches(Graph *g, int from, int to) { // directed, current dag
    bool *seen = st_calloc(g->n, sizeof(bool));
    int *stack = st_malloc(g->n * sizeof(int) * 2 + 8), sp = 0;
    stack[sp++] = from;
    bool found = false;
    while (sp && !found) {
        int v = stack[--sp];
        if (v == to) { found = true; break; }
        if (seen[v]) continue;
        seen[v] = true;
        for (int k = 0; k < g->n_succ[v]; k++) stack[sp++] = g->succ[v][k];
    }
    free(seen);
    free(stack);
    return found;
}

typedef struct {
    double key;
    double dist;
    int source, sink;
    long seq; // position before sorting (stable sort)
} Pair;

static int cmp_pair(const void *a, const void *b) {
    const Pair *x = a, *y = b;
    if (x->key != y->key) return x->key < y->key ? -1 : 1;
    return x->seq < y->seq ? -1 : x->seq > y->seq;
}

typedef struct {
    const Tree *t;
    Graph g;
    double **dm;      // undirected tree distances (static)
    int **dm_order;   // settle order per source (static)
    int *dm_n;
    bool **directed;  // directed reachability in the tree (static)
    int **hops;       // undirected hop counts in the tree (static)
    int **og;
    int *n_og;
    double **og_dist;
} OgState;

static double clade_scale(OgState *s, double clade_discount, int source, int sink) {
    if (clade_discount <= 0) return 1.0;
    int l = lca(s->t, source, sink);
    if (l == source) return 1.0;
    int tier = s->hops[source][l];
    if (tier <= 1) return 1.0;
    double factor = 1.0 - (clade_discount < 0.9999 ? clade_discount : 0.9999);
    return 1.0 / pow(factor, tier - 1);
}

static bool on_same_path(OgState *s, int a, int b) {
    return s->directed[a][b] || s->directed[b][a];
}

static bool in_candidate_set(OgState *s, int node, const bool *cand_map_init, bool have_candidates,
                             double child_frac, signed char *cache) {
    if (!have_candidates) return true;
    if (cache[node] != 0) return cache[node] > 0;
    if (cand_map_init[node]) { cache[node] = 1; return true; }
    int *bfs = st_malloc(s->t->n * sizeof(int));
    int n = tree_bfs(s->t, node, bfs), leaves = 0, cands = 0;
    for (int i = 0; i < n; i++) {
        if (!tree_is_leaf(s->t, bfs[i])) continue;
        leaves++;
        // upstream counts a leaf whose name is a key of candidateMap, whatever
        // its value: a candidate, or any leaf already looked at
        if (cand_map_init[bfs[i]] || cache[bfs[i]] != 0) cands++;
    }
    free(bfs);
    bool ok = leaves > 0 && (double)cands / leaves >= child_frac;
    cache[node] = ok ? 1 : -1;
    return ok;
}

static void greedy(OgState *s, const OutgroupParams *p, const bool *candidates, double child_frac) {
    const Tree *t = s->t;
    int n = t->n, root = 0;
    Graph *g = &s->g;
    // heights over the current dag
    int *htable = st_malloc(n * sizeof(int));
    int *post = st_malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) htable[i] = -1;
    // recursive definition: leaves (no successors) 0, else max(successors)+1; the dag may have
    // outgroup edges, so iterate to a fixed point from a post-order
    {
        bool changed = true;
        for (int i = 0; i < n; i++) htable[i] = 0;
        while (changed) {
            changed = false;
            for (int v = n - 1; v >= 0; v--) {
                int h = 0;
                for (int k = 0; k < g->n_succ[v]; k++) {
                    int c = htable[g->succ[v][k]] + 1;
                    if (c > h) h = c;
                }
                if (g->n_succ[v] == 0) h = 0;
                if (h != htable[v]) htable[v] = h, changed = true;
            }
        }
    }
    // ordered pairs: sources in node order, sinks in Dijkstra settle order
    long np = 0;
    Pair *pairs = st_malloc((long)n * n * sizeof(Pair));
    for (int src = 0; src < n; src++) {
        for (int k = 0; k < s->dm_n[src]; k++) {
            int sink = s->dm_order[src][k];
            if (src == root || sink == root) continue;
            double d = s->dm[src][sink];
            pairs[np] = (Pair){ d * clade_scale(s, p->clade_discount, src, sink), d, src, sink, np };
            np++;
        }
    }
    qsort(pairs, np, sizeof(Pair), cmp_pair);
    bool have_candidates = candidates != NULL;
    signed char *cache = st_calloc(n, 1);
    bool *finished = st_calloc(n, sizeof(bool));
    // edge scales per source: (a, b) -> scale, kept as a list
    typedef struct { int a, b; double scale; } Scale;
    Scale **scales = st_calloc(n, sizeof(Scale *));
    int *n_scales = st_calloc(n, sizeof(int));
    // the undirected graph for paths: as at the start of this pass
    Graph ug;
    ug.n = n;
    ug.adj = st_calloc(n, sizeof(int *)), ug.w = st_calloc(n, sizeof(double *)), ug.n_adj = st_calloc(n, sizeof(int));
    ug.succ = g->succ, ug.succ_w = g->succ_w, ug.n_succ = g->n_succ; // shared, read-only here
    build_undirected(&ug);
    int *path = st_malloc((n + 1) * sizeof(int));

    int n_post = tree_post_order(t, 0, post);
    for (int pi = 0; pi < n_post; pi++) {
        int node = post[pi];
        // this source's pairs, in sorted order
        long m = 0;
        Pair *mine = st_malloc((np + 1) * sizeof(Pair));
        for (long i = 0; i < np; i++)
            if (pairs[i].source == node) mine[m++] = pairs[i];
        bool needs_resort = false;
        for (long ci = 0; ci < m;) {
            int source = mine[ci].source;
            if (needs_resort && p->overlap_penalty > 0) {
                // stable sort of the remaining pairs by adjusted distance
                for (long k = ci; k < m; k++) {
                    int sink = mine[k].sink;
                    double base;
                    if (n_scales[source] == 0) base = s->dm[source][sink];
                    else {
                        int len = bidirectional_path(&ug, source, sink, path);
                        if (len < 2) base = s->dm[source][sink];
                        else {
                            base = 0;
                            for (int e = 0; e + 1 < len; e++) {
                                double sc = 1.0;
                                for (int q = 0; q < n_scales[source]; q++) {
                                    Scale *x = &scales[source][q];
                                    if ((x->a == path[e] && x->b == path[e + 1]) || (x->b == path[e] && x->a == path[e + 1]))
                                        sc = x->scale;
                                }
                                base += edge_weight(&ug, path[e], path[e + 1]) * sc;
                            }
                        }
                    }
                    if (p->clade_discount > 0) base *= clade_scale(s, p->clade_discount, source, sink);
                    mine[k].key = base;
                    mine[k].seq = k;
                }
                qsort(mine + ci, m - ci, sizeof(Pair), cmp_pair);
                needs_resort = false;
            }
            Pair c = mine[ci++];
            int sink = c.sink;
            if (g->n_succ[source] == 0) finished[source] = true;
            if (s->n_og[source] >= p->max_num_outgroups && s->n_og[source] > 0) finished[source] = true;
            if (!in_candidate_set(s, sink, candidates ? candidates : (bool *)cache, have_candidates, child_frac, cache))
                continue;
            if (p->threshold >= 0 && !tree_is_leaf(t, sink) && htable[sink] - htable[source] + 1 > p->threshold) continue;
            bool clash = false;
            for (int k = 0; k < g->n_succ[source] && !clash; k++) clash = on_same_path(s, g->succ[source][k], sink);
            if (clash) continue;
            if (finished[source] || on_same_path(s, source, sink)) continue;
            // add the outgroup edge unless it makes a cycle
            if (reaches(g, sink, source)) continue;
            push_int(&g->succ[source], &g->succ_w[source], &g->n_succ[source], sink, c.dist);
            if (htable[sink] + 1 > htable[source]) htable[source] = htable[sink] + 1;
            bool existing = false;
            for (int k = 0; k < s->n_og[source]; k++) existing |= s->og[source][k] == sink;
            if (existing) continue;
            s->og[source] = st_realloc(s->og[source], (s->n_og[source] + 1) * sizeof(int));
            s->og_dist[source] = st_realloc(s->og_dist[source], (s->n_og[source] + 1) * sizeof(double));
            s->og[source][s->n_og[source]] = sink;
            s->og_dist[source][s->n_og[source]] = c.dist;
            s->n_og[source]++;
            if (p->overlap_penalty > 0) {
                int len = bidirectional_path(&ug, source, sink, path);
                for (int e = 0; e + 1 < len; e++) {
                    bool found = false;
                    for (int q = 0; q < n_scales[source]; q++) {
                        Scale *x = &scales[source][q];
                        if ((x->a == path[e] && x->b == path[e + 1]) || (x->b == path[e] && x->a == path[e + 1])) {
                            x->scale *= p->overlap_penalty;
                            found = true;
                        }
                    }
                    if (!found) {
                        scales[source] = st_realloc(scales[source], (n_scales[source] + 1) * sizeof(Scale));
                        scales[source][n_scales[source]++] = (Scale){ path[e], path[e + 1], p->overlap_penalty };
                    }
                }
                needs_resort = true;
            }
            if (s->n_og[source] >= p->max_num_outgroups) finished[source] = true;
        }
        free(mine);
    }
    // final order of each node's outgroups: by distance (times clade scale), stable
    for (int v = 0; v < n; v++) {
        int k = s->n_og[v];
        Pair *tmp = st_malloc((k + 1) * sizeof(Pair));
        for (int i = 0; i < k; i++)
            tmp[i] = (Pair){ s->og_dist[v][i] * (p->clade_discount > 0 ? clade_scale(s, p->clade_discount, v, s->og[v][i]) : 1.0),
                             s->og_dist[v][i], v, s->og[v][i], i };
        qsort(tmp, k, sizeof(Pair), cmp_pair);
        for (int i = 0; i < k; i++) s->og[v][i] = tmp[i].sink, s->og_dist[v][i] = tmp[i].dist;
        free(tmp);
    }
    for (int i = 0; i < n; i++) free(scales[i]), free(ug.adj[i]), free(ug.w[i]);
    free(ug.adj), free(ug.w), free(ug.n_adj);
    free(scales), free(n_scales), free(path), free(finished), free(cache), free(pairs), free(post), free(htable);
}

void tree_outgroups(const Tree *t, const OutgroupParams *p, const bool *candidates, int **og, int *n_og) {
    int n = t->n;
    OgState s;
    memset(&s, 0, sizeof(s));
    s.t = t;
    Graph *g = &s.g;
    g->n = n;
    g->adj = st_calloc(n, sizeof(int *)), g->w = st_calloc(n, sizeof(double *)), g->n_adj = st_calloc(n, sizeof(int));
    g->succ = st_calloc(n, sizeof(int *)), g->succ_w = st_calloc(n, sizeof(double *)), g->n_succ = st_calloc(n, sizeof(int));
    for (int v = 0; v < n; v++)
        for (int c = 0; c < t->nodes[v].n_children; c++) {
            int ch = t->nodes[v].children[c];
            push_int(&g->succ[v], &g->succ_w[v], &g->n_succ[v], ch, t->nodes[ch].length);
        }
    build_undirected(g);
    s.dm = st_malloc(n * sizeof(double *));
    s.dm_order = st_malloc(n * sizeof(int *));
    s.dm_n = st_malloc(n * sizeof(int));
    s.hops = st_malloc(n * sizeof(int *));
    s.directed = st_malloc(n * sizeof(bool *));
    for (int v = 0; v < n; v++) {
        s.dm[v] = st_malloc(n * sizeof(double));
        s.dm_order[v] = st_malloc(n * sizeof(int));
        s.dm_n[v] = dijkstra(n, g->adj, g->w, g->n_adj, v, s.dm_order[v], s.dm[v]);
        s.hops[v] = st_malloc(n * sizeof(int));
        s.directed[v] = st_calloc(n, sizeof(bool));
        for (int u = 0; u < n; u++) {
            int l = lca(t, v, u);
            s.hops[v][u] = depth(t, v) + depth(t, u) - 2 * depth(t, l);
            s.directed[v][u] = tree_is_ancestor(t, v, u);
        }
    }
    s.og = og;
    s.n_og = n_og;
    s.og_dist = st_calloc(n, sizeof(double *));
    for (int v = 0; v < n; v++) og[v] = NULL, n_og[v] = 0;

    if (candidates != NULL) {
        bool any = false;
        for (int v = 0; v < n; v++) any |= candidates[v];
        if (any) greedy(&s, p, candidates, p->ancestor_quality_fraction);
    }
    greedy(&s, p, NULL, p->ancestor_quality_fraction);

    for (int v = 0; v < n; v++) {
        free(s.dm[v]), free(s.dm_order[v]), free(s.hops[v]), free(s.directed[v]), free(s.og_dist[v]);
    }
    free(s.dm), free(s.dm_order), free(s.dm_n), free(s.hops), free(s.directed), free(s.og_dist);
    graph_free(g);
}
