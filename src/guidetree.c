/*
 * A guide tree for genomes that come without one: Mash distances (MinHash
 * sketches of canonical k-mers; Ondov et al. 2016), neighbour joining, and
 * the root at the midpoint of the longest path. The distance estimates
 * substitutions per site, the unit of Cactus's branch lengths (which pick
 * lastz's settings and, with --mapper auto, the mapper).
 *
 *   icactus guidetree [-k K] [-s SIZE] SEQFILE | NAME=FASTA ...
 *
 * prints a seqfile: the tree, then the genomes. Align uses it when its
 * seqfile has no tree (seqfile_read).
 */
#include <ctype.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#include "sonLib.h"
#include "guidetree.h"
#include "seqfile.h"

static uint64_t mix64(uint64_t x) { // splitmix64's finalizer
    x ^= x >> 30, x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27, x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static int cmp_u64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y;
}

/* hashes of the canonical k-mers of a FASTA (all its sequences), those
 * below max; sorted, distinct */
static uint64_t *kmer_hashes(const char *path, int k, uint64_t max, int64_t *n_out, int64_t *bases) {
    gzFile f = gzopen(path, "r");
    if (f == NULL) st_errAbort("icactus guidetree: cannot read %s", path);
    int64_t n = 0, cap = 1 << 16;
    uint64_t *h = st_malloc(cap * sizeof(uint64_t));
    uint64_t mask = k < 32 ? (1ULL << (2 * k)) - 1 : ~0ULL, fw = 0, rv = 0;
    int shift = 2 * (k - 1), len = 0;
    bool header = false, line_start = true;
    *bases = 0;
    char buf[1 << 16];
    int r;
    while ((r = gzread(f, buf, sizeof(buf))) > 0) {
        for (int i = 0; i < r; i++) {
            char c = buf[i];
            if (line_start && c == '>') header = true, len = 0;
            line_start = c == '\n';
            if (header) { if (c == '\n') header = false; continue; }
            int b;
            switch (c) {
            case 'A': case 'a': b = 0; break;
            case 'C': case 'c': b = 1; break;
            case 'G': case 'g': b = 2; break;
            case 'T': case 't': b = 3; break;
            case '\n': case '\r': case ' ': continue;
            default: len = 0; (*bases)++; continue; // N and the like break k-mers
            }
            (*bases)++;
            fw = ((fw << 2) | b) & mask;
            rv = (rv >> 2) | ((uint64_t)(3 - b) << shift);
            if (++len < k) continue;
            uint64_t x = mix64(fw < rv ? fw : rv);
            if (x >= max) continue;
            if (n == cap) cap *= 2, h = st_realloc(h, cap * sizeof(uint64_t));
            h[n++] = x;
        }
    }
    gzclose(f);
    qsort(h, n, sizeof(uint64_t), cmp_u64);
    int64_t w = 0;
    for (int64_t i = 0; i < n; i++)
        if (w == 0 || h[i] != h[w - 1]) h[w++] = h[i];
    *n_out = w;
    return h;
}

/* the s smallest k-mer hashes (fewer if the genome has fewer k-mers) */
static uint64_t *sketch(const char *path, int k, int s, int64_t *n_out) {
    // keep only hashes below a bound that leaves about 4s of them, from the
    // file's size; if too few pass, all of them
    FILE *f = fopen(path, "rb");
    int64_t size = 0;
    if (f) fseek(f, 0, SEEK_END), size = ftell(f), fclose(f);
    uint64_t max = UINT64_MAX;
    if (size > 8 * (int64_t)s) max = (uint64_t)((double)UINT64_MAX / size * 4.0 * s);
    int64_t n, bases;
    uint64_t *h = kmer_hashes(path, k, max, &n, &bases);
    if (n < s && max != UINT64_MAX) free(h), h = kmer_hashes(path, k, UINT64_MAX, &n, &bases);
    if (n > s) n = s;
    *n_out = n;
    return h;
}

/* Mash distance from two bottom sketches */
static double mash_distance(const uint64_t *a, int64_t na, const uint64_t *b, int64_t nb, int k, int s) {
    int64_t i = 0, j = 0, seen = 0, shared = 0;
    while (seen < s && i < na && j < nb) { // the union's s smallest
        if (a[i] == b[j]) shared++, i++, j++;
        else if (a[i] < b[j]) i++;
        else j++;
        seen++;
    }
    if (seen == 0 || shared == 0) return 1.0;
    double jac = (double)shared / seen;
    double d = -log(2 * jac / (1 + jac)) / k;
    return d < 0 ? 0 : d > 1 ? 1 : d;
}

/* ---- neighbour joining, unrooted, then rooted at the midpoint ---- */

typedef struct {
    int nb[3];      // neighbours (leaves: one)
    double len[3];  // edge lengths to them
    int deg;
} Node;

static void tree_link(Node *t, int a, int b, double l) {
    if (l < 0) l = 0;
    t[a].nb[t[a].deg] = b, t[a].len[t[a].deg++] = l;
    t[b].nb[t[b].deg] = a, t[b].len[t[b].deg++] = l;
}

/* distances from v to every node; prev: the path back */
static void walk(Node *t, int m, int v, double *dist, int *prev) {
    for (int i = 0; i < m; i++) dist[i] = -1, prev[i] = -1;
    int *stack = st_malloc(m * sizeof(int)), sp = 0;
    dist[v] = 0, stack[sp++] = v;
    while (sp) {
        int u = stack[--sp];
        for (int e = 0; e < t[u].deg; e++) {
            int w = t[u].nb[e];
            if (dist[w] >= 0) continue;
            dist[w] = dist[u] + t[u].len[e], prev[w] = u, stack[sp++] = w;
        }
    }
    free(stack);
}

static double edge_len(Node *t, int a, int b) {
    for (int e = 0; e < t[a].deg; e++)
        if (t[a].nb[e] == b) return t[a].len[e];
    return 0;
}

static void unlink_nodes(Node *t, int a, int b) {
    for (int e = 0; e < t[a].deg; e++)
        if (t[a].nb[e] == b) {
            t[a].nb[e] = t[a].nb[t[a].deg - 1], t[a].len[e] = t[a].len[t[a].deg - 1], t[a].deg--;
            return;
        }
}

static void newick(Node *t, int v, int from, char **names, int n, stList *out) {
    if (v < n) { stList_append(out, stString_copy(names[v])); return; }
    stList_append(out, stString_copy("("));
    bool first = true;
    for (int e = 0; e < t[v].deg; e++) {
        int w = t[v].nb[e];
        if (w == from) continue;
        if (!first) stList_append(out, stString_copy(","));
        first = false;
        newick(t, w, v, names, n, out);
        stList_append(out, stString_print(":%.6g", t[v].len[e] > 1e-6 ? t[v].len[e] : 1e-6));
    }
    stList_append(out, stString_copy(")"));
}

static char *nj_tree(double *D, char **names, int n) {
    if (n == 1) return stString_print("%s;", names[0]);
    int m = 2 * n; // leaves 0..n-1, inner nodes after them, and a root
    Node *t = st_calloc(m, sizeof(Node));
    int *act = st_malloc(n * sizeof(int)); // active clusters: their node
    double *d = st_malloc((size_t)n * n * sizeof(double)), *r = st_malloc(n * sizeof(double));
    memcpy(d, D, (size_t)n * n * sizeof(double));
    int na = n, next = n;
    for (int i = 0; i < n; i++) act[i] = i;
    while (na > 2) {
        for (int i = 0; i < na; i++) {
            r[i] = 0;
            for (int j = 0; j < na; j++) r[i] += d[i * n + j];
        }
        int bi = 0, bj = 1;
        double best = INFINITY;
        for (int i = 0; i < na; i++)
            for (int j = i + 1; j < na; j++) {
                double q = (na - 2) * d[i * n + j] - r[i] - r[j];
                if (q < best) best = q, bi = i, bj = j;
            }
        double dij = d[bi * n + bj];
        double li = 0.5 * dij + (r[bi] - r[bj]) / (2.0 * (na - 2)), lj = dij - li;
        int u = next++;
        tree_link(t, u, act[bi], li);
        tree_link(t, u, act[bj], lj);
        // the new cluster takes bi's row and column; bj's go to the last
        for (int k2 = 0; k2 < na; k2++) {
            if (k2 == bi || k2 == bj) continue;
            double v = 0.5 * (d[bi * n + k2] + d[bj * n + k2] - dij);
            d[bi * n + k2] = d[k2 * n + bi] = v;
        }
        act[bi] = u;
        int last = na - 1;
        if (bj != last) {
            act[bj] = act[last];
            for (int k2 = 0; k2 < na; k2++) d[bj * n + k2] = d[last * n + k2], d[k2 * n + bj] = d[k2 * n + last];
            d[bj * n + bj] = 0;
        }
        na--;
    }
    tree_link(t, act[0], act[1], d[0 * n + 1]);
    // midpoint root: the longest leaf-to-leaf path, cut in half
    double *dist = st_malloc(m * sizeof(double));
    int *prev = st_malloc(m * sizeof(int));
    walk(t, next, 0, dist, prev);
    int a = 0;
    for (int i = 0; i < n; i++)
        if (dist[i] > dist[a]) a = i;
    walk(t, next, a, dist, prev);
    int b = a;
    for (int i = 0; i < n; i++)
        if (dist[i] > dist[b]) b = i;
    double half = dist[b] / 2;
    int v = b; // walk from b towards a to the edge that holds the midpoint
    while (prev[v] >= 0 && dist[prev[v]] > half) v = prev[v];
    int u = prev[v] >= 0 ? prev[v] : v;
    int root = next++;
    if (u != v) {
        double l = edge_len(t, u, v), lu = half - dist[u];
        unlink_nodes(t, u, v), unlink_nodes(t, v, u);
        tree_link(t, root, u, lu);
        tree_link(t, root, v, l - lu);
    } else if (t[v].deg > 0) {
        // the midpoint is a node, not on an edge (all distances 0: identical
        // genomes): root on one of its edges, or the rest would be cut off
        int w = t[v].nb[0];
        double l = edge_len(t, v, w);
        unlink_nodes(t, v, w), unlink_nodes(t, w, v);
        tree_link(t, root, v, 0);
        tree_link(t, root, w, l);
    } else {
        tree_link(t, root, v, 0); // one genome
    }
    stList *out = stList_construct3(0, free);
    newick(t, root, -1, names, n, out);
    stList_append(out, stString_copy(";"));
    char *s = stString_join2("", out);
    stList_destruct(out);
    free(t), free(act), free(d), free(r), free(dist), free(prev);
    return s;
}

/* the distance matrix with k-mers of length k */
static double *distances(char **paths, int n, int k, int s) {
    uint64_t **sk = st_malloc(n * sizeof(uint64_t *));
    int64_t *ns = st_malloc(n * sizeof(int64_t));
    for (int i = 0; i < n; i++) sk[i] = sketch(paths[i], k, s, &ns[i]);
    double *D = st_calloc((size_t)n * n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) D[i * n + j] = D[j * n + i] = mash_distance(sk[i], ns[i], sk[j], ns[j], k, s);
    for (int i = 0; i < n; i++) free(sk[i]);
    free(sk), free(ns);
    return D;
}

/* k 0: GUIDETREE_K, unless genomes are too far apart for it (a distance
 * over GUIDETREE_FAR: few k-mers shared, the estimate noisy, then capped);
 * then the shorter GUIDETREE_K_FAR (more random matches, so a floor of
 * about 0.3 on 5 Mb genomes, but the order of the distances holds) */
char *guidetree_newick(char **names, char **paths, int n, int k, int s, bool verbose) {
    bool auto_k = k == 0;
    if (auto_k) k = GUIDETREE_K;
    double *D = distances(paths, n, k, s);
    double max = 0;
    for (int i = 0; i < n * n; i++)
        if (D[i] > max) max = D[i];
    if (auto_k && max > GUIDETREE_FAR) {
        free(D);
        k = GUIDETREE_K_FAR;
        D = distances(paths, n, k, s);
    }
    if (verbose) {
        fprintf(stderr, "Mash distances (k %d, sketch %d):\n", k, s);
        for (int i = 0; i < n; i++) {
            fprintf(stderr, "  %-12s", names[i]);
            for (int j = 0; j < n; j++) fprintf(stderr, " %.4f", D[i * n + j]);
            fprintf(stderr, "\n");
        }
    }
    char *nw = nj_tree(D, names, n);
    free(D);
    return nw;
}

int guidetree_main(int argc, char *argv[]) {
    int k = 0, s = GUIDETREE_SKETCH;
    bool verbose = false;
    stList *names = stList_construct3(0, free), *paths = stList_construct3(0, free);
    for (int i = 1; i < argc; i++) {
        char *a = argv[i];
        if (strcmp(a, "-k") == 0 && i + 1 < argc) k = atoi(argv[++i]);
        else if (strcmp(a, "-s") == 0 && i + 1 < argc) s = atoi(argv[++i]);
        else if (strcmp(a, "-v") == 0) verbose = true;
        else if (strcmp(a, "-h") == 0 || strcmp(a, "--help") == 0) {
            fprintf(stderr,
                    "Usage: icactus guidetree [-k K] [-s SIZE] [-v] SEQFILE | NAME=FASTA ...\n"
                    "A tree for genomes without one: Mash distances (k-mers of length K, default %d,\n"
                    "or %d when some genomes are more than %.2f apart; sketches of SIZE, default %d),\n"
                    "neighbour joining, rooted at the midpoint.\n"
                    "Prints a seqfile (the tree, then the genomes); a SEQFILE's own tree is ignored.\n"
                    "-v: also the distances, on stderr. icactus align does the same when its\n"
                    "seqfile has no tree.\n", GUIDETREE_K, GUIDETREE_K_FAR, GUIDETREE_FAR, GUIDETREE_SKETCH);
            return 0;
        } else if (strchr(a, '=') != NULL) {
            char *eq = strchr(a, '=');
            stList_append(names, stString_getSubString(a, 0, eq - a));
            stList_append(paths, stString_copy(eq + 1));
        } else {
            SeqFile *sf = seqfile_read_genomes(a);
            for (int g = 0; g < sf->n; g++) {
                stList_append(names, stString_copy(sf->names[g]));
                stList_append(paths, stString_copy(sf->paths[g]));
            }
            seqfile_free(sf);
        }
    }
    int n = (int)stList_length(names);
    if (n < 1 || k < 0 || k > 31 || s < 1) {
        fprintf(stderr, "icactus guidetree: give genomes (a seqfile, or NAME=FASTA ...); -k 1..31\n");
        return 1;
    }
    char **nm = st_malloc(n * sizeof(char *)), **pt = st_malloc(n * sizeof(char *));
    for (int i = 0; i < n; i++) nm[i] = stList_get(names, i), pt[i] = stList_get(paths, i);
    char *nw = guidetree_newick(nm, pt, n, k, s, verbose);
    printf("%s\n", nw);
    for (int i = 0; i < n; i++) printf("%s %s\n", nm[i], pt[i]);
    free(nw), free(nm), free(pt);
    stList_destruct(names), stList_destruct(paths);
    return 0;
}
