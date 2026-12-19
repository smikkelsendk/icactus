/*
 * Compose the per-level .c2h outputs of cactus_consolidated into one MAF.
 *
 * Upstream loads each level into HAL (cactus2hal / halAppendCactusSubtree)
 * and then runs hal2maf. icactus reads the levels directly:
 *
 *  - in the level of ancestor A, A's sequences are "bottom" sequences made of
 *    named segments; each child's sequence is made of "top" segments that
 *    either point at one of A's segments (with an orientation) or are
 *    insertions;
 *  - A is itself a child (top) in its parent's level, with the same
 *    sequences.
 *
 * Every interval of a genome that aligns is mapped up the tree, through as
 * many ancestors as it reaches, splitting where the next level's segments
 * split. Intervals that end on the same stretch of the same highest
 * ancestor are aligned to each other; a sweep over that ancestor's
 * coordinates gives gapless MAF blocks, one per stretch over which the set of
 * aligned intervals does not change. (hal2maf instead merges neighbouring
 * blocks into gapped ones; the aligned base pairs are the same.)
 *
 * Outgroups of a level are skipped, as halAppendCactusSubtree --outgroups
 * does.
 */
#include <assert.h>
#include <ctype.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#include "sonLib.h"
#include "c2h_maf.h"

/* ------------------------------------------------------------------ */
/* data                                                                */

typedef struct Seq Seq;

/* a stretch of a sequence that maps to a stretch of its parent */
typedef struct {
    int64_t start, length;
    Seq *parent;          // parent sequence (NULL: unaligned at this level)
    int64_t parent_start; // start of the parent segment
    bool same_strand;     // orientation relative to the parent
} UpMap;

struct Seq {
    char *genome, *name; // genome (event) and sequence names
    int64_t length;      // from the FASTA (or the segments if no FASTA)
    char *dna;           // NULL until read
    int64_t dna_length;
    UpMap *ups;          // sorted by start, non-overlapping
    int64_t n_ups, max_ups;
    bool is_leaf;        // never a bottom sequence
    bool is_top_written; // has top segments (is a child in some level)
};

typedef struct {
    stHash *seqs;     // "genome\tname" -> Seq
    stHash *segments; // per level: segment name -> (Seq, start) ; key built per level
} Model;

typedef struct {
    Seq *seq;
    int64_t start;
} SegRef;

static int cmp64(const void *a, const void *b) {
    int64_t x = *(const int64_t *)a, y = *(const int64_t *)b;
    return x < y ? -1 : x > y;
}

static char *seq_key(const char *genome, const char *name) {
    return stString_print("%s\t%s", genome, name);
}

static Seq *get_seq(stHash *seqs, const char *genome, const char *name) {
    char *k = seq_key(genome, name);
    Seq *s = stHash_search(seqs, k);
    if (s == NULL) {
        s = st_calloc(1, sizeof(Seq));
        s->genome = stString_copy(genome);
        s->name = stString_copy(name);
        s->is_leaf = true;
        stHash_insert(seqs, k, s);
    } else {
        free(k);
    }
    return s;
}

static void add_up(Seq *s, UpMap u) {
    if (s->n_ups == s->max_ups) {
        s->max_ups = s->max_ups ? 2 * s->max_ups : 16;
        s->ups = st_realloc(s->ups, s->max_ups * sizeof(UpMap));
    }
    s->ups[s->n_ups++] = u;
}

/* ------------------------------------------------------------------ */
/* reading                                                             */

/* the text between the first pair of single quotes at *p; advances *p */
static char *quoted(char **p, const char *line) {
    char *b = strchr(*p, '\''), *e = b ? strchr(b + 1, '\'') : NULL;
    if (e == NULL) st_errAbort("c2h: bad sequence line: %s", line);
    *p = e + 1;
    return stString_getSubString(b + 1, 0, e - b - 1);
}

typedef struct {
    char *genome, *name;
    bool bottom;
    stList *segs; // int64_t[4]: kind (0 bottom, 1 top aligned, 2 top insertion), a, b, c, d
} RawSeq;

static void read_level(Model *m, const char *c2h_path, stSet *outgroups, stList *order, stList *order_names) {
    FILE *fh = fopen(c2h_path, "r");
    if (fh == NULL) st_errAbort("c2h: cannot open %s", c2h_path);
    stHash *segments = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, free, free);
    // first pass: bottom segments (names) of this level; top segments refer to them
    stList *top_lines = stList_construct3(0, free);
    char *line = NULL;
    size_t cap = 0;
    ssize_t len;
    Seq *cur = NULL;
    bool cur_bottom = false, skip = false;
    while ((len = getline(&line, &cap, fh)) > 0) {
        if (line[len - 1] == '\n') line[--len] = '\0';
        if (len == 0) continue;
        if (line[0] == 's') {
            char *p = line + 1;
            char *genome = quoted(&p, line), *name = quoted(&p, line);
            int bottom = atoi(p);
            skip = !bottom && stSet_search(outgroups, genome) != NULL;
            cur = skip ? NULL : get_seq(m->seqs, genome, name);
            stList_append(order, cur);
            stList_append(order_names, stString_copy(name));
            cur_bottom = bottom;
            if (cur != NULL && bottom) cur->is_leaf = false;
            if (cur != NULL && !bottom) {
                if (cur->is_top_written) st_errAbort("c2h: sequence %s.%s is a child in two levels", genome, name);
                cur->is_top_written = true;
                stList_append(top_lines, stString_print("s\t%s\t%s", genome, name));
            }
            free(genome);
            free(name);
        } else if (line[0] == 'a') {
            if (skip) continue;
            if (cur == NULL) st_errAbort("c2h: segment before any sequence in %s", c2h_path);
            if (cur_bottom) {
                int64_t name, start, length;
                if (sscanf(line + 1, "%" SCNi64 "%" SCNi64 "%" SCNi64, &name, &start, &length) != 3)
                    st_errAbort("c2h: bad bottom segment: %s", line);
                SegRef *r = st_malloc(sizeof(SegRef));
                r->seq = cur;
                r->start = start;
                stHash_insert(segments, stString_print("%" PRIi64, name), r);
                if (start + length > cur->length) cur->length = start + length;
            } else {
                stList_append(top_lines, stString_copy(line));
            }
        }
    }
    free(line);
    fclose(fh);

    // second pass over the top segments
    cur = NULL;
    for (int64_t i = 0; i < stList_length(top_lines); i++) {
        char *l = stList_get(top_lines, i);
        if (l[0] == 's') {
            stList *toks = stString_splitByString(l, "\t");
            cur = get_seq(m->seqs, stList_get(toks, 1), stList_get(toks, 2));
            stList_destruct(toks);
            continue;
        }
        int64_t v[4];
        int n = sscanf(l + 1, "%" SCNi64 "%" SCNi64 "%" SCNi64 "%" SCNi64, &v[0], &v[1], &v[2], &v[3]);
        if (n == 2) {
            if (v[0] + v[1] > cur->length) cur->length = v[0] + v[1];
            continue; // insertion: not aligned at this level
        }
        if (n != 4) st_errAbort("c2h: bad top segment: %s", l);
        char key[32];
        snprintf(key, sizeof(key), "%" PRIi64, v[2]);
        SegRef *r = stHash_search(segments, key);
        if (r == NULL) st_errAbort("c2h: top segment refers to unknown segment %s in %s", key, c2h_path);
        UpMap u = { v[0], v[1], r->seq, r->start, v[3] != 0 };
        add_up(cur, u);
        if (v[0] + v[1] > cur->length) cur->length = v[0] + v[1];
    }
    stList_destruct(top_lines);
    stHash_destruct(segments);
}

static int cmp_up(const void *a, const void *b) {
    const UpMap *x = a, *y = b;
    return x->start < y->start ? -1 : x->start > y->start;
}

/* read a level's .c2h.fa: one record per "s" line of the .c2h, in the same
 * order, headed by the sequence name (bare names can repeat across genomes,
 * so records are matched by position) */
static void read_fasta(const char *path, stList *order, stList *order_names) {
    gzFile fh = gzopen(path, "r");
    if (fh == NULL) st_errAbort("c2h: cannot open %s", path);
    char buf[1 << 16];
    int64_t rec = -1;
    Seq *cur = NULL;
    char *dna = NULL;
    int64_t n = 0, max = 0;
    bool done = false;
    while (!done) {
        char *l = gzgets(fh, buf, sizeof(buf));
        if (l == NULL || buf[0] == '>') {
            if (cur != NULL) {
                dna = st_realloc(dna, n + 1);
                dna[n] = '\0';
                if (cur->dna == NULL) cur->dna = dna, cur->dna_length = n, dna = NULL, max = 0;
                if (n > cur->length) cur->length = n;
            }
            n = 0;
            cur = NULL;
            if (l == NULL) { done = true; continue; }
            buf[strcspn(buf, "\r\n")] = '\0';
            rec++;
            if (rec >= stList_length(order) || strcmp(stList_get(order_names, rec), buf + 1) != 0)
                st_errAbort("c2h: %s: record %" PRIi64 " (%s) does not match the .c2h sequences", path, rec, buf + 1);
            cur = stList_get(order, rec);
            if (cur != NULL && cur->dna != NULL) cur = NULL; // already read from another level
            continue;
        }
        if (cur == NULL) continue;
        for (char *c = buf; *c; c++) {
            if (isspace((unsigned char)*c)) continue;
            if (n == max) {
                max = max ? 2 * max : 1 << 20;
                dna = st_realloc(dna, max + 1);
            }
            dna[n++] = *c;
        }
    }
    free(dna);
    gzclose(fh);
}

/* ------------------------------------------------------------------ */
/* mapping up                                                          */

/* an aligned piece: [start, start+length) of a sequence, placed at
 * [top_start, top_start+length) of the highest sequence it maps to */
typedef struct {
    Seq *seq, *top;
    int64_t start, length, top_start;
    bool same_strand;
} Piece;

typedef struct {
    Piece *p;
    int64_t n, max;
} Pieces;

static void add_piece(Pieces *ps, Piece p) {
    if (ps->n == ps->max) {
        ps->max = ps->max ? 2 * ps->max : 1024;
        ps->p = st_realloc(ps->p, ps->max * sizeof(Piece));
    }
    ps->p[ps->n++] = p;
}

/* Map [s, s+len) of seq (seq position s corresponds to the piece's own
 * position off, with orientation strand) up to the highest sequence. */
static void map_up(Pieces *ps, Seq *orig, int64_t orig_start, Seq *seq, int64_t s, int64_t len, bool same_strand, int depth) {
    if (depth > 1000) st_errAbort("c2h: cycle in the sequence hierarchy");
    // pieces of [s, s+len) not covered by seq's up-maps stay on seq
    int64_t lo = 0, hi = seq->n_ups;
    while (lo < hi) { // first up-map ending after s
        int64_t mid = (lo + hi) / 2;
        if (seq->ups[mid].start + seq->ups[mid].length <= s) lo = mid + 1;
        else hi = mid;
    }
    int64_t pos = s, end = s + len;
    for (int64_t i = lo; pos < end; i++) {
        UpMap *u = i < seq->n_ups ? &seq->ups[i] : NULL;
        int64_t next = (u == NULL || u->start >= end) ? end : u->start;
        if (pos < next) { // not aligned above here: seq is the top
            int64_t off = same_strand ? pos - s : end - next;
            add_piece(ps, (Piece){ orig, seq, orig_start + off, next - pos, pos, same_strand });
            pos = next;
            if (pos >= end) break;
        }
        int64_t b = pos > u->start ? pos : u->start;
        int64_t e = end < u->start + u->length ? end : u->start + u->length;
        // [b, e) of seq maps to the parent
        int64_t pb = u->same_strand ? u->parent_start + (b - u->start)
                                    : u->parent_start + (u->start + u->length - e);
        int64_t off = same_strand ? b - s : end - e;
        map_up(ps, orig, orig_start + off, u->parent, pb, e - b, same_strand == u->same_strand, depth + 1);
        pos = e;
    }
}

/* ------------------------------------------------------------------ */
/* blocks                                                              */

static char comp(char c) {
    switch (c) {
    case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
    case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
    default: return c;
    }
}

static int cmp_seq_name(const void *a, const void *b) { // stList_sort passes the elements
    const Seq *x = a, *y = b;
    int i = strcmp(x->genome, y->genome);
    return i ? i : strcmp(x->name, y->name);
}

/* a row of a gapless block: [start, start+len) of seq (forward coordinates) */
typedef struct {
    Seq *seq;
    int64_t start, len;
    bool plus;
} Row;

typedef struct {
    Row *rows;
    int n;
    int64_t len;
} GBlock;

typedef struct {
    GBlock *b;
    int64_t n, max;
} GBlocks;

/* rows in a fixed order: by genome, sequence, then position */
static int cmp_row(const void *a, const void *b) {
    const Row *x = a, *y = b;
    int i = strcmp(x->seq->genome, y->seq->genome);
    if (i) return i;
    i = strcmp(x->seq->name, y->seq->name);
    if (i) return i;
    return x->start < y->start ? -1 : x->start > y->start;
}

static void gblocks_add(GBlocks *gs, Row *rows, int n, int64_t len) {
    if (gs->n == gs->max) {
        gs->max = gs->max ? 2 * gs->max : 1024;
        gs->b = st_realloc(gs->b, gs->max * sizeof(GBlock));
    }
    Row *r = st_malloc(n * sizeof(Row));
    memcpy(r, rows, n * sizeof(Row));
    qsort(r, n, sizeof(Row), cmp_row);
    gs->b[gs->n++] = (GBlock){ r, n, len };
}

static void gblocks_free(GBlocks *gs) {
    for (int64_t i = 0; i < gs->n; i++) free(gs->b[i].rows);
    free(gs->b);
}

/* Which bases end up in some block: per sequence, sorted disjoint
 * intervals. Bases between two pieces of a row may only become insertion
 * columns of a merged block if they are in no block (else they would be
 * written twice). */
typedef struct {
    int64_t *iv; // start, end pairs
    int64_t n;
} Cov;

static int cmp_iv(const void *a, const void *b) {
    const int64_t *x = a, *y = b;
    return x[0] < y[0] ? -1 : x[0] > y[0];
}

static stHash *coverage(GBlocks *gs) {
    stHash *h = stHash_construct2(NULL, NULL);
    stHash *cap = stHash_construct2(NULL, NULL);
    for (int64_t i = 0; i < gs->n; i++) {
        for (int j = 0; j < gs->b[i].n; j++) {
            Row *r = &gs->b[i].rows[j];
            Cov *c = stHash_search(h, r->seq);
            if (c == NULL) c = st_calloc(1, sizeof(Cov)), stHash_insert(h, r->seq, c), stHash_insert(cap, r->seq, (void *)0);
            int64_t m = (int64_t)stHash_search(cap, r->seq);
            if (c->n == m) {
                m = m ? 2 * m : 64;
                c->iv = st_realloc(c->iv, 2 * m * sizeof(int64_t));
                stHash_remove(cap, r->seq);
                stHash_insert(cap, r->seq, (void *)m);
            }
            c->iv[2 * c->n] = r->start, c->iv[2 * c->n + 1] = r->start + r->len;
            c->n++;
        }
    }
    stHash_destruct(cap);
    stHashIterator *it = stHash_getIterator(h);
    Seq *k;
    while ((k = stHash_getNext(it)) != NULL) {
        Cov *c = stHash_search(h, k);
        qsort(c->iv, c->n, 2 * sizeof(int64_t), cmp_iv);
        int64_t w = 0;
        for (int64_t i = 0; i < c->n; i++) {
            if (w > 0 && c->iv[2 * i] <= c->iv[2 * (w - 1) + 1]) {
                if (c->iv[2 * i + 1] > c->iv[2 * (w - 1) + 1]) c->iv[2 * (w - 1) + 1] = c->iv[2 * i + 1];
            } else {
                c->iv[2 * w] = c->iv[2 * i], c->iv[2 * w + 1] = c->iv[2 * i + 1], w++;
            }
        }
        c->n = w;
    }
    stHash_destructIterator(it);
    return h;
}

static void coverage_free(stHash *h) {
    stHashIterator *it = stHash_getIterator(h);
    Seq *k;
    while ((k = stHash_getNext(it)) != NULL) {
        Cov *c = stHash_search(h, k);
        free(c->iv), free(c);
    }
    stHash_destructIterator(it);
    stHash_destruct(h);
}

static bool covered(stHash *cov, Seq *s, int64_t a, int64_t b) { // does [a, b) touch a block?
    Cov *c = cov ? stHash_search(cov, s) : NULL;
    if (c == NULL || a >= b) return false;
    int64_t lo = 0, hi = c->n;
    while (lo < hi) { // first interval ending after a
        int64_t mid = (lo + hi) / 2;
        if (c->iv[2 * mid + 1] <= a) lo = mid + 1;
        else hi = mid;
    }
    return lo < c->n && c->iv[2 * lo] < b;
}

/* ------------------------------------------------------------------ */
/* merged (gapped) blocks                                              */

/* rows of merged blocks are in row-strand coordinates (as MAF): on the
 * minus strand, position p is base length-1-p of the forward strand */
typedef struct {
    Seq *seq;
    bool plus;
    int64_t rstart, rend;
    char *text;
    int64_t tlen, tcap;
} MRow;

typedef struct {
    MRow *rows;
    int n, cap;
    int64_t ncols;
} MBlock;

static int64_t row_start(const Row *r) { return r->plus ? r->start : r->seq->length - (r->start + r->len); }

static void mrow_reserve(MRow *r, int64_t n) {
    if (r->tlen + n + 1 > r->tcap) {
        r->tcap = (r->tlen + n + 1) * 2;
        r->text = st_realloc(r->text, r->tcap);
    }
}

static void mrow_gaps(MRow *r, int64_t n) {
    mrow_reserve(r, n);
    memset(r->text + r->tlen, '-', n);
    r->tlen += n;
}

static void mrow_bases(MRow *r, int64_t rpos, int64_t n) { // n bases from row position rpos
    mrow_reserve(r, n);
    Seq *s = r->seq;
    char *t = r->text + r->tlen;
    if (s->dna == NULL || s->dna_length < s->length) memset(t, 'N', n);
    else if (r->plus) memcpy(t, s->dna + rpos, n);
    else for (int64_t i = 0; i < n; i++) t[i] = comp(s->dna[s->length - 1 - (rpos + i)]);
    r->tlen += n;
}

static MRow *mblock_add_row(MBlock *m, Seq *s, bool plus, int64_t rpos) {
    if (m->n == m->cap) {
        m->cap = m->cap ? 2 * m->cap : 8;
        m->rows = st_realloc(m->rows, m->cap * sizeof(MRow));
    }
    MRow *r = &m->rows[m->n++];
    memset(r, 0, sizeof(*r));
    r->seq = s, r->plus = plus, r->rstart = r->rend = rpos;
    mrow_gaps(r, m->ncols);
    return r;
}

static void mblock_clear(MBlock *m) {
    for (int i = 0; i < m->n; i++) free(m->rows[i].text);
    m->n = 0;
    m->ncols = 0;
}

static void mblock_start(MBlock *m, GBlock *g) {
    mblock_clear(m);
    for (int i = 0; i < g->n; i++) {
        MRow *r = mblock_add_row(m, g->rows[i].seq, g->rows[i].plus, row_start(&g->rows[i]));
        mrow_bases(r, r->rstart, g->rows[i].len);
        r->rend += g->rows[i].len;
    }
    m->ncols = g->len;
}

/* Append g to m if every row of g continues a row of m on the same strand
 * (or is of a sequence m does not have), with at most max_gap bases, in no
 * other block, between them; at least two rows must continue. The bases
 * between become insertion columns of their row. one_per_genome (XMFA: one
 * row per genome): a row of a genome m has on another sequence does not
 * start a row of its own, it ends the block. */
static bool mblock_merge(MBlock *m, GBlock *g, int64_t max_gap, stHash *cov, bool one_per_genome) {
    if (m->n == 0) return false;
    int *match = st_malloc(g->n * sizeof(int));
    bool *used = st_calloc(m->n, sizeof(bool));
    int matched = 0;
    bool ok = true;
    for (int i = 0; i < g->n && ok; i++) {
        Row *r = &g->rows[i];
        int64_t rs = row_start(r);
        int best = -1;
        bool same_seq = false;
        for (int k = 0; k < m->n; k++) {
            MRow *x = &m->rows[k];
            if (x->seq != r->seq) {
                if (one_per_genome && strcmp(x->seq->genome, r->seq->genome) == 0) same_seq = true;
                continue;
            }
            same_seq = true;
            if (x->plus != r->plus || used[k] || x->rend > rs || rs - x->rend > max_gap) continue;
            if (rs > x->rend) { // the bases between, forward coordinates
                int64_t a = x->plus ? x->rend : r->seq->length - rs, b = x->plus ? rs : r->seq->length - x->rend;
                if (covered(cov, r->seq, a, b)) continue;
            }
            if (best < 0 || x->rend > m->rows[best].rend) best = k;
        }
        if (best >= 0) used[best] = true, matched++;
        else if (same_seq) ok = false;
        match[i] = best;
    }
    if (ok && matched < (g->n < 2 ? g->n : 2)) ok = false;
    if (ok) {
        for (int i = 0; i < g->n; i++) { // insertions
            if (match[i] < 0) continue;
            MRow *x = &m->rows[match[i]];
            int64_t gap = row_start(&g->rows[i]) - x->rend;
            if (gap <= 0) continue;
            for (int k = 0; k < m->n; k++) {
                if (k == match[i]) mrow_bases(&m->rows[k], m->rows[k].rend, gap);
                else mrow_gaps(&m->rows[k], gap);
            }
            x->rend += gap;
            m->ncols += gap;
        }
        int *of_row = st_malloc((m->n + g->n) * sizeof(int));
        for (int k = 0; k < m->n + g->n; k++) of_row[k] = -1;
        for (int i = 0; i < g->n; i++) {
            if (match[i] < 0) mblock_add_row(m, g->rows[i].seq, g->rows[i].plus, row_start(&g->rows[i])), match[i] = m->n - 1;
            of_row[match[i]] = i;
        }
        for (int k = 0; k < m->n; k++) {
            MRow *x = &m->rows[k];
            if (of_row[k] < 0) mrow_gaps(x, g->len);
            else mrow_bases(x, x->rend, g->len), x->rend += g->len;
        }
        m->ncols += g->len;
        free(of_row);
    }
    free(match), free(used);
    return ok;
}

static int cmp_mrow(const void *a, const void *b) {
    const MRow *x = a, *y = b;
    int i = strcmp(x->seq->genome, y->seq->genome);
    if (i) return i;
    i = strcmp(x->seq->name, y->seq->name);
    if (i) return i;
    int64_t sx = x->plus ? x->rstart : x->seq->length - x->rend, sy = y->plus ? y->rstart : y->seq->length - y->rend;
    return sx < sy ? -1 : sx > sy;
}

static void write_maf_block(FILE *out, MBlock *m) {
    qsort(m->rows, m->n, sizeof(MRow), cmp_mrow);
    fprintf(out, "a\n");
    for (int k = 0; k < m->n; k++) {
        MRow *r = &m->rows[k];
        fprintf(out, "s %s.%s %" PRIi64 " %" PRIi64 " %c %" PRIi64 " %.*s\n", r->seq->genome, r->seq->name, r->rstart,
                r->rend - r->rstart, r->plus ? '+' : '-', r->seq->length, (int)r->tlen, r->text);
    }
    fprintf(out, "\n");
}

/* merge consecutive blocks; write is called on each merged block */
static void merge_blocks(GBlocks *gs, int64_t max_gap, void (*write)(MBlock *, void *), void *arg) {
    stHash *cov = coverage(gs);
    MBlock m;
    memset(&m, 0, sizeof(m));
    for (int64_t i = 0; i < gs->n; i++) {
        if (max_gap >= 0 && mblock_merge(&m, &gs->b[i], max_gap, cov, false)) continue;
        if (m.n > 0) write(&m, arg);
        mblock_start(&m, &gs->b[i]);
    }
    if (m.n > 0) write(&m, arg);
    mblock_clear(&m);
    free(m.rows);
    coverage_free(cov);
}

static void write_maf_cb(MBlock *m, void *arg) { write_maf_block(arg, m); }

/* ------------------------------------------------------------------ */
/* XMFA (Mauve) and backbone                                           */

/* each genome is one sequence in Mauve: its sequences one after the other,
 * in the order of its FASTA */
typedef struct {
    char *name, *file;
    stHash *offset; // Seq* -> offset + 1
    int64_t length;
} XGenome;

typedef struct {
    FILE *out;
    XGenome *g;
    int64_t n;
    stHash *index; // genome name -> index + 1
    int64_t lcbs;
} Xmfa;

static void xmfa_write_cb(MBlock *m, void *arg) {
    Xmfa *x = arg;
    qsort(m->rows, m->n, sizeof(MRow), cmp_mrow);
    for (int k = 0; k < m->n; k++) {
        MRow *r = &m->rows[k];
        int64_t gi = (int64_t)stHash_search(x->index, r->seq->genome) - 1;
        int64_t off = (int64_t)stHash_search(x->g[gi].offset, r->seq) - 1;
        int64_t fs = r->plus ? r->rstart : r->seq->length - r->rend, fe = r->plus ? r->rend : r->seq->length - r->rstart;
        fprintf(x->out, "> %" PRIi64 ":%" PRIi64 "-%" PRIi64 " %c %s\n", gi + 1, off + fs + 1, off + fe, r->plus ? '+' : '-',
                x->g[gi].file);
        for (int64_t i = 0; i < r->tlen; i += 80) fprintf(x->out, "%.*s\n", (int)(r->tlen - i < 80 ? r->tlen - i : 80), r->text + i);
    }
    fprintf(x->out, "=\n");
    x->lcbs++;
}

/* leaf rows only, at most one per genome (the first), blocks of >= 2 rows */
static void xmfa_rows(GBlocks *in, GBlocks *out, Xmfa *x) {
    for (int64_t i = 0; i < in->n; i++) {
        GBlock *b = &in->b[i];
        Row *keep = st_malloc(b->n * sizeof(Row));
        int n = 0;
        for (int j = 0; j < b->n; j++) {
            if (stHash_search(x->index, b->rows[j].seq->genome) == NULL) continue;
            bool dup = false;
            for (int k = 0; k < n; k++) dup |= strcmp(keep[k].seq->genome, b->rows[j].seq->genome) == 0;
            if (!dup) keep[n++] = b->rows[j];
        }
        if (n >= 2) gblocks_add(out, keep, n, b->len);
        free(keep);
    }
}

static void write_backbone(FILE *out, GBlocks *gs, Xmfa *x) {
    for (int64_t gi = 0; gi < x->n; gi++)
        fprintf(out, "%sseq%" PRIi64 "_leftend\tseq%" PRIi64 "_rightend", gi ? "\t" : "", gi, gi);
    fprintf(out, "\n");
    int64_t *l = st_malloc(2 * x->n * sizeof(int64_t));
    for (int64_t i = 0; i < gs->n; i++) {
        memset(l, 0, 2 * x->n * sizeof(int64_t));
        for (int j = 0; j < gs->b[i].n; j++) {
            Row *r = &gs->b[i].rows[j];
            int64_t gi = (int64_t)stHash_search(x->index, r->seq->genome) - 1;
            int64_t off = (int64_t)stHash_search(x->g[gi].offset, r->seq) - 1;
            int64_t sgn = r->plus ? 1 : -1;
            l[2 * gi] = sgn * (off + r->start + 1), l[2 * gi + 1] = sgn * (off + r->start + r->len);
        }
        for (int64_t gi = 0; gi < 2 * x->n; gi++) fprintf(out, "%s%" PRIi64, gi ? "\t" : "", l[gi]);
        fprintf(out, "\n");
    }
    free(l);
}

/* the leaf genomes in Mauve's numbering, with each sequence's offset */
static void xmfa_genomes(Xmfa *x, stList *seqs, const C2hGenome *genomes, int64_t n_genomes) {
    x->index = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, free, NULL);
    stList *names = stList_construct3(0, free);
    if (genomes != NULL) {
        for (int64_t i = 0; i < n_genomes; i++) stList_append(names, stString_copy(genomes[i].name));
    } else { // every genome with a leaf sequence, by name
        for (int64_t i = 0; i < stList_length(seqs); i++) {
            Seq *s = stList_get(seqs, i);
            if (!s->is_leaf) continue;
            if (stList_length(names) == 0 || strcmp(stList_peek(names), s->genome) != 0) stList_append(names, stString_copy(s->genome));
        }
    }
    x->n = stList_length(names);
    x->g = st_calloc(x->n + 1, sizeof(XGenome));
    for (int64_t gi = 0; gi < x->n; gi++) {
        XGenome *g = &x->g[gi];
        g->name = stString_copy(stList_get(names, gi));
        g->file = stString_copy(genomes ? genomes[gi].display : g->name);
        g->offset = stHash_construct2(NULL, NULL);
        stHash_insert(x->index, stString_copy(g->name), (void *)(gi + 1));
        // its sequences: in the FASTA's order if there is one, else by name
        stList *order = stList_construct();
        if (genomes != NULL && genomes[gi].fasta != NULL) {
            FILE *f = fopen(genomes[gi].fasta, "r");
            if (f == NULL) st_errAbort("c2h: cannot read %s", genomes[gi].fasta);
            char *line = NULL;
            size_t cap = 0;
            char *prefix = stString_print("id=%s|", g->name);
            while (getline(&line, &cap, f) > 0) {
                if (line[0] != '>') continue;
                line[strcspn(line, " \t\r\n")] = '\0';
                char *nm = line + 1;
                if (strncmp(nm, prefix, strlen(prefix)) == 0) nm += strlen(prefix);
                for (int64_t i = 0; i < stList_length(seqs); i++) {
                    Seq *s = stList_get(seqs, i);
                    if (strcmp(s->genome, g->name) == 0 && strcmp(s->name, nm) == 0) stList_append(order, s);
                }
            }
            free(prefix), free(line);
            fclose(f);
        } else {
            for (int64_t i = 0; i < stList_length(seqs); i++) {
                Seq *s = stList_get(seqs, i);
                if (strcmp(s->genome, g->name) == 0) stList_append(order, s);
            }
        }
        for (int64_t i = 0; i < stList_length(order); i++) {
            Seq *s = stList_get(order, i);
            stHash_insert(g->offset, s, (void *)(g->length + 1));
            g->length += s->length;
        }
        stList_destruct(order);
    }
    stList_destruct(names);
}

static void xmfa_free(Xmfa *x) {
    for (int64_t gi = 0; gi < x->n; gi++) free(x->g[gi].name), free(x->g[gi].file), stHash_destruct(x->g[gi].offset);
    free(x->g);
    stHash_destruct(x->index);
}

/* ------------------------------------------------------------------ */
/* LCBs (Mauve's locally collinear blocks)                             */

/* Anchors (gapless blocks, at most one row per genome) are chained where
 * they are collinear: b follows a if, in every genome both have, b is the
 * next anchor after a (before it on the minus strand) on the same strand
 * and sequence, in at least two genomes; links must be one to one. As in
 * Mauve's greedy breakpoint elimination, the lightest LCBs (aligned
 * columns) are then dropped while they weigh less than min_weight, their
 * bases becoming unaligned, which lets the LCBs around them join. Mauve
 * drops one at a time; a round here drops every LCB under twice the least
 * weight that is also the lightest among its neighbours (in any genome's
 * order), so the neighbours of a dropped LCB stay for the next round, where
 * they may have joined (as one at a time), and the rounds stay few. */
typedef struct {
    int64_t n_g;     // genomes
    int64_t n;       // anchors
    int64_t *pos;    // [a * n_g + g]: start in the genome's coordinates, -1 if absent
    Row **row;       // [a * n_g + g]
    bool *alive;
    int64_t *len;
} Anchors;

static int64_t *g_sort_pos; // for qsort
static int cmp_by_pos(const void *x, const void *y) {
    int64_t a = g_sort_pos[*(const int64_t *)x], b = g_sort_pos[*(const int64_t *)y];
    return a < b ? -1 : a > b;
}

static void lcb_links(Anchors *A, int64_t *next, int64_t *prev) {
    int64_t n = A->n, G = A->n_g;
    int64_t *rank = st_malloc((n * G + 1) * sizeof(int64_t));
    int64_t **order = st_malloc(G * sizeof(int64_t *));
    int64_t *n_order = st_calloc(G, sizeof(int64_t));
    int64_t *gp = st_malloc((n + 1) * sizeof(int64_t));
    for (int64_t g = 0; g < G; g++) {
        order[g] = st_malloc((n + 1) * sizeof(int64_t));
        for (int64_t a = 0; a < n; a++) {
            gp[a] = A->pos[a * G + g];
            if (A->alive[a] && gp[a] >= 0) order[g][n_order[g]++] = a;
        }
        g_sort_pos = gp;
        qsort(order[g], n_order[g], sizeof(int64_t), cmp_by_pos);
        for (int64_t i = 0; i < n_order[g]; i++) rank[order[g][i] * G + g] = i;
    }
    for (int64_t a = 0; a < n; a++) next[a] = prev[a] = -1;
    int64_t *in = st_calloc(n + 1, sizeof(int64_t));
    for (int64_t a = 0; a < n; a++) {
        if (!A->alive[a]) continue;
        int64_t succ = -1;
        bool unique = true;
        for (int64_t g = 0; g < G && unique; g++) {
            Row *r = A->row[a * G + g];
            if (r == NULL) continue;
            int64_t k = rank[a * G + g] + (r->plus ? 1 : -1);
            if (k < 0 || k >= n_order[g]) continue;
            int64_t b = order[g][k];
            int shared = 0;
            bool ok = true;
            for (int64_t h = 0; h < G && ok; h++) {
                Row *ra = A->row[a * G + h], *rb = A->row[b * G + h];
                if (ra == NULL || rb == NULL) continue;
                shared++;
                int64_t kk = rank[a * G + h] + (ra->plus ? 1 : -1);
                ok = ra->plus == rb->plus && ra->seq == rb->seq && kk >= 0 && kk < n_order[h] && order[h][kk] == b;
            }
            if (!ok || shared < 2) continue;
            if (succ >= 0 && succ != b) unique = false;
            succ = b;
        }
        if (unique && succ >= 0) next[a] = succ, in[succ]++;
    }
    for (int64_t a = 0; a < n; a++)
        if (next[a] >= 0 && in[next[a]] != 1) next[a] = -1;
    for (int64_t a = 0; a < n; a++)
        if (next[a] >= 0) prev[next[a]] = a;
    free(in), free(rank), free(gp);
    for (int64_t g = 0; g < G; g++) free(order[g]);
    free(order), free(n_order);
}

/* the LCBs as lists of anchors in chain order (each list ends with -1) */
static stList *lcb_chains(Anchors *A, int64_t *next, int64_t *prev) {
    stList *chains = stList_construct3(0, free);
    bool *seen = st_calloc(A->n + 1, sizeof(bool));
    for (int pass = 0; pass < 2; pass++) { // heads first; then anything left (cycles, cut at an arbitrary anchor)
        for (int64_t a = 0; a < A->n; a++) {
            if (!A->alive[a] || seen[a] || (pass == 0 && prev[a] >= 0)) continue;
            // (a cycle: it ends where it started, a is not seen yet while counting)
            int64_t k = 0;
            for (int64_t b = a; b >= 0 && !seen[b] && (k == 0 || b != a); b = next[b]) k++;
            int64_t *c = st_malloc((k + 1) * sizeof(int64_t));
            k = 0;
            for (int64_t b = a; b >= 0 && !seen[b]; b = next[b]) c[k++] = b, seen[b] = true;
            c[k] = -1;
            stList_append(chains, c);
        }
    }
    free(seen);
    return chains;
}

static int64_t chain_weight(Anchors *A, int64_t *c) {
    int64_t w = 0;
    for (int64_t k = 0; c[k] >= 0; k++) w += A->len[c[k]];
    return w;
}

/* local_min[i] = false where chain i has a lighter neighbour: a chain next
 * to it in some genome's order of the alive anchors */
static void lcb_neighbours_min(Anchors *A, const int64_t *cid, const int64_t *w, bool *local_min) {
    int64_t n = A->n, G = A->n_g;
    int64_t *order = st_malloc((n + 1) * sizeof(int64_t)), *gp = st_malloc((n + 1) * sizeof(int64_t));
    for (int64_t g = 0; g < G; g++) {
        int64_t m = 0;
        for (int64_t a = 0; a < n; a++) {
            gp[a] = A->pos[a * G + g];
            if (A->alive[a] && gp[a] >= 0) order[m++] = a;
        }
        g_sort_pos = gp;
        qsort(order, m, sizeof(int64_t), cmp_by_pos);
        for (int64_t k = 1; k < m; k++) {
            int64_t i = cid[order[k - 1]], j = cid[order[k]];
            if (i == j) continue;
            if (w[j] < w[i] || (w[j] == w[i] && j < i)) local_min[i] = false;
            else local_min[j] = false;
        }
    }
    free(order), free(gp);
}

static stList *compute_lcbs(Anchors *A, int64_t min_weight) {
    int64_t *next = st_malloc((A->n + 1) * sizeof(int64_t)), *prev = st_malloc((A->n + 1) * sizeof(int64_t));
    for (;;) {
        lcb_links(A, next, prev);
        stList *chains = lcb_chains(A, next, prev);
        int64_t worst_w = INT64_MAX;
        for (int64_t i = 0; i < stList_length(chains); i++) {
            int64_t w = chain_weight(A, stList_get(chains, i));
            if (w < worst_w) worst_w = w;
        }
        if (worst_w >= min_weight || stList_length(chains) <= 1) {
            free(next), free(prev);
            return chains;
        }
        // drop the LCBs under twice the least weight that are the lightest
        // of their neighbours (ties broken by index: the least is one)
        int64_t cut = worst_w * 2 > worst_w + 1 ? worst_w * 2 : worst_w + 1;
        if (cut > min_weight) cut = min_weight;
        int64_t nc = stList_length(chains);
        int64_t *w = st_malloc((nc + 1) * sizeof(int64_t)), *cid = st_malloc((A->n + 1) * sizeof(int64_t));
        bool *local_min = st_malloc((nc + 1) * sizeof(bool));
        for (int64_t i = 0; i < nc; i++) {
            int64_t *c = stList_get(chains, i);
            w[i] = chain_weight(A, c), local_min[i] = true;
            for (int64_t k = 0; c[k] >= 0; k++) cid[c[k]] = i;
        }
        lcb_neighbours_min(A, cid, w, local_min);
        for (int64_t i = 0; i < nc; i++) {
            if (w[i] >= cut || !local_min[i]) continue;
            int64_t *c = stList_get(chains, i);
            for (int64_t k = 0; c[k] >= 0; k++) A->alive[c[k]] = false;
        }
        free(w), free(cid), free(local_min);
        stList_destruct(chains);
    }
}

/* ------------------------------------------------------------------ */
/* writing                                                             */

void c2h_maf_write(C2hLevel *levels, int64_t n_levels, const C2hOutput *opt) {
    Model m;
    m.seqs = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, free, NULL);
    for (int64_t i = 0; i < n_levels; i++) {
        stSet *ogs = stSet_construct3(stHash_stringKey, stHash_stringEqualKey, NULL);
        for (int64_t j = 0; j < levels[i].n_outgroups; j++) stSet_insert(ogs, levels[i].outgroups[j]);
        stList *order = stList_construct(), *names = stList_construct3(0, free);
        read_level(&m, levels[i].c2h_path, ogs, order, names);
        if (levels[i].fasta_path != NULL) read_fasta(levels[i].fasta_path, order, names);
        stList_destruct(order);
        stList_destruct(names);
        stSet_destruct(ogs);
    }

    // all sequences, in name order (deterministic output)
    stList *seqs = stHash_getValues(m.seqs);
    stList_sort(seqs, (int (*)(const void *, const void *))cmp_seq_name);
    for (int64_t i = 0; i < stList_length(seqs); i++) {
        Seq *s = stList_get(seqs, i);
        if (s->n_ups > 1) qsort(s->ups, s->n_ups, sizeof(UpMap), cmp_up);
    }

    // map every sequence that is written (leaves; ancestors too if asked) up
    Pieces ps = { NULL, 0, 0 };
    for (int64_t i = 0; i < stList_length(seqs); i++) {
        Seq *s = stList_get(seqs, i);
        if (!s->is_leaf && !opt->include_ancestors) continue;
        map_up(&ps, s, 0, s, 0, s->length, true, 0);
    }
    // order of top sequences: their position in the sorted list
    stHash *rank = stHash_construct();
    for (int64_t i = 0; i < stList_length(seqs); i++) stHash_insert(rank, stList_get(seqs, i), (void *)(i + 1));
    // sort by (top rank, top_start)
    {
        // stable, rank-aware sort
        int64_t *ranks = st_malloc(ps.n * sizeof(int64_t));
        int64_t *idx = st_malloc(ps.n * sizeof(int64_t));
        for (int64_t i = 0; i < ps.n; i++) ranks[i] = (int64_t)stHash_search(rank, ps.p[i].top), idx[i] = i;
        // simple merge sort on idx by (rank, top_start, original index)
        int64_t *tmp = st_malloc(ps.n * sizeof(int64_t));
        for (int64_t width = 1; width < ps.n; width *= 2) {
            for (int64_t lo = 0; lo < ps.n; lo += 2 * width) {
                int64_t mid = lo + width < ps.n ? lo + width : ps.n, hi = lo + 2 * width < ps.n ? lo + 2 * width : ps.n;
                int64_t a = lo, b = mid, k = lo;
                while (a < mid && b < hi) {
                    Piece *x = &ps.p[idx[a]], *y = &ps.p[idx[b]];
                    bool take_b = ranks[idx[b]] < ranks[idx[a]] ||
                                  (ranks[idx[b]] == ranks[idx[a]] && y->top_start < x->top_start);
                    tmp[k++] = take_b ? idx[b++] : idx[a++];
                }
                while (a < mid) tmp[k++] = idx[a++];
                while (b < hi) tmp[k++] = idx[b++];
            }
            memcpy(idx, tmp, ps.n * sizeof(int64_t));
        }
        Piece *sorted = st_malloc((ps.n ? ps.n : 1) * sizeof(Piece));
        for (int64_t i = 0; i < ps.n; i++) sorted[i] = ps.p[idx[i]];
        free(ps.p);
        ps.p = sorted;
        free(tmp);
        free(idx);
        free(ranks);
    }

    // sweep each top sequence: one gapless block wherever the set of
    // sequences aligned to it changes
    GBlocks gs = { NULL, 0, 0 };
    stList *active = stList_construct();
    Row *rows = NULL;
    int64_t max_rows = 0;
    for (int64_t i = 0; i < ps.n;) {
        Seq *top = ps.p[i].top;
        int64_t j = i;
        while (j < ps.n && ps.p[j].top == top) j++;
        if (opt->only_top != NULL && strcmp(top->genome, opt->only_top) != 0) { i = j; continue; }
        int64_t nb = 2 * (j - i);
        int64_t *bp = st_malloc(nb * sizeof(int64_t));
        for (int64_t k = i; k < j; k++) {
            bp[2 * (k - i)] = ps.p[k].top_start;
            bp[2 * (k - i) + 1] = ps.p[k].top_start + ps.p[k].length;
        }
        qsort(bp, nb, sizeof(int64_t), cmp64);
        int64_t next = i;
        for (int64_t b = 0; b + 1 < nb; b++) {
            int64_t x = bp[b], y = bp[b + 1];
            if (x == y) continue;
            for (int64_t a = stList_length(active) - 1; a >= 0; a--) {
                Piece *p = stList_get(active, a);
                if (p->top_start + p->length <= x) stList_remove(active, a);
            }
            while (next < j && ps.p[next].top_start <= x) {
                if (ps.p[next].top_start + ps.p[next].length > x) stList_append(active, &ps.p[next]);
                next++;
            }
            int64_t n_rows = stList_length(active);
            if (n_rows < 2) continue; // nothing aligned here
            if (n_rows > max_rows) {
                max_rows = n_rows;
                rows = st_realloc(rows, max_rows * sizeof(Row));
            }
            for (int64_t a = 0; a < n_rows; a++) {
                Piece *p = stList_get(active, a);
                // [x, y) of the top is [s, s+len) of the piece's sequence
                int64_t s = p->same_strand ? p->start + (x - p->top_start) : p->start + (p->top_start + p->length - y);
                rows[a] = (Row){ p->seq, s, y - x, p->same_strand };
            }
            gblocks_add(&gs, rows, n_rows, y - x);
        }
        while (stList_length(active) > 0) stList_pop(active);
        free(bp);
        i = j;
    }
    free(rows);
    stList_destruct(active);
    free(ps.p);
    stHash_destruct(rank);

    if (opt->maf != NULL) {
        fprintf(opt->maf, "##maf version=1 scoring=N/A\n# icactus\n\n");
        merge_blocks(&gs, opt->max_gap, write_maf_cb, opt->maf);
    }
    if (opt->xmfa != NULL || opt->backbone != NULL) {
        Xmfa x;
        memset(&x, 0, sizeof(x));
        xmfa_genomes(&x, seqs, opt->genomes, opt->n_genomes);
        GBlocks xs = { NULL, 0, 0 };
        xmfa_rows(&gs, &xs, &x);
        // anchors in each genome's coordinates; LCBs by breakpoint elimination
        Anchors A;
        A.n_g = x.n, A.n = xs.n;
        A.pos = st_malloc((A.n * A.n_g + 1) * sizeof(int64_t));
        A.row = st_calloc(A.n * A.n_g + 1, sizeof(Row *));
        A.alive = st_malloc((A.n + 1) * sizeof(bool));
        A.len = st_malloc((A.n + 1) * sizeof(int64_t));
        for (int64_t a = 0; a < A.n; a++) {
            A.alive[a] = true, A.len[a] = xs.b[a].len;
            for (int64_t g = 0; g < A.n_g; g++) A.pos[a * A.n_g + g] = -1;
            for (int j = 0; j < xs.b[a].n; j++) {
                Row *r = &xs.b[a].rows[j];
                int64_t g = (int64_t)stHash_search(x.index, r->seq->genome) - 1;
                A.pos[a * A.n_g + g] = (int64_t)stHash_search(x.g[g].offset, r->seq) - 1 + r->start;
                A.row[a * A.n_g + g] = r;
            }
        }
        stList *chains = compute_lcbs(&A, opt->lcb_min_weight);
        // the LCBs' anchors, in chain order, and the bases they hold
        GBlocks kept = { NULL, 0, 0 };
        bool *chain_end = st_calloc(xs.n + 1, sizeof(bool));
        for (int64_t i = 0; i < stList_length(chains); i++) {
            int64_t *c = stList_get(chains, i);
            for (int64_t k = 0; c[k] >= 0; k++) {
                gblocks_add(&kept, xs.b[c[k]].rows, xs.b[c[k]].n, xs.b[c[k]].len);
                chain_end[kept.n - 1] = c[k + 1] < 0;
            }
        }
        if (opt->xmfa != NULL) {
            x.out = opt->xmfa;
            fprintf(x.out, "#FormatVersion Mauve1\n");
            for (int64_t gi = 0; gi < x.n; gi++)
                fprintf(x.out, "#Sequence%" PRIi64 "File\t%s\n#Sequence%" PRIi64 "Format\tFastA\n", gi + 1, x.g[gi].file, gi + 1);
            if (opt->backbone_name) fprintf(x.out, "#BackboneFile\t%s\n", opt->backbone_name);
            stHash *cov = coverage(&kept);
            MBlock m;
            memset(&m, 0, sizeof(m));
            for (int64_t i = 0; i < kept.n; i++) {
                if (m.n == 0 || !mblock_merge(&m, &kept.b[i], INT64_MAX / 4, cov, true)) {
                    if (m.n > 0) xmfa_write_cb(&m, &x);
                    mblock_start(&m, &kept.b[i]);
                }
                if (chain_end[i]) xmfa_write_cb(&m, &x), mblock_clear(&m);
            }
            if (m.n > 0) xmfa_write_cb(&m, &x);
            mblock_clear(&m);
            free(m.rows);
            coverage_free(cov);
        }
        if (opt->backbone != NULL) write_backbone(opt->backbone, &kept, &x);
        if (opt->n_lcbs) *opt->n_lcbs = x.lcbs;
        gblocks_free(&kept);
        free(chain_end);
        stList_destruct(chains);
        free(A.pos), free(A.row), free(A.alive), free(A.len);
        gblocks_free(&xs);
        xmfa_free(&x);
    }
    gblocks_free(&gs);

    for (int64_t i = 0; i < stList_length(seqs); i++) {
        Seq *s = stList_get(seqs, i);
        free(s->genome);
        free(s->name);
        free(s->dna);
        free(s->ups);
        free(s);
    }
    stList_destruct(seqs);
    stHash_destruct(m.seqs);
}

/* ------------------------------------------------------------------ */
/* subcommand                                                          */

static void c2h_usage(void) {
    fprintf(stderr,
            "Usage: icactus c2h2maf [options] LEVEL...\n"
            "Compose cactus_consolidated outputs into one MAF (and/or Mauve XMFA).\n"
            "LEVEL is a .c2h file, optionally followed by @og1,og2,... (the level's\n"
            "outgroups, which are skipped); its sequences are read from LEVEL.fa if present.\n"
            "  -o FILE         MAF output (default: standard output unless --xmfa)\n"
            "  --ancestors     include ancestral genomes as rows\n"
            "  --root GENOME   only alignments that reach GENOME (as hal2maf --refGenome GENOME)\n"
            "  --maxGap N      merge collinear blocks across up to N unaligned bases per\n"
            "                  row (default 100; -1: gapless blocks)\n"
            "  --xmfa FILE     also write Mauve XMFA (leaf genomes), and FILE.backbone\n"
            "  --lcbMinWeight N  XMFA blocks (LCBs) of fewer aligned columns are dropped,\n"
            "                  as Mauve's breakpoint elimination (default 1000)\n");
}

int c2h2maf_main(int argc, char *argv[]) {
    const char *out_path = NULL, *xmfa_path = NULL;
    C2hOutput opt;
    memset(&opt, 0, sizeof(opt));
    opt.max_gap = 100;
    opt.lcb_min_weight = 1000;
    stList *levels = stList_construct();
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "-o") == 0 && i + 1 < argc) out_path = argv[++i];
        else if (strcmp(argv[i], "--ancestors") == 0) opt.include_ancestors = true;
        else if (strcmp(argv[i], "--root") == 0 && i + 1 < argc) opt.only_top = argv[++i];
        else if (strcmp(argv[i], "--maxGap") == 0 && i + 1 < argc) opt.max_gap = atoll(argv[++i]);
        else if (strcmp(argv[i], "--lcbMinWeight") == 0 && i + 1 < argc) opt.lcb_min_weight = atoll(argv[++i]);
        else if (strcmp(argv[i], "--xmfa") == 0 && i + 1 < argc) xmfa_path = argv[++i];
        else if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) { c2h_usage(); return 0; }
        else stList_append(levels, argv[i]);
    }
    if (stList_length(levels) == 0) { c2h_usage(); return 1; }
    int64_t n = stList_length(levels);
    C2hLevel *lv = st_calloc(n, sizeof(C2hLevel));
    for (int64_t i = 0; i < n; i++) {
        char *a = stString_copy(stList_get(levels, i));
        char *at = strchr(a, '@');
        if (at != NULL) {
            *at = '\0';
            stList *ogs = stString_splitByString(at + 1, ",");
            lv[i].n_outgroups = 0;
            lv[i].outgroups = st_malloc((stList_length(ogs) + 1) * sizeof(char *));
            for (int64_t j = 0; j < stList_length(ogs); j++)
                if (((char *)stList_get(ogs, j))[0]) lv[i].outgroups[lv[i].n_outgroups++] = stList_get(ogs, j);
        }
        lv[i].c2h_path = a;
        char *fa = stString_print("%s.fa", a);
        FILE *t = fopen(fa, "r");
        if (t) fclose(t), lv[i].fasta_path = fa;
        else free(fa);
    }
    if (out_path) {
        opt.maf = fopen(out_path, "w");
        if (opt.maf == NULL) st_errAbort("cannot write %s", out_path);
    } else if (!xmfa_path) {
        opt.maf = stdout;
    }
    char *bb_path = NULL;
    if (xmfa_path) {
        opt.xmfa = fopen(xmfa_path, "w");
        bb_path = stString_print("%s.backbone", xmfa_path);
        opt.backbone = fopen(bb_path, "w");
        if (opt.xmfa == NULL || opt.backbone == NULL) st_errAbort("cannot write %s", xmfa_path);
        opt.backbone_name = bb_path;
    }
    c2h_maf_write(lv, n, &opt);
    if (out_path) fclose(opt.maf);
    if (opt.xmfa) fclose(opt.xmfa), fclose(opt.backbone);
    free(bb_path);
    return 0;
}
