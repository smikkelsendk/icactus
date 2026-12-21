/*
 * pairalign: local alignment of two sets of DNA sequences, the way Cactus
 * uses lastz, in this process. Spaced seeds find what diverged sequence still
 * shares; x-drop extension of their hits gives HSPs; y-drop gapped
 * extension of the best HSPs gives the alignments, scored as lastz scores
 * (HOXD70, gaps 400 + 30 per base, anything but ACGT -100).
 *
 *   icactus pairalign TARGET.fa QUERY.fa [lastz-style options] > out.paf
 *
 * 1. seeds: the 12of19 seed (1110100110010101111) at every step-th target
 *    position, upper case ACGT only (lower case is soft-masked: not seeded,
 *    but aligned), indexed by its 24-bit key; every query position on both
 *    strands is looked up, and (unless --notransition) so are its 12
 *    one-transition variants (lastz's default, T=1).
 * 2. HSPs: each hit is extended without gaps both ways until the score
 *    falls xdrop below its best; hits on a diagonal inside an earlier
 *    extension are skipped. Extensions scoring hspthresh or more are HSPs.
 * 3. alignments: HSPs in order of score, each anchored (as lastz) at the
 *    middle of its best 31 columns; an anchor not already on an alignment is
 *    extended with affine gaps from that point, both ways, until the score
 *    falls ydrop below its best (trimmed to the best cell; a row reaches at
 *    most one column past the last). Earlier alignments are walls the
 *    extension cannot cross (as lastz's bounding segments), so no region is
 *    aligned twice. Those scoring gappedthresh or more are written as PAF,
 *    with lastz's columns (=/X/I/D cigar, AS:i: score). As BLAST
 *    (BlastIntervalTreeContainsHSP), an HSP inside the box of an alignment
 *    kept of at least its score is not extended (--nocontain: it is): on
 *    the test pairs this cut lastz's ~20% extra alignments, for precision
 *    a little above lastz's at the same recall.
 *
 * Without lastz's entropy adjustment of HSP scores and its --queryhspbest.
 * PAIRALIGN_STATS=1 prints the work done by each stage.
 *
 * Options as lastz's: --step=N (1) --hspthresh=S (3000) --gappedthresh=S
 * (hspthresh) --xdrop=S (910) --ydrop=S (9400) --notransition
 * --maxwordcount=N (seeds of more target hits than N are ignored; 0: no
 * limit, the default); --ambiguous=, --queryhspbest=, --format= are
 * accepted and ignored. --threads=N (1): query records' strands are searched
 * at once, in up to N threads; the output is the same in any number. File
 * names may carry lastz's [actions] (ignored: every record is used, named up
 * to its first blank).
 */
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>


/* the work done (printed with PAIRALIGN_STATS set): counted per thread, as
 * pairalign runs in threads of icactus, and summed per run */
typedef struct {
    int64_t ext, cells, hsps;
    double t_hsp, t_gapped;
} Stats;
static __thread Stats pa_stat;
#define stat_ext pa_stat.ext
#define stat_cells pa_stat.cells
#define stat_hsps pa_stat.hsps
#define stat_t_hsp pa_stat.t_hsp
#define stat_t_gapped pa_stat.t_gapped
#include <pthread.h>
#include <time.h>
static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

/* ------------------------------------------------------------------ */
/* sequences                                                           */

/* base codes: 0-3 ACGT, 4 anything else; | 8 when lower case */
enum { BASE_N = 4, LOWER = 8 };

typedef struct {
    char *name;
    int64_t off, len; // in the concatenation
} Rec;

typedef struct {
    uint8_t *s; // all records, concatenated
    int64_t n, cap;
    Rec *recs;
    int64_t nrec, rcap;
} SeqSet;

static void *xrealloc(void *p, size_t n) {
    p = realloc(p, n ? n : 1);
    if (p == NULL) {
        fprintf(stderr, "pairalign: out of memory\n");
        exit(1);
    }
    return p;
}

static uint8_t code_of(int c) {
    switch (c) {
    case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3;
    case 'a': return 0 | LOWER; case 'c': return 1 | LOWER; case 'g': return 2 | LOWER; case 't': return 3 | LOWER;
    default: return (c >= 'a' && c <= 'z') ? (BASE_N | LOWER) : BASE_N;
    }
}

static void read_seqs(SeqSet *ss, const char *arg) {
    char *path = strdup(arg), *br = strchr(path, '[');
    if (br) *br = '\0';
    FILE *f = fopen(path, "r");
    if (f == NULL) {
        fprintf(stderr, "pairalign: cannot read %s\n", path);
        exit(1);
    }
    char *line = NULL;
    size_t lcap = 0;
    ssize_t len;
    while ((len = getline(&line, &lcap, f)) > 0) {
        if (line[0] == '>') {
            if (ss->nrec == ss->rcap) ss->recs = xrealloc(ss->recs, (ss->rcap = ss->rcap * 2 + 16) * sizeof(Rec));
            line[strcspn(line, " \t\r\n")] = '\0';
            ss->recs[ss->nrec].name = strdup(line + 1);
            ss->recs[ss->nrec].off = ss->n;
            ss->recs[ss->nrec].len = 0;
            ss->nrec++;
            continue;
        }
        if (ss->nrec == 0) continue;
        if (ss->n + len > ss->cap) ss->s = xrealloc(ss->s, ss->cap = (ss->n + len) * 2);
        for (ssize_t i = 0; i < len; i++) {
            char c = line[i];
            if (c == '\n' || c == '\r' || c == ' ' || c == '\t') continue;
            ss->s[ss->n++] = code_of(c);
            ss->recs[ss->nrec - 1].len++;
        }
    }
    free(line);
    fclose(f);
    free(path);
}

static int64_t rec_of(const SeqSet *ss, int64_t pos) { // the record holding pos
    int64_t lo = 0, hi = ss->nrec - 1;
    while (lo < hi) {
        int64_t mid = (lo + hi + 1) / 2;
        if (ss->recs[mid].off <= pos) lo = mid;
        else hi = mid - 1;
    }
    return lo;
}

/* ------------------------------------------------------------------ */
/* scoring                                                             */

static const int32_t HOXD70[4][4] = {
    { 91, -114, -31, -123 }, { -114, 100, -125, -31 }, { -31, -125, 100, -114 }, { -123, -31, -114, 91 } };
enum { GAP_OPEN = 400, GAP_EXTEND = 30, AMBIGUOUS = -100 };

static inline int32_t sub_score(uint8_t x, uint8_t y) {
    x &= 7, y &= 7;
    return x < 4 && y < 4 ? HOXD70[x][y] : AMBIGUOUS;
}

/* ------------------------------------------------------------------ */
/* seeds                                                               */

static const char *SEED = "1110100110010101111";
enum { SEED_SPAN = 19, SEED_WEIGHT = 12 };
static const int care[SEED_WEIGHT] = { 0, 1, 2, 4, 7, 8, 11, 13, 15, 16, 17, 18 }; // the 1s of SEED

/* the key of the seed at s (upper case ACGT at every care position), or -1 */
static inline int64_t seed_key(const uint8_t *s) {
    uint32_t key = 0;
    for (int k = 0; k < SEED_WEIGHT; k++) {
        uint8_t c = s[care[k]];
        if (c > 3) return -1;
        key |= (uint32_t)c << (2 * k);
    }
    return key;
}

/* the target positions of each key, in order: those of key k are
 * pos[start[k] .. start[k + 1]), a table of every key (64 MB: one memory
 * access a lookup, where a hash table took three) */
enum { NKEYS = 1 << (2 * SEED_WEIGHT) };

typedef struct {
    uint32_t *start; // NKEYS + 1
    uint32_t *pos;
} SeedIndex;

static void index_build(SeedIndex *ix, const SeqSet *t, int step, int64_t max_count) {
    uint32_t *start = calloc(NKEYS + 1, sizeof(uint32_t));
    if (start == NULL) {
        fprintf(stderr, "pairalign: out of memory\n");
        exit(1);
    }
    for (int pass = 0; pass < 2; pass++) {
        for (int64_t r = 0; r < t->nrec; r++) {
            const Rec *rec = &t->recs[r];
            for (int64_t p = 0; p + SEED_SPAN <= rec->len; p += step) {
                int64_t key = seed_key(t->s + rec->off + p);
                if (key < 0) continue;
                if (pass == 0) start[key + 1]++;
                else if (start[key + 1] != UINT32_MAX) ix->pos[start[key + 1]++] = (uint32_t)(rec->off + p);
            }
        }
        if (pass == 0) { // counts -> where each key's positions go (in start[key + 1])
            uint64_t total = 0;
            for (int64_t k = 0; k < NKEYS; k++) {
                uint32_t c = start[k + 1];
                // keys too common (--maxwordcount) are not used: marked
                if (max_count > 0 && (int64_t)c > max_count) start[k + 1] = UINT32_MAX;
                else start[k + 1] = (uint32_t)total, total += c;
            }
            ix->pos = xrealloc(NULL, total * sizeof(uint32_t));
        }
    }
    // start[k + 1] is now the end of key k: as the start of k + 1
    uint32_t end = 0;
    for (int64_t k = 0; k <= NKEYS; k++) {
        if (start[k] == UINT32_MAX) start[k] = end; // an unused key: empty
        end = start[k];
    }
    ix->start = start;
}

/* ------------------------------------------------------------------ */
/* gapped y-drop extension                                             */

/* one direction from an anchor: a (target, rows) and b (query, columns) are
 * read as a0[i * dir] for i < alen (and b alike); the alignment of a[0..bi)
 * with b[0..bj) of best score, and its operations in order from the anchor */
typedef struct {
    char *ops; // 'M', 'I' (b only), 'D' (a only)
    int64_t n, cap;
} Ops;

static void ops_push(Ops *o, char c) {
    if (o->n == o->cap) o->ops = xrealloc(o->ops, o->cap = o->cap * 2 + 1024);
    o->ops[o->n++] = c;
}

typedef struct {
    int32_t h, f; // the best score of a cell, and of those ending in a gap in b
} HF;

typedef struct {
    // per row: window [lo, hi) and where its traceback bytes start
    int64_t *lo, *hi, *off;
    int64_t rcap;
    uint8_t *tb;
    int64_t tbn, tbcap;
    HF *P, *N; // previous and current row, indexed j - lo
    int64_t wcap;
} Dp;

#define NEG_INF (INT32_MIN / 2)

enum { TB_DIAG = 0, TB_E = 1, TB_F = 2, TB_START = 3, TB_E_EXT = 4, TB_F_EXT = 8 };

static void dp_row_room(Dp *d, int64_t rows) {
    if (rows <= d->rcap) return;
    d->rcap = rows * 2;
    d->lo = xrealloc(d->lo, d->rcap * sizeof(int64_t));
    d->hi = xrealloc(d->hi, d->rcap * sizeof(int64_t));
    d->off = xrealloc(d->off, d->rcap * sizeof(int64_t));
}

static void dp_width_room(Dp *d, int64_t w) {
    if (w <= d->wcap) return;
    d->wcap = w * 2;
    d->P = xrealloc(d->P, d->wcap * sizeof(HF));
    d->N = xrealloc(d->N, d->wcap * sizeof(HF));
}

static void dp_tb_room(Dp *d, int64_t n) {
    if (d->tbn + n <= d->tbcap) return;
    d->tbcap = (d->tbn + n) * 2;
    d->tb = xrealloc(d->tb, d->tbcap);
}

/* The aligned pairs of the alignments so far (of one query strand): per
 * target position, a list of the query positions aligned to it (in a pool;
 * a position's list is valid when stamped with the current generation). As
 * lastz, a new extension may not cross these (they are walls), and an HSP
 * whose anchor is one of them is not extended. */
typedef struct {
    int64_t *head;   // per target position: first pool entry, -1: none
    uint32_t *stamp; // per target position
    uint32_t gen;
    int64_t *next;   // pool: next entry of the same position
    int32_t *q;      // pool: query position
    int64_t n, cap;
} Occ;

static inline void occ_add(Occ *o, int64_t t, int64_t q) {
    if (o->stamp[t] != o->gen) o->stamp[t] = o->gen, o->head[t] = -1;
    if (o->n == o->cap) {
        o->cap = o->cap * 2 + 65536;
        o->next = xrealloc(o->next, o->cap * sizeof(int64_t));
        o->q = xrealloc(o->q, o->cap * sizeof(int32_t));
    }
    o->q[o->n] = (int32_t)q, o->next[o->n] = o->head[t], o->head[t] = o->n++;
}

static inline int64_t occ_first(const Occ *o, int64_t t) { return o->stamp[t] == o->gen ? o->head[t] : -1; }

static inline bool occ_has(const Occ *o, int64_t t, int64_t q) {
    for (int64_t e = occ_first(o, t); e >= 0; e = o->next[e])
        if (o->q[e] == q) return true;
    return false;
}

/* where an extension's cells are: row i (from 1) is target position
 * t0 + (i - 1) * tdir, column j query position q0 + (j - 1) * qdir */
typedef struct {
    const Occ *occ;
    int64_t t0, q0;
    int tdir, qdir;
} Place;

/* the score of every pair of base codes (case ignored), as a table */
static __thread int32_t SUB[16][16];

static void sub_init(void) {
    for (int x = 0; x < 16; x++)
        for (int y = 0; y < 16; y++) SUB[x][y] = sub_score((uint8_t)x, (uint8_t)y);
}

/* returns the best score; *bi, *bj its end; ops appended (from the anchor
 * outwards). a and b are read forwards (a reversed copy for the leftward
 * extension). At most max_rows rows: the caller goes on from the end when it
 * is that far. */
static int32_t extend(Dp *d, const uint8_t *a, int64_t alen, const uint8_t *b, int64_t blen, int32_t ydrop,
                      int64_t max_rows, const Place *pl, int64_t *bi, int64_t *bj, Ops *ops) {
    if (alen > max_rows) alen = max_rows;
    const int32_t O = GAP_OPEN, X = GAP_EXTEND, OX = GAP_OPEN + GAP_EXTEND;
    int32_t best = 0, floor = -ydrop;
    int64_t best_i = 0, best_j = 0;
    d->tbn = 0;
    dp_row_room(d, alen + 1);
    // row 0: gaps in a only. Rows are kept padded: H[0] and H[w + 1] are
    // -inf, H[k + 1] is column plo + k.
    int64_t hi0 = 1;
    while (hi0 <= blen && -(O + X * hi0) >= floor) hi0++;
    dp_width_room(d, hi0 + 2);
    dp_tb_room(d, hi0);
    d->lo[0] = 0, d->off[0] = 0;
    d->P[0] = (HF){ NEG_INF, NEG_INF };
    for (int64_t j = 0; j < hi0; j++) {
        d->P[j + 1] = (HF){ j == 0 ? 0 : -(O + X * (int32_t)j), NEG_INF };
        d->tb[d->tbn++] = j == 0 ? TB_START : (TB_E | (j > 1 ? TB_E_EXT : 0));
    }
    d->P[hi0 + 1] = (HF){ NEG_INF, NEG_INF };
    int64_t plo = 0, phi = hi0, i;
    for (i = 1; i <= alen; i++) {
        const int32_t *sub = SUB[a[i - 1]];
        int64_t lo = plo, hi_max = phi + 1 > blen + 1 ? blen + 1 : phi + 1;
        // earlier alignments are walls, as in lastz: one left of the anchor's
        // diagonal (column i) cuts the row off up to it, one right of it from it
        {
            int64_t tt = pl->t0 + (i - 1) * pl->tdir;
            const Occ *o = pl->occ;
            for (int64_t e = occ_first(o, tt); e >= 0; e = o->next[e]) {
                int64_t col = ((int64_t)o->q[e] - pl->q0) * pl->qdir + 1;
                if (col <= i) {
                    if (col + 1 > lo) lo = col + 1;
                } else if (col < hi_max) hi_max = col;
            }
        }
        int64_t room = hi_max - lo + 2;
        dp_width_room(d, room);
        dp_tb_room(d, room);
        d->off[i] = d->tbn, d->lo[i] = lo;
        const HF *Pp = d->P - plo; // Pp[j + 1]: column j of the last row
        HF *Nn = d->N - lo;        // Nn[j + 1]: column j of this one
        uint8_t *tb = d->tb + d->tbn - lo;
        int32_t E = NEG_INF, Hleft = NEG_INF;
        int64_t j = lo;
        if (j == 0) { // column 0: only a gap in b (F) reaches it
            int32_t hu = Pp[1].h, fu = Pp[1].f;
            int32_t f_ext = fu - X, f_open = hu - OX;
            uint8_t t = f_ext >= f_open ? TB_F_EXT : 0;
            int32_t F = f_ext >= f_open ? f_ext : f_open;
            if (F < floor) F = NEG_INF;
            Nn[1] = (HF){ F, F };
            tb[0] = t | TB_F;
            if (F > best) best = F, best_i = i, best_j = 0, floor = best - ydrop;
            Hleft = F;
            j = 1;
        }
        for (; j < hi_max; j++) {
            int32_t hd = Pp[j].h, hu = Pp[j + 1].h, fu = Pp[j + 1].f;
            int32_t e_ext = E - X, e_open = Hleft - OX;
            uint8_t t = e_ext >= e_open ? TB_E_EXT : 0;
            E = e_ext >= e_open ? e_ext : e_open;
            int32_t f_ext = fu - X, f_open = hu - OX;
            t |= f_ext >= f_open ? TB_F_EXT : 0;
            int32_t F = f_ext >= f_open ? f_ext : f_open;
            int32_t H = hd + sub[b[j - 1]];
            uint8_t src = TB_DIAG;
            src = E > H ? TB_E : src;
            H = E > H ? E : H;
            src = F > H ? TB_F : src;
            H = F > H ? F : H;
            // H >= E, F: a cell is alive while H is
            H = H < floor ? NEG_INF : H;
            E = E < floor ? NEG_INF : E;
            F = F < floor ? NEG_INF : F;
            Nn[j + 1] = (HF){ H, F };
            tb[j] = t | src;
            if (H > best) best = H, best_i = i, best_j = j, floor = best - ydrop;
            Hleft = H;
        }
        // the cells alive (a dead one is NEG_INF; a live one is at least the
        // floor), found after the row: fewer registers in the loop above
        int64_t first_alive = lo, last_alive = j - 1;
        while (first_alive < j && Nn[first_alive + 1].h == NEG_INF) first_alive++;
        if (first_alive == j) first_alive = -1;
        else
            while (Nn[last_alive + 1].h == NEG_INF) last_alive--;
        // as lastz (its note 9), a row reaches at most one column past the
        // last one: gaps in a run no further right than the band does
        stat_cells += j - lo;
        d->tbn += j - lo;
        if (first_alive < 0) break;
        // the next row reads this one over [first_alive, last_alive], padded
        int64_t w = last_alive + 1 - first_alive;
        HF *swap = d->P; // the next row reads this one, from first_alive
        d->P = d->N, d->N = swap;
        if (first_alive > lo) memmove(d->P + 1, d->P + (first_alive - lo) + 1, w * sizeof(HF));
        d->P[0] = d->P[w + 1] = (HF){ NEG_INF, NEG_INF };
        plo = first_alive, phi = last_alive + 1;
    }
    // traceback from the best cell
    int64_t ti = best_i, tj = best_j;
    int state = 0; // 0 H, 1 E, 2 F
    int64_t start = ops->n;
    while (ti > 0 || tj > 0) {
        uint8_t t = d->tb[d->off[ti] + (tj - d->lo[ti])];
        if (state == 0) {
            int src = t & 3;
            if (src == TB_DIAG) {
                ops_push(ops, 'M');
                ti--, tj--;
            } else if (src == TB_E) state = 1;
            else if (src == TB_F) state = 2;
            else break;
        } else if (state == 1) {
            ops_push(ops, 'I');
            state = (t & TB_E_EXT) ? 1 : 0;
            tj--;
        } else {
            ops_push(ops, 'D');
            state = (t & TB_F_EXT) ? 2 : 0;
            ti--;
        }
    }
    // traced from the end back to the anchor: reverse into anchor-outwards order
    for (int64_t x = start, y = ops->n - 1; x < y; x++, y--) {
        char c = ops->ops[x];
        ops->ops[x] = ops->ops[y], ops->ops[y] = c;
    }
    *bi = best_i, *bj = best_j;
    return best;
}

/* extension without limit on length: in pieces of at most max_rows rows,
 * each going on from where the last one ended if it reached its last rows */
static int64_t extend_all(Dp *d, const uint8_t *a, int64_t alen, const uint8_t *b, int64_t blen, int32_t ydrop,
                          const Place *pl, int64_t *bi, int64_t *bj, Ops *ops) {
    const int64_t max_rows = 20000, margin = 2000;
    int64_t ai = 0, aj = 0;
    int64_t total = 0; // (a piece's score fits 32 bits, the total may not)
    for (;;) {
        int64_t pi, pj;
        Place here = { pl->occ, pl->t0 + ai * pl->tdir, pl->q0 + aj * pl->qdir, pl->tdir, pl->qdir };
        int32_t s = extend(d, a + ai, alen - ai, b + aj, blen - aj, ydrop, max_rows, &here, &pi, &pj, ops);
        total += s, ai += pi, aj += pj;
        if (!(alen - (ai - pi) > max_rows && pi > max_rows - margin) || s <= 0) break;
    }
    *bi = ai, *bj = aj;
    return total;
}

/* ------------------------------------------------------------------ */
/* the search                                                          */

typedef struct {
    int64_t t, q, len; // ungapped, on the strand's query
    int64_t score;     // (scores of long near-identical regions pass 2^31)
} Hsp;

typedef struct {
    int step;
    int32_t hspthresh, gappedthresh, xdrop, ydrop;
    bool transitions;
    int64_t max_count;
    bool contain; // BLAST's containment test (see Boxes)
} Params;

/* an alignment kept, until its strand is done (on the strand's query) */
typedef struct {
    int64_t ts, te, qs, qe;
    int64_t score;
    char *line;
} Aln;

/* the alignments kept so far, by target bucket of 64 kb, for BLAST's
 * containment test (BlastIntervalTreeContainsHSP): an HSP inside the box of
 * an alignment of at least its score is not extended */
typedef struct {
    int64_t **ids;
    int64_t *n, *cap;
    int64_t nb;
} Boxes;

enum { BOX_SHIFT = 16 };

static void boxes_add(Boxes *b, const Aln *alns, int64_t id) {
    for (int64_t k = alns[id].ts >> BOX_SHIFT; k <= (alns[id].te - 1) >> BOX_SHIFT && k < b->nb; k++) {
        if (b->n[k] == b->cap[k]) b->ids[k] = xrealloc(b->ids[k], (b->cap[k] = b->cap[k] * 2 + 8) * sizeof(int64_t));
        b->ids[k][b->n[k]++] = id;
    }
}

static bool boxes_contain(const Boxes *b, const Aln *alns, int64_t t, int64_t q, int64_t len, int64_t score) {
    int64_t k = t >> BOX_SHIFT;
    for (int64_t i = 0; i < b->n[k]; i++) {
        const Aln *a = &alns[b->ids[k][i]];
        if (a->score >= score && a->ts <= t && t + len <= a->te && a->qs <= q && q + len <= a->qe) return true;
    }
    return false;
}

static int hsp_cmp(const void *a, const void *b) {
    const Hsp *x = a, *y = b;
    if (x->score != y->score) return x->score > y->score ? -1 : 1;
    if (x->t != y->t) return x->t < y->t ? -1 : 1;
    return x->q < y->q ? -1 : (x->q > y->q);
}

/* per diagonal (t - q + m): gen << 32 | the end of its last extension
 * (target positions fit 32 bits, checked), one word, one memory access */
typedef struct {
    uint64_t *e;
    int64_t size;
    uint32_t gen;
} Diagonals;

static void write_paf(FILE *out, const SeqSet *T, int64_t trec, const char *qname, int64_t qlen, bool minus, int64_t t0,
                      int64_t q0, const Ops *left, const Ops *right, const uint8_t *tseq, const uint8_t *qs,
                      int64_t score, char **cig, size_t *cigcap) {
    // the alignment from its start: left ops reversed, then right ops
    int64_t lt = 0, lq = 0;
    for (int64_t k = 0; k < left->n; k++) {
        if (left->ops[k] != 'I') lt++;
        if (left->ops[k] != 'D') lq++;
    }
    int64_t ts = t0 - lt, qs0 = q0 - lq, t = ts, q = qs0, matches = 0, cols = 0;
    size_t cn = 0;
    char last = 0;
    int64_t run = 0;
#define FLUSH()                                                                                                       \
    do {                                                                                                              \
        if (run > 0) {                                                                                                \
            if (cn + 32 > *cigcap) *cig = xrealloc(*cig, *cigcap = *cigcap * 2 + 4096);                               \
            cn += sprintf(*cig + cn, "%" PRIi64 "%c", run, last);                                                     \
        }                                                                                                             \
    } while (0)
    int64_t n = left->n + right->n;
    for (int64_t k = 0; k < n; k++) {
        char op = k < left->n ? left->ops[left->n - 1 - k] : right->ops[k - left->n];
        char c;
        if (op == 'M') {
            uint8_t x = tseq[t] & 7, y = qs[q] & 7;
            c = (x == y && x < 4) ? '=' : 'X';
            matches += c == '=';
            t++, q++;
        } else if (op == 'I') c = 'I', q++;
        else c = 'D', t++;
        cols++;
        if (c != last) {
            FLUSH();
            last = c, run = 0;
        }
        run++;
    }
    FLUSH();
#undef FLUSH
    if (cn == 0) return;
    (*cig)[cn] = '\0';
    const Rec *tr = &T->recs[trec];
    int64_t pq0 = minus ? qlen - q : qs0, pq1 = minus ? qlen - qs0 : q;
    fprintf(out, "%s\t%" PRIi64 "\t%" PRIi64 "\t%" PRIi64 "\t%c\t%s\t%" PRIi64 "\t%" PRIi64 "\t%" PRIi64 "\t%" PRIi64
                 "\t%" PRIi64 "\t255\tAS:i:%" PRIi64 "\tcg:Z:%s\n",
            qname, qlen, pq0, pq1, minus ? '-' : '+', tr->name, tr->len, ts - tr->off, t - tr->off, matches, cols, score,
            *cig);
}

/* trev: the target reversed; qrev: qs reversed (for leftward extension) */
static void search(FILE *out, const SeqSet *T, const uint8_t *trev, const SeedIndex *ix, const char *qname,
                   const uint8_t *qs, const uint8_t *qrev, int64_t m, bool minus, const Params *p, Diagonals *dg, Dp *dp,
                   Occ *occ, int64_t *n_aln) {
    // 1-2: seed hits -> HSPs
    double t_start = now();
    Hsp *hsps = NULL;
    int64_t nh = 0, hcap = 0;
    dg->gen++;
    int64_t T_n = T->n;
    // every query position's key first, to fetch the index ahead of use:
    // its table entries PF_START positions ahead, the target positions they
    // name PF_POS ahead, the diagonals of (the first few of) those PF_DIAG
    // ahead (the lookups are cache misses, not arithmetic)
    enum { PF_START = 16, PF_POS = 8, PF_DIAG = 4, PF_DIAG_HITS = 4 };
    int64_t nq = m >= SEED_SPAN ? m - SEED_SPAN + 1 : 0;
    int32_t *keys = xrealloc(NULL, (nq + PF_START) * sizeof(int32_t));
    for (int64_t q = 0; q < nq; q++) keys[q] = (int32_t)seed_key(qs + q);
    for (int64_t q = nq; q < nq + PF_START; q++) keys[q] = -1;
    int nv = p->transitions ? 1 + SEED_WEIGHT : 1;
    for (int64_t q = 0; q < nq; q++) {
        if (keys[q + PF_START] >= 0)
            for (int v = 0; v < nv; v++)
                __builtin_prefetch(&ix->start[(uint32_t)keys[q + PF_START] ^ (v == 0 ? 0 : (2u << (2 * (v - 1))))]);
        if (q + PF_POS < nq && keys[q + PF_POS] >= 0)
            for (int v = 0; v < nv; v++)
                __builtin_prefetch(&ix->pos[ix->start[(uint32_t)keys[q + PF_POS] ^ (v == 0 ? 0 : (2u << (2 * (v - 1))))]]);
        if (q + PF_DIAG < nq && keys[q + PF_DIAG] >= 0)
            for (int v = 0; v < nv; v++) {
                uint32_t key = (uint32_t)keys[q + PF_DIAG] ^ (v == 0 ? 0 : (2u << (2 * (v - 1))));
                uint32_t h0 = ix->start[key], h1 = ix->start[key + 1];
                if (h1 - h0 > PF_DIAG_HITS) h1 = h0 + PF_DIAG_HITS;
                for (uint32_t h = h0; h < h1; h++) __builtin_prefetch(&dg->e[ix->pos[h] - (q + PF_DIAG) + m]);
            }
        int64_t key0 = keys[q];
        if (key0 < 0) continue;
        for (int v = 0; v < nv; v++) {
            uint32_t key = (uint32_t)key0 ^ (v == 0 ? 0 : (2u << (2 * (v - 1))));
            uint32_t h0 = ix->start[key], h1 = ix->start[key + 1];
            for (uint32_t h = h0; h < h1; h++) {
                int64_t t = ix->pos[h];
                int64_t dgi = t - q + m;
                uint64_t de = dg->e[dgi];
                if (de >> 32 == dg->gen && t < (int64_t)(uint32_t)de) continue;
                // ungapped x-drop extension, within the target record
                const Rec *tr = &T->recs[rec_of(T, t)];
                const uint8_t *ts = T->s;
                int64_t s = 0, bestr = 0;
                int64_t k2, endr = 0;
                int64_t lim = tr->off + tr->len - t < m - q ? tr->off + tr->len - t : m - q;
                for (k2 = 0; k2 < lim; k2++) {
                    s += SUB[ts[t + k2]][qs[q + k2]];
                    if (s > bestr) bestr = s, endr = k2 + 1;
                    else if (s < bestr - p->xdrop) break;
                }
                s = 0;
                int64_t bestl = 0;
                int64_t endl = 0;
                lim = t - tr->off < q ? t - tr->off : q;
                for (k2 = 1; k2 <= lim; k2++) {
                    s += SUB[ts[t - k2]][qs[q - k2]];
                    if (s > bestl) bestl = s, endl = k2;
                    else if (s < bestl - p->xdrop) break;
                }
                dg->e[dgi] = (uint64_t)dg->gen << 32 | (uint32_t)(t + endr > t + 1 ? t + endr : t + 1);
                int64_t score = bestl + bestr;
                if (score < p->hspthresh) continue;
                if (nh == hcap) hsps = xrealloc(hsps, (hcap = hcap * 2 + 1024) * sizeof(Hsp));
                hsps[nh++] = (Hsp){ t - endl, q - endl, endl + endr, score };
            }
        }
    }
    (void)T_n;
    free(keys);
    // 3: gapped extension of the HSPs, best first
    if (nh > 1) qsort(hsps, nh, sizeof(Hsp), hsp_cmp);
    stat_hsps += nh;
    double t_mid = now();
    stat_t_hsp += t_mid - t_start;
    occ->gen++, occ->n = 0;
    Aln *alns = NULL;
    int64_t na = 0, acap = 0;
    Boxes boxes = { .nb = (T->n >> BOX_SHIFT) + 1 };
    if (p->contain) {
        boxes.ids = calloc(boxes.nb, sizeof(int64_t *));
        boxes.n = calloc(boxes.nb, sizeof(int64_t));
        boxes.cap = calloc(boxes.nb, sizeof(int64_t));
    }
    Ops left = { 0 }, right = { 0 };
    char *cig = NULL;
    size_t cigcap = 0;
    for (int64_t h = 0; h < nh; h++) {
        if (p->contain && boxes_contain(&boxes, alns, hsps[h].t, hsps[h].q, hsps[h].len, hsps[h].score)) continue;
        // the anchor: as lastz, the middle of the HSP's best 31 columns
        int64_t peak = hsps[h].len / 2;
        if (hsps[h].len > 31) {
            const uint8_t *x = T->s + hsps[h].t, *y = qs + hsps[h].q;
            int32_t sim = 0, bestsim;
            for (int64_t k = 0; k < 31; k++) sim += SUB[x[k]][y[k]];
            bestsim = sim, peak = 15;
            for (int64_t k = 31; k < hsps[h].len; k++) {
                sim += SUB[x[k]][y[k]] - SUB[x[k - 31]][y[k - 31]];
                if (sim > bestsim) bestsim = sim, peak = k - 15;
            }
        }
        int64_t t0 = hsps[h].t + peak, q0 = hsps[h].q + peak;
        if (occ_has(occ, t0, q0)) continue;
        int64_t trec = rec_of(T, t0);
        const Rec *tr = &T->recs[trec];
        left.n = right.n = 0;
        stat_ext++;
        int64_t ri, rj, li, lj;
        Place pr = { occ, t0, q0, 1, 1 }, pleft = { occ, t0 - 1, q0 - 1, -1, -1 };
        int64_t sr = extend_all(dp, T->s + t0, tr->off + tr->len - t0, qs + q0, m - q0, p->ydrop, &pr, &ri, &rj, &right);
        int64_t sl = 0;
        li = lj = 0;
        if (t0 > tr->off && q0 > 0)
            sl = extend_all(dp, trev + (T->n - t0), t0 - tr->off, qrev + (m - q0), q0, p->ydrop, &pleft, &li, &lj, &left);
        // mark the aligned pairs, so no later HSP on them is extended again
        int64_t t = t0 - li, q = q0 - lj;
        for (int64_t k = 0; k < left.n + right.n; k++) {
            char op = k < left.n ? left.ops[left.n - 1 - k] : right.ops[k - left.n];
            if (op == 'M') {
                occ_add(occ, t, q);
                t++, q++;
            } else if (op == 'I') q++;
            else t++;
        }
        if (sl + sr < p->gappedthresh) continue;
        if (na == acap) alns = xrealloc(alns, (acap = acap * 2 + 256) * sizeof(Aln));
        Aln *a = &alns[na];
        *a = (Aln){ t0 - li, t0 + ri, q0 - lj, q0 + rj, sl + sr, NULL };
        size_t len;
        FILE *f = open_memstream(&a->line, &len);
        write_paf(f, T, trec, qname, m, minus, t0, q0, &left, &right, T->s, qs, sl + sr, &cig, &cigcap);
        fclose(f);
        if (p->contain) boxes_add(&boxes, alns, na);
        na++;
    }
    for (int64_t i = 0; i < na; i++) {
        if (alns[i].line[0]) fputs(alns[i].line, out), (*n_aln)++;
        free(alns[i].line);
    }
    free(alns);
    if (p->contain) {
        for (int64_t k = 0; k < boxes.nb; k++) free(boxes.ids[k]);
        free(boxes.ids), free(boxes.n), free(boxes.cap);
    }
    stat_t_gapped += now() - t_mid;
    free(left.ops), free(right.ops), free(cig), free(hsps);
}

/* the search of every unit: query record r's strand (unit 2r: plus, 2r + 1:
 * minus) */
typedef struct {
    char *buf; // its alignments, as PAF
    size_t len;
    bool done;
} Unit;

typedef struct {
    const SeqSet *T, *Q;
    const uint8_t *trev;
    const SeedIndex *ix;
    const Params *p;
    int64_t maxq, nu;
    int64_t next; // the next unit to search
    Unit *out;
    pthread_mutex_t lock;
    pthread_cond_t done;
    int64_t n_aln;
    Stats st;
} Search;

static void *search_worker(void *arg) {
    Search *sh = arg;
    const SeqSet *T = sh->T;
    sub_init(); // (thread-local)
    pa_stat = (Stats){ 0 };
    Diagonals dg = { .size = T->n + sh->maxq + 1, .gen = 0 };
    dg.e = calloc(dg.size, sizeof(uint64_t));
    Occ occ = { .head = malloc((T->n + 1) * sizeof(int64_t)), .stamp = calloc(T->n + 1, sizeof(uint32_t)) };
    uint8_t *qs = xrealloc(NULL, sh->maxq + 1), *qrev = xrealloc(NULL, sh->maxq + 1);
    if (dg.e == NULL || occ.head == NULL || occ.stamp == NULL) {
        fprintf(stderr, "pairalign: out of memory\n");
        exit(1);
    }
    Dp dp = { 0 };
    int64_t n_aln = 0;
    for (int64_t u; (u = __atomic_fetch_add(&sh->next, 1, __ATOMIC_RELAXED)) < sh->nu;) {
        const Rec *qr = &sh->Q->recs[u / 2];
        const uint8_t *q = sh->Q->s + qr->off;
        bool minus = u % 2;
        for (int64_t k = 0; k < qr->len; k++) { // the strand (minus: reverse complement, case kept)
            uint8_t c = q[minus ? qr->len - 1 - k : k];
            qs[k] = !minus || (c & 7) >= 4 ? c : (uint8_t)((c & LOWER) | (3 - (c & 7)));
        }
        for (int64_t k = 0; k < qr->len; k++) qrev[k] = qs[qr->len - 1 - k];
        Unit *o = &sh->out[u];
        FILE *f = open_memstream(&o->buf, &o->len);
        if (f == NULL) {
            fprintf(stderr, "pairalign: out of memory\n");
            exit(1);
        }
        search(f, T, sh->trev, sh->ix, qr->name, qs, qrev, qr->len, minus, sh->p, &dg, &dp, &occ, &n_aln);
        if (fclose(f) != 0) {
            fprintf(stderr, "pairalign: out of memory\n");
            exit(1);
        }
        pthread_mutex_lock(&sh->lock);
        o->done = true;
        pthread_cond_broadcast(&sh->done);
        pthread_mutex_unlock(&sh->lock);
    }
    pthread_mutex_lock(&sh->lock);
    sh->n_aln += n_aln;
    sh->st.ext += pa_stat.ext, sh->st.cells += pa_stat.cells, sh->st.hsps += pa_stat.hsps;
    sh->st.t_hsp += pa_stat.t_hsp, sh->st.t_gapped += pa_stat.t_gapped;
    pthread_mutex_unlock(&sh->lock);
    free(dg.e), free(qs), free(qrev), free(occ.head), free(occ.stamp), free(occ.next), free(occ.q);
    free(dp.lo), free(dp.hi), free(dp.off), free(dp.tb), free(dp.P), free(dp.N);
    return NULL;
}

static int32_t opt_score(const char *arg, const char *name, int32_t *v) {
    size_t n = strlen(name);
    if (strncmp(arg, name, n) != 0) return 0;
    *v = (int32_t)atol(arg + n);
    return 1;
}

int pairalign_main(int argc, char *argv[]) {
    Params p = { .step = 1, .hspthresh = 3000, .gappedthresh = -1, .xdrop = 910, .ydrop = GAP_OPEN + 300 * GAP_EXTEND,
                 .transitions = true, .max_count = 0, .contain = true };
    const char *files[2] = { NULL, NULL };
    int nf = 0, nthreads = 1;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        int32_t v;
        if (strncmp(a, "--step=", 7) == 0) p.step = atoi(a + 7) > 0 ? atoi(a + 7) : 1;
        else if (opt_score(a, "--hspthresh=", &v)) p.hspthresh = v;
        else if (opt_score(a, "--gappedthresh=", &v)) p.gappedthresh = v;
        else if (opt_score(a, "--xdrop=", &v)) p.xdrop = v;
        else if (opt_score(a, "--ydrop=", &v)) p.ydrop = v;
        else if (strcmp(a, "--notransition") == 0) p.transitions = false;
        else if (strcmp(a, "--nocontain") == 0) p.contain = false;
        else if (strncmp(a, "--maxwordcount=", 15) == 0) p.max_count = atoll(a + 15);
        else if (strncmp(a, "--threads=", 10) == 0) nthreads = atoi(a + 10) > 0 ? atoi(a + 10) : 1;
        else if (strncmp(a, "--ambiguous=", 12) == 0 || strncmp(a, "--queryhspbest=", 15) == 0 ||
                 strncmp(a, "--format=", 9) == 0) continue;
        else if (a[0] == '-' && a[1] != '\0') {
            fprintf(stderr, "pairalign: unknown option %s\n", a);
            return 1;
        } else if (nf < 2) files[nf++] = a;
        else {
            fprintf(stderr, "pairalign: too many files\n");
            return 1;
        }
    }
    if (nf != 2) {
        fprintf(stderr, "usage: icactus pairalign TARGET.fa QUERY.fa [--step=N] [--hspthresh=S] [--gappedthresh=S]\n"
                        "         [--xdrop=S] [--ydrop=S] [--notransition] [--maxwordcount=N] [--threads=N] > out.paf\n");
        return 1;
    }
    if (p.gappedthresh < 0) p.gappedthresh = p.hspthresh;

    SeqSet T = { 0 }, Q = { 0 };
    read_seqs(&T, files[0]);
    read_seqs(&Q, files[1]);
    if (T.n >= (int64_t)UINT32_MAX) {
        fprintf(stderr, "pairalign: the target is too long (4 Gbp at most)\n");
        return 1;
    }
    SeedIndex ix;
    index_build(&ix, &T, p.step, p.max_count);
    int64_t maxq = 0;
    for (int64_t r = 0; r < Q.nrec; r++)
        if (Q.recs[r].len > maxq) maxq = Q.recs[r].len;
    uint8_t *trev = xrealloc(NULL, T.n + 1);
    for (int64_t k = 0; k < T.n; k++) trev[k] = T.s[T.n - 1 - k];
    // the units, each query record's strands, are independent: searched in
    // threads, their alignments written in order, as in one thread
    int64_t nu = 2 * Q.nrec;
    if (nthreads > nu) nthreads = (int)(nu > 0 ? nu : 1);
    Search sh = { .T = &T, .Q = &Q, .trev = trev, .ix = &ix, .p = &p, .maxq = maxq, .nu = nu,
                  .out = calloc(nu + 1, sizeof(Unit)) };
    pthread_mutex_init(&sh.lock, NULL);
    pthread_cond_init(&sh.done, NULL);
    pthread_t *th = xrealloc(NULL, nthreads * sizeof(pthread_t));
    int nstarted = 0;
    if (nthreads > 1)
        for (int i = 0; i < nthreads; i++) {
            if (pthread_create(&th[nstarted], NULL, search_worker, &sh) != 0) break; // the rest: fewer threads
            nstarted++;
        }
    if (nstarted == 0) search_worker(&sh); // here, alone
    else {
        // this thread writes the units in order as they are done
        for (int64_t u = 0; u < nu; u++) {
            pthread_mutex_lock(&sh.lock);
            while (!sh.out[u].done) pthread_cond_wait(&sh.done, &sh.lock);
            pthread_mutex_unlock(&sh.lock);
            fwrite(sh.out[u].buf, 1, sh.out[u].len, stdout);
            free(sh.out[u].buf), sh.out[u].buf = NULL;
        }
    }
    for (int i = 0; i < nstarted; i++) pthread_join(th[i], NULL);
    for (int64_t u = 0; u < nu; u++) // those not written above (search_worker run here)
        if (sh.out[u].buf) fwrite(sh.out[u].buf, 1, sh.out[u].len, stdout), free(sh.out[u].buf);
    int64_t n_aln = sh.n_aln;
    if (fflush(stdout) != 0) {
        fprintf(stderr, "pairalign: cannot write the output\n");
        return 1;
    }
    fprintf(stderr, "pairalign: %" PRIi64 " alignments\n", n_aln);
    if (getenv("PAIRALIGN_STATS"))
        fprintf(stderr,
                "pairalign: %" PRIi64 " HSPs, %" PRIi64 " gapped extensions, %" PRIi64
                " DP cells; %.2f s seeds+HSPs, %.2f s gapped (thread time, %d threads)\n",
                sh.st.hsps, sh.st.ext, sh.st.cells, sh.st.t_hsp, sh.st.t_gapped, nthreads);
    free(th), free(sh.out);
    pthread_mutex_destroy(&sh.lock);
    pthread_cond_destroy(&sh.done);
    free(ix.start), free(ix.pos), free(trev);
    for (int64_t r = 0; r < T.nrec; r++) free(T.recs[r].name);
    for (int64_t r = 0; r < Q.nrec; r++) free(Q.recs[r].name);
    free(T.recs), free(Q.recs), free(T.s), free(Q.s);
    return 0;
}
