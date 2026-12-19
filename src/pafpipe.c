/*
 * The chaining pipeline of a level, in memory: what upstream runs as
 *
 *   cat ALIGNMENTS (+ paffy invert of them) | paffy chain | paffy tile |
 *   paffy trim | paffy filter --maxTileLevel 1 | paffy chain |
 *   paffy filter --minChainScore | sed 's/tp:A:[SI]/tp:A:P/'
 *
 * Each step is paffy's own code (the body of its main), on lists of
 * records. Between steps the records go through their text, in memory, and
 * are read back the way the next paffy step reads its input (with or
 * without parsing the cigar), so the result is the same as upstream's,
 * byte for byte.
 */
#include <assert.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sonLib.h"
#include "paf.h"
#include "pafpipe.h"

/* ------------------------------------------------------------------ */
/* records <-> text                                                    */

static stList *read_text(const char *buf, size_t n, bool parse_cigar) {
    if (n == 0) return stList_construct3(0, (void (*)(void *))paf_destruct);
    FILE *f = fmemopen((void *)buf, n, "r");
    if (f == NULL) st_errAbort("pafpipe: fmemopen failed");
    stList *pafs = read_pafs(f, parse_cigar);
    fclose(f);
    return pafs;
}

/* the records' text (destroys the list) */
static char *write_text(stList *pafs, size_t *n) {
    char *buf = NULL;
    FILE *f = open_memstream(&buf, n);
    write_pafs(f, pafs);
    fclose(f);
    stList_destruct(pafs);
    return buf;
}

static stList *reread(stList *pafs, bool parse_cigar) {
    size_t n;
    char *buf = write_text(pafs, &n);
    stList *r = read_text(buf, n, parse_cigar);
    free(buf);
    return r;
}

/* ------------------------------------------------------------------ */
/* the steps (paffy chain, tile, trim, filter: the bodies of their mains) */

static int64_t gap_cost(int64_t query_gap_length, int64_t target_gap_length, void *params) {
    const PafChainParams *p = params;
    return query_gap_length + target_gap_length == 0 ? 0
                                                     : p->chain_gap_open + p->chain_gap_extend * (query_gap_length + target_gap_length);
}

static stList *step_chain(stList *pafs, const PafChainParams *p) {
    stList *chained = paf_chain(pafs, gap_cost, (void *)p, p->max_gap_length, p->trim_fraction);
    stList_setDestructor(pafs, NULL);
    stList_destruct(pafs);
    return chained;
}

static int paf_cmp_by_descending_score(const void *a, const void *b) {
    Paf *p1 = (Paf *)a, *p2 = (Paf *)b;
    return p1->chain_score > p2->chain_score ? -1 : (p1->chain_score < p2->chain_score ? 1 :
           (p1->score > p2->score ? -1 : (p1->score < p2->score ? 1 : 0)));
}

static int64_t get_median_alignment_level(uint16_t *counts, Paf *paf) {
    uint16_t max_level = 0;
    for (int64_t k = paf->query_start; k < paf->query_end; k++)
        if (counts[k] > max_level) max_level = counts[k];
    int64_t *level_counts = st_calloc((int64_t)max_level + 2, sizeof(int64_t));
    int64_t i = 0, matches = 0;
    for (int64_t ci = 0; ci < cigar_count(paf->cigar); ci++) {
        CigarRecord *c = cigar_get(paf->cigar, ci);
        if (c->op != query_delete) {
            if (c->op != query_insert) {
                for (int64_t j = 0; j < c->length; j++) {
                    int64_t k = paf->same_strand ? paf->query_start + i + j : paf->query_end - 1 - (i + j);
                    level_counts[counts[k]]++;
                    matches++;
                }
            }
            i += c->length;
        }
    }
    if (matches == 0) {
        free(level_counts);
        return INT16_MAX;
    }
    int64_t j = 0;
    for (i = 0; i <= max_level; i++) {
        j += level_counts[i];
        if (j >= matches / 2.0) {
            free(level_counts);
            return i;
        }
    }
    free(level_counts);
    return INT16_MAX;
}

static stList *step_tile(stList *pafs) {
    stList_sort(pafs, paf_cmp_by_descending_score);
    stHash *counts = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, NULL,
                                       (void (*)(void *))sequenceCountArray_destruct);
    for (int64_t i = 0; i < stList_length(pafs); i++) {
        Paf *paf = stList_get(pafs, i);
        paf->cigar = cigar_parse(paf->cigar_string);
        SequenceCountArray *a = get_alignment_count_array(counts, paf);
        increase_alignment_level_counts(a, paf);
        paf->tile_level = get_median_alignment_level(a->counts, paf);
        cigar_destruct(paf->cigar);
        paf->cigar = NULL;
    }
    stHash_destruct(counts);
    return pafs;
}

static stList *step_trim(stList *pafs, const PafChainParams *p) {
    for (int64_t i = 0; i < stList_length(pafs); i++) {
        Paf *paf = stList_get(pafs, i);
        paf_trim_unreliable_tails(paf, p->trim_identity, 1.0f); // paffy trim's default trimFraction
        paf_check(paf);
    }
    return pafs;
}

static stList *step_filter(stList *pafs, int64_t min_chain_score, int64_t max_tile_level) {
    stList *kept = stList_construct3(0, (void (*)(void *))paf_destruct);
    for (int64_t i = 0; i < stList_length(pafs); i++) {
        Paf *paf = stList_get(pafs, i);
        // paffy filter's test, its other thresholds at their defaults (-1);
        // an alignment without matches or mismatches has a NaN identity,
        // which fails it, as in paffy
        int64_t matches = 0, mismatches = 0, qi = 0, qd = 0, qib = 0, qdb = 0;
        paf_stats_calc(paf, &matches, &mismatches, &qi, &qd, &qib, &qdb, 0);
        double identity = (float)matches / (matches + mismatches);
        double identity_with_gaps = (float)matches / (matches + mismatches + qib + qdb);
        if (paf->score >= -1 && paf->chain_score >= min_chain_score &&
            (max_tile_level == -1 || paf->tile_level <= max_tile_level) && identity >= -1.0 && identity_with_gaps >= -1.0)
            stList_append(kept, paf);
        else
            paf_destruct(paf);
    }
    stList_setDestructor(pafs, NULL);
    stList_destruct(pafs);
    return kept;
}

/* ------------------------------------------------------------------ */

static void append_file(FILE *out, const char *path) {
    FILE *f = fopen(path, "r");
    if (f == NULL) st_errAbort("pafpipe: cannot read %s", path);
    char buf[1 << 16];
    size_t n;
    while ((n = fread(buf, 1, sizeof(buf), f)) > 0) fwrite(buf, 1, n, out);
    fclose(f);
}

void paf_chain_pipeline(stList *input_files, bool include_inverted, const PafChainParams *p, const char *out_path) {
    // the inputs, then (paffy invert) the inverse of each
    char *merged = NULL;
    size_t n = 0;
    FILE *m = open_memstream(&merged, &n);
    for (int64_t i = 0; i < stList_length(input_files); i++) append_file(m, stList_get(input_files, i));
    fflush(m);
    if (include_inverted && n > 0) {
        char *copy = st_malloc(n);
        size_t cn = n;
        memcpy(copy, merged, n);
        stList *inv = read_text(copy, cn, true);
        for (int64_t i = 0; i < stList_length(inv); i++) {
            paf_invert(stList_get(inv, i));
            paf_check(stList_get(inv, i));
        }
        write_pafs(m, inv);
        stList_destruct(inv);
        free(copy);
    }
    fclose(m);

    stList *pafs = read_text(merged, n, false);
    free(merged);
    pafs = step_chain(pafs, p);
    pafs = step_tile(reread(pafs, false));
    pafs = step_trim(reread(pafs, true), p);
    pafs = step_filter(reread(pafs, true), -1, 1);
    pafs = step_chain(reread(pafs, false), p);
    pafs = step_filter(reread(pafs, true), p->min_chain_score, -1);
    size_t tn;
    char *text = write_text(pafs, &tn);

    // tag every alignment as primary (sed 's/tp:A:[SI]/tp:A:P/': the first only)
    FILE *out = fopen(out_path, "w");
    if (out == NULL) st_errAbort("pafpipe: cannot write %s", out_path);
    char *line = text, *end = text + tn;
    while (line < end) {
        char *nl = memchr(line, '\n', end - line);
        char *le = nl ? nl : end;
        for (char *q = line; q + 5 < le; q++) {
            if (memcmp(q, "tp:A:", 5) == 0 && (q[5] == 'S' || q[5] == 'I')) {
                q[5] = 'P';
                break;
            }
        }
        fwrite(line, 1, (le - line) + (nl ? 1 : 0), out);
        line = le + 1;
    }
    fclose(out);
    free(text);
}

/* ------------------------------------------------------------------ */
/* minimap2 output, made fit for the rest of the pipeline              */

static const char CIGAR_CHAR[] = { 'M', 'I', 'D', '=', 'X' };

/* lastz's scoring as Cactus runs it (HOXD70, gaps 400 + 30 per base,
 * --ambiguous=iupac,100,100: anything else scores -100; soft-masking does not
 * change scores), so that chain and filter thresholds, set for lastz, mean the
 * same with any mapper */
static const int HOXD70[4][4] = {
    { 91, -114, -31, -123 }, { -114, 100, -125, -31 }, { -31, -125, 100, -114 }, { -123, -31, -114, 91 } };
enum { HOXD70_OPEN = 400, HOXD70_EXTEND = 30, AMBIGUOUS = -100 };

static int base_index(char c) {
    switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return -1;
    }
}

static char complement(char c) {
    switch (c) {
    case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A';
    case 'a': return 't'; case 'c': return 'g'; case 'g': return 'c'; case 't': return 'a';
    default: return 'N';
    }
}

/* the score and identical bases of cigar records a..b of paf, which start at
 * target position t and query position q (as in paf_piece) */
static void score_records(Paf *paf, int64_t a, int64_t b, int64_t t, int64_t q, const char *tseq, const char *qseq,
                          int64_t *score, int64_t *identical) {
    int64_t sc = 0, id = 0;
    for (int64_t i = a; i < b; i++) {
        CigarRecord *r = cigar_get(paf->cigar, i);
        if (r->op == query_insert || r->op == query_delete) {
            sc -= HOXD70_OPEN + HOXD70_EXTEND * (int64_t)r->length;
            if (r->op == query_delete) t += r->length;
            else q += paf->same_strand ? r->length : -r->length;
            continue;
        }
        for (int64_t k = 0; k < r->length; k++) {
            char tc = tseq[t + k];
            char qc = paf->same_strand ? qseq[q + k] : complement(qseq[q - 1 - k]);
            int x = base_index(tc), y = base_index(qc);
            sc += x < 0 || y < 0 ? AMBIGUOUS : HOXD70[x][y];
            id += x >= 0 && x == y;
        }
        t += r->length;
        q += paf->same_strand ? r->length : -r->length;
    }
    *score = sc, *identical = id;
}

static void read_fasta_into(stHash *seqs, const char *path) {
    FILE *f = fopen(path, "r");
    if (f == NULL) st_errAbort("icactus: cannot read %s", path);
    char *line = NULL, *name = NULL;
    size_t cap = 0;
    ssize_t len;
    char *buf = NULL;
    size_t n = 0;
    FILE *m = NULL;
    for (;;) {
        len = getline(&line, &cap, f);
        if (len <= 0 || line[0] == '>') {
            if (name) {
                fclose(m);
                stHash_insert(seqs, name, buf);
            }
            if (len <= 0) break;
            line[strcspn(line, " \t\r\n")] = '\0';
            name = stString_copy(line + 1);
            buf = NULL, n = 0;
            m = open_memstream(&buf, &n);
            continue;
        }
        line[strcspn(line, "\r\n")] = '\0';
        fputs(line, m);
    }
    free(line);
    fclose(f);
}

/* the piece of paf from cigar record a to b (exclusive), which starts at
 * target position t and query position q (the low end of the piece on the
 * query when not same_strand: q is then the high end, as the cigar runs) */
static Paf *paf_piece(Paf *paf, int64_t a, int64_t b, int64_t t, int64_t q, const char *tseq, const char *qseq) {
    Paf *p = st_calloc(1, sizeof(Paf));
    p->query_name = stString_copy(paf->query_name);
    p->query_length = paf->query_length;
    p->target_name = stString_copy(paf->target_name);
    p->target_length = paf->target_length;
    p->same_strand = paf->same_strand;
    int64_t tl = 0, ql = 0, aligned = 0;
    char *buf = NULL;
    size_t n = 0;
    FILE *f = open_memstream(&buf, &n);
    for (int64_t i = a; i < b; i++) {
        CigarRecord *r = cigar_get(paf->cigar, i);
        fprintf(f, "%" PRIi64 "%c", (int64_t)r->length, CIGAR_CHAR[r->op]);
        if (r->op != query_insert) tl += r->length;
        if (r->op != query_delete) ql += r->length;
        if (r->op != query_insert && r->op != query_delete) aligned += r->length;
    }
    fclose(f);
    p->cigar = cigar_parse(buf);
    free(buf);
    p->target_start = t, p->target_end = t + tl;
    if (paf->same_strand) p->query_start = q, p->query_end = q + ql;
    else p->query_end = q, p->query_start = q - ql;
    (void)aligned;
    score_records(paf, a, b, t, q, tseq, qseq, &p->score, &p->num_matches);
    p->num_bases = tl > ql ? tl : ql;
    p->mapping_quality = paf->mapping_quality;
    p->tile_level = paf->tile_level;
    p->chain_id = paf->chain_id;
    p->chain_score = paf->chain_score;
    p->type = paf->type;
    paf_check(p);
    return p;
}

void paf_fit_minimap2(const char *in_path, const char *out_path, const char *target_fa, const char *query_fa,
                      int64_t max_gap, int64_t *n_split) {
    stHash *seqs = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, free, free);
    read_fasta_into(seqs, target_fa);
    if (strcmp(query_fa, target_fa) != 0) read_fasta_into(seqs, query_fa);
    FILE *in = fopen(in_path, "r");
    if (in == NULL) st_errAbort("icactus: cannot read %s", in_path);
    char *tmp = stString_print("%s.split", out_path);
    FILE *out = fopen(tmp, "w");
    if (out == NULL) st_errAbort("icactus: cannot write %s", tmp);
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, in) > 0) {
        line[strcspn(line, "\n")] = '\0';
        if (line[0] == '\0') continue;
        char *tp = strstr(line, "\ttp:A:i"); // minimap2's inversion type, which paffy spells I
        if (tp) tp[6] = 'I';
        Paf *paf = paf_parse(line, true);
        const char *tseq = stHash_search(seqs, paf->target_name), *qseq = stHash_search(seqs, paf->query_name);
        if (tseq == NULL || qseq == NULL)
            st_errAbort("icactus: %s: no sequence %s or %s in %s / %s", in_path, paf->target_name, paf->query_name,
                        target_fa, query_fa);
        bool long_gap = false;
        for (int64_t i = 0; i < cigar_count(paf->cigar); i++) {
            CigarRecord *r = cigar_get(paf->cigar, i);
            if (r->op == query_insert || r->op == query_delete) long_gap |= r->length > max_gap;
        }
        if (!long_gap) {
            score_records(paf, 0, cigar_count(paf->cigar), paf->target_start,
                          paf->same_strand ? paf->query_start : paf->query_end, tseq, qseq, &paf->score,
                          &paf->num_matches);
            paf_write(paf, out);
            paf_destruct(paf);
            continue;
        }
        int64_t t = paf->target_start, q = paf->same_strand ? paf->query_start : paf->query_end;
        int64_t a = 0, pt = t, pq = q; // the piece being built starts at record a, at pt/pq
        for (int64_t i = 0; i <= cigar_count(paf->cigar); i++) {
            CigarRecord *r = i < cigar_count(paf->cigar) ? cigar_get(paf->cigar, i) : NULL;
            bool cut = r == NULL || ((r->op == query_insert || r->op == query_delete) && r->length > max_gap);
            if (cut) {
                // a piece never starts or ends with a gap: drop the edge gaps
                int64_t b = i;
                int64_t s_t = pt, s_q = pq;
                while (a < b && cigar_get(paf->cigar, a)->op != match &&
                       cigar_get(paf->cigar, a)->op != sequence_match && cigar_get(paf->cigar, a)->op != sequence_mismatch) {
                    CigarRecord *e = cigar_get(paf->cigar, a);
                    if (e->op == query_delete) s_t += e->length;
                    else s_q += paf->same_strand ? e->length : -e->length;
                    a++;
                }
                while (b > a && (cigar_get(paf->cigar, b - 1)->op == query_insert ||
                                 cigar_get(paf->cigar, b - 1)->op == query_delete)) b--;
                if (b > a) {
                    Paf *p = paf_piece(paf, a, b, s_t, s_q, tseq, qseq);
                    paf_write(p, out);
                    paf_destruct(p);
                }
                if (n_split && r) (*n_split)++;
            }
            if (r == NULL) break;
            if (r->op != query_insert) t += r->length;
            if (r->op != query_delete) q += paf->same_strand ? r->length : -r->length;
            if (cut) a = i + 1, pt = t, pq = q;
        }
        paf_destruct(paf);
    }
    free(line);
    fclose(in);
    stHash_destruct(seqs);
    if (fclose(out) != 0) st_errAbort("icactus: cannot write %s", tmp);
    if (rename(tmp, out_path) != 0) st_errAbort("icactus: cannot rename %s", tmp);
    free(tmp);
}

/* icactus fit_minimap2 IN.paf TARGET.fa QUERY.fa MAX_GAP (in place) */
int fit_minimap2_main(int argc, char *argv[]) {
    if (argc != 5) {
        fprintf(stderr, "usage: icactus fit_minimap2 IN.paf TARGET.fa QUERY.fa MAX_GAP\n"
                        "cuts minimap2's alignments at indels over MAX_GAP, rescores them as lastz\n"
                        "(HOXD70) and spells inversions tp:A:I; IN.paf is rewritten\n");
        return 1;
    }
    int64_t cuts = 0;
    paf_fit_minimap2(argv[1], argv[1], argv[2], argv[3], atoll(argv[4]), &cuts);
    fprintf(stderr, "fit_minimap2 %s: %" PRIi64 " cuts at gaps over %s bp\n", argv[1], cuts, argv[4]);
    return 0;
}
