/*
 * icactus mask: soft-mask repeats, in place of Cactus's Red preprocessing.
 *
 * Red finds repeats de novo from k-mer counts. This does the simple part
 * of that: every k-mer (both strands) of the genome is counted, and a
 * stretch where k-mers occur unusually often in the genome is masked, as
 * with Red's "-cap 99.8" (k-mers above the 99.8th percentile of the
 * genome's distinct k-mer counts). k grows with the genome, so that a
 * random k-mer is expected about once. Low-complexity sequence is masked
 * with minimap2's sdust. Masking already in the input (lowercase) is kept.
 *
 * Masked bases are only skipped when lastz looks for seeds; they are still
 * aligned, so masking mostly makes the pairwise alignment faster and keeps
 * repeats from multiplying alignments.
 */
#include <ctype.h>
#include <getopt.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#include "kseq.h"
#include "khash.h"
#include "sdust.h"

KSEQ_INIT(gzFile, gzread)
KHASH_MAP_INIT_INT64(kcount, uint32_t)

static int nt4(char c) {
    switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
    }
}

typedef struct {
    char *name, *comment, *seq;
    int64_t len;
} Rec;

/* call fn(seq position, canonical k-mer) for every k-mer without N */
#define FOR_KMERS(seq, len, k, ...)                                                                                    \
    do {                                                                                                               \
        uint64_t _mask = (k) < 32 ? ((uint64_t)1 << (2 * (k))) - 1 : ~(uint64_t)0, _f = 0, _r = 0;                    \
        int _l = 0;                                                                                                    \
        for (int64_t _i = 0; _i < (len); _i++) {                                                                       \
            int _b = nt4((seq)[_i]);                                                                                   \
            if (_b > 3) { _l = 0, _f = _r = 0; continue; }                                                             \
            _f = ((_f << 2) | _b) & _mask;                                                                             \
            _r = (_r >> 2) | ((uint64_t)(3 - _b) << (2 * ((k) - 1)));                                                  \
            if (++_l < (k)) continue;                                                                                  \
            int64_t pos = _i - (k) + 1;                                                                                \
            uint64_t kmer = _f < _r ? _f : _r;                                                                         \
            __VA_ARGS__;                                                                                                   \
        }                                                                                                              \
    } while (0)

static void usage(void) {
    fprintf(stderr,
            "Usage: icactus mask [options] IN.fa > OUT.fa\n"
            "Soft-mask repeats (high-copy k-mers) and low-complexity sequence.\n"
            "  -k K            k-mer size (default: from the genome size)\n"
            "  -p PERCENTILE   mask k-mers above this percentile of the genome's distinct\n"
            "                  k-mer counts (default 99.8)\n"
            "  -c COUNT        ... and only if they occur at least this often (default 4)\n"
            "  -l LENGTH       masked stretches shorter than this are left out (default 30)\n"
            "  -d              no sdust low-complexity masking\n"
            "  -u              discard the input's masking\n");
}

int mask_main(int argc, char *argv[]) {
    int k = 0, min_count = 4, no_dust = 0, unmask = 0;
    int64_t min_len = 30;
    double percentile = 99.8;
    int o;
    optind = 1;
    while ((o = getopt(argc, argv, "k:p:c:l:duh")) != -1) {
        switch (o) {
        case 'k': k = atoi(optarg); break;
        case 'p': percentile = atof(optarg); break;
        case 'c': min_count = atoi(optarg); break;
        case 'l': min_len = atoll(optarg); break;
        case 'd': no_dust = 1; break;
        case 'u': unmask = 1; break;
        case 'h': usage(); return 0;
        default: usage(); return 1;
        }
    }
    if (argc - optind != 1) {
        usage();
        return 1;
    }
    gzFile fp = gzopen(argv[optind], "r");
    if (fp == NULL) {
        fprintf(stderr, "icactus mask: cannot open %s\n", argv[optind]);
        return 1;
    }
    kseq_t *ks = kseq_init(fp);
    Rec *recs = NULL;
    int64_t n = 0, cap = 0, total = 0;
    while (kseq_read(ks) >= 0) {
        if (n == cap) cap = cap ? 2 * cap : 16, recs = realloc(recs, cap * sizeof(Rec));
        recs[n].name = strdup(ks->name.s);
        recs[n].comment = ks->comment.l ? strdup(ks->comment.s) : NULL;
        recs[n].seq = strdup(ks->seq.s);
        recs[n].len = ks->seq.l;
        if (unmask)
            for (int64_t i = 0; i < recs[n].len; i++) recs[n].seq[i] = toupper((unsigned char)recs[n].seq[i]);
        total += recs[n].len;
        n++;
    }
    kseq_destroy(ks);
    gzclose(fp);

    // k: about one expected occurrence of a random k-mer (both strands)
    if (k <= 0) {
        k = (int)ceil(log((double)(2 * total > 16 ? 2 * total : 16)) / log(4.0)) + 1;
        if (k < 11) k = 11;
        if (k > 31) k = 31;
    }
    khash_t(kcount) *h = kh_init(kcount);
    for (int64_t r = 0; r < n; r++) {
        FOR_KMERS(recs[r].seq, recs[r].len, k, {
            int absent;
            khint_t it = kh_put(kcount, h, kmer, &absent);
            if (absent) kh_val(h, it) = 0;
            kh_val(h, it)++;
            (void)pos;
        });
    }
    // the count at the percentile of distinct k-mers
    uint32_t max_c = 0;
    for (khint_t it = kh_begin(h); it != kh_end(h); it++)
        if (kh_exist(h, it) && kh_val(h, it) > max_c) max_c = kh_val(h, it);
    int64_t *hist = calloc((size_t)max_c + 2, sizeof(int64_t)), distinct = 0;
    for (khint_t it = kh_begin(h); it != kh_end(h); it++)
        if (kh_exist(h, it)) hist[kh_val(h, it)]++, distinct++;
    uint32_t threshold = max_c + 1;
    int64_t below = 0;
    for (uint32_t c = 0; c <= max_c; c++) {
        below += hist[c];
        if ((double)below >= distinct * percentile / 100.0) { threshold = c + 1; break; }
    }
    if (threshold < (uint32_t)min_count) threshold = min_count;
    free(hist);

    int64_t masked_rep = 0, masked_dust = 0, masked_before = 0;
    for (int64_t r = 0; r < n; r++) {
        Rec *rc = &recs[r];
        for (int64_t i = 0; i < rc->len; i++) masked_before += islower((unsigned char)rc->seq[i]) != 0;
        char *m = calloc(rc->len + 1, 1);
        // high-copy k-mers: the stretches they cover
        int64_t run_start = -1, run_end = -1;
        FOR_KMERS(rc->seq, rc->len, k, {
            khint_t it = kh_get(kcount, h, kmer);
            if (kh_val(h, it) < threshold) continue;
            if (run_start >= 0 && pos <= run_end) {
                run_end = pos + k;
            } else {
                if (run_start >= 0 && run_end - run_start >= min_len) memset(m + run_start, 1, run_end - run_start);
                run_start = pos, run_end = pos + k;
            }
        });
        if (run_start >= 0 && run_end - run_start >= min_len) memset(m + run_start, 1, run_end - run_start);
        for (int64_t i = 0; i < rc->len; i++) masked_rep += m[i];
        if (!no_dust && rc->len < INT32_MAX) {
            int nd = 0;
            uint64_t *d = sdust(0, (const uint8_t *)rc->seq, (int)rc->len, 20, 64, &nd);
            for (int i = 0; i < nd; i++) {
                int64_t a = d[i] >> 32, b = (uint32_t)d[i];
                for (int64_t j = a; j < b; j++) masked_dust += !m[j], m[j] = 1;
            }
            free(d);
        }
        for (int64_t i = 0; i < rc->len; i++)
            if (m[i]) rc->seq[i] = tolower((unsigned char)rc->seq[i]);
        free(m);
        printf(">%s%s%s\n", rc->name, rc->comment ? " " : "", rc->comment ? rc->comment : "");
        for (int64_t i = 0; i < rc->len; i += 80) printf("%.*s\n", (int)(rc->len - i < 80 ? rc->len - i : 80), rc->seq + i);
    }
    int64_t masked_after = 0;
    for (int64_t r = 0; r < n; r++)
        for (int64_t i = 0; i < recs[r].len; i++) masked_after += islower((unsigned char)recs[r].seq[i]) != 0;
    fprintf(stderr,
            "icactus mask %s: k=%d, %" PRId64 " distinct k-mers, count threshold %u; repeats %" PRId64
            " bp, low complexity %" PRId64 " bp more; masked %.2f%% (was %.2f%%)\n",
            argv[optind], k, (int64_t)distinct, threshold, masked_rep, masked_dust, 100.0 * masked_after / (total ? total : 1),
            100.0 * masked_before / (total ? total : 1));
    kh_destroy(kcount, h);
    for (int64_t r = 0; r < n; r++) free(recs[r].name), free(recs[r].comment), free(recs[r].seq);
    free(recs);
    return 0;
}
