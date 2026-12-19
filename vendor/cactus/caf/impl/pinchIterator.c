/*
 * stPinchIterator.c
 *
 *  Created on: 21 Mar 2012
 *      Author: benedictpaten
 */

#include <stdlib.h>
#include "sonLib.h"
#include "stPinchGraphs.h"
#include "stPinchIterator.h"
#include "paf.h"
#include "cactus.h"

stPinch *stPinchIterator_getNext(stPinchIterator *pinchIterator, stPinch *pinchToFillOut) {
    stPinch *pinch;
    while (1) {
        pinch = pinchIterator->getNextAlignment(pinchIterator->alignmentArg, pinchToFillOut);
        if (pinch == NULL || pinchIterator->alignmentTrim <= 0) {
            break;
        }
        pinch->start1 += pinchIterator->alignmentTrim;
        pinch->start2 += pinchIterator->alignmentTrim;
        pinch->length -= 2 * pinchIterator->alignmentTrim;
        if (pinch->length > 0) {
            break;
        }
    }
    return pinch;
}

void stPinchIterator_reset(stPinchIterator *pinchIterator) {
    pinchIterator->alignmentArg = pinchIterator->startAlignmentStack(pinchIterator->alignmentArg);
}

void stPinchIterator_destruct(stPinchIterator *pinchIterator) {
    pinchIterator->destructAlignmentArg(pinchIterator->alignmentArg);
    free(pinchIterator);
}

typedef struct _pairwiseAlignmentToPinch {
    void *alignmentArg;
    Paf *(*getPairwiseAlignment)(void *);
    Paf *paf;
    int64_t xCoordinate, yCoordinate, xName, yName;
    int64_t op_index;
    bool freeAlignments;
} PairwiseAlignmentToPinch;

static PairwiseAlignmentToPinch *pairwiseAlignmentToPinch_construct(void *alignmentArg,
        Paf *(*getPairwiseAlignment)(void *), bool freeAlignments) {
    PairwiseAlignmentToPinch *pairwiseAlignmentToPinch = st_calloc(1, sizeof(PairwiseAlignmentToPinch));
    pairwiseAlignmentToPinch->alignmentArg = alignmentArg;
    pairwiseAlignmentToPinch->getPairwiseAlignment = getPairwiseAlignment;
    pairwiseAlignmentToPinch->freeAlignments = freeAlignments;
    return pairwiseAlignmentToPinch;
}

static stPinch *pairwiseAlignmentToPinch_getNext(PairwiseAlignmentToPinch *pA, stPinch *pinchToFillOut) {
    while (1) {
        if (pA->paf == NULL) {
            pA->paf = pA->getPairwiseAlignment(pA->alignmentArg);
            if (pA->paf == NULL) {
                return NULL;
            }
            pA->op_index = 0;
            pA->xCoordinate = pA->paf->same_strand ? pA->paf->query_start : pA->paf->query_end;
            pA->yCoordinate = pA->paf->target_start;
            pA->xName = cactusMisc_stringToName(pA->paf->query_name);
            pA->yName = cactusMisc_stringToName(pA->paf->target_name);
        }
        int64_t n = cigar_count(pA->paf->cigar);
        while (pA->op_index < n) {
            CigarRecord *rec = cigar_get(pA->paf->cigar, pA->op_index);
            assert(rec->length >= 1);
            if (rec->op == match || rec->op == sequence_match || rec->op == sequence_mismatch) {
                // Make maximal length (in case run of sequence matches and mismatches)
                int64_t i = 0; // Represents the length of the previous matches in the sequence
                while (pA->op_index + 1 < n) {
                    CigarRecord *next_rec = cigar_get(pA->paf->cigar, pA->op_index + 1);
                    if (next_rec->op != match && next_rec->op != sequence_match &&
                        next_rec->op != sequence_mismatch) break;
                    i += rec->length;
                    pA->op_index++;
                    rec = cigar_get(pA->paf->cigar, pA->op_index);
                }
                if (pA->paf->same_strand) {
                    stPinch_fillOut(pinchToFillOut, pA->xName, pA->yName, pA->xCoordinate,
                                    pA->yCoordinate, i + rec->length, 1);
                    pA->xCoordinate += i + rec->length;
                } else {
                    pA->xCoordinate -= i + rec->length;
                    stPinch_fillOut(pinchToFillOut, pA->xName, pA->yName, pA->xCoordinate,
                                    pA->yCoordinate, i + rec->length, 0);
                }
                pA->yCoordinate += i + rec->length;
                pA->op_index++;
                return pinchToFillOut;
            }
            if (rec->op != query_delete) {
                pA->xCoordinate += pA->paf->same_strand ? rec->length : -rec->length;
            }
            if (rec->op != query_insert) {
                pA->yCoordinate += rec->length;
            }
            pA->op_index++;
        }
        if (pA->paf->same_strand) {
            assert(pA->xCoordinate == pA->paf->query_end);
        }
        else {
            assert(pA->xCoordinate == pA->paf->query_start);
        }
        assert(pA->yCoordinate == pA->paf->target_end);
        if (pA->freeAlignments) {
            paf_destruct(pA->paf);
        }
        pA->paf = NULL;
    }
    return NULL;
}

static PairwiseAlignmentToPinch *pairwiseAlignmentToPinch_resetForFile(PairwiseAlignmentToPinch *pA) {
    fseek(pA->alignmentArg, 0, SEEK_SET);
    pA->paf = NULL;
    return pA;
}

static void pairwiseAlignmentToPinch_destructForFile(PairwiseAlignmentToPinch *pA) {
    fclose(pA->alignmentArg);
    free(pA);
}

stPinchIterator *stPinchIterator_constructFromFile(const char *alignmentFile) {
    stPinchIterator *pinchIterator = st_calloc(1, sizeof(stPinchIterator));
    pinchIterator->alignmentArg = pairwiseAlignmentToPinch_construct(fopen(alignmentFile, "r"),
            (Paf *(*)(void *)) paf_read2, 1);
    pinchIterator->getNextAlignment = (stPinch *(*)(void *, stPinch *)) pairwiseAlignmentToPinch_getNext;
    pinchIterator->destructAlignmentArg = (void(*)(void *)) pairwiseAlignmentToPinch_destructForFile;
    pinchIterator->startAlignmentStack = (void *(*)(void *)) pairwiseAlignmentToPinch_resetForFile;
    return pinchIterator;
}

/* icactus: in this process instead of through awk | sort | cut, in the same
 * order as `LC_ALL=C sort -s -k1,1nr` on the AS:i score (0 without one):
 * highest score first, lines of equal score in their order in the file */
typedef struct {
    char *line;
    int64_t score, index;
} ScoredLine;

static int scoredLine_cmp(const void *a, const void *b) {
    const ScoredLine *x = a, *y = b;
    if (x->score != y->score) return x->score > y->score ? -1 : 1;
    return x->index < y->index ? -1 : (x->index > y->index ? 1 : 0);
}

static int64_t line_score(const char *line) {
    const char *p = line;
    for (int col = 1; *p != '\0' && *p != '\n'; col++) { // columns 13 on, as the awk script
        const char *end = p + strcspn(p, "\t\n");
        if (col >= 13 && end - p >= 5 && strncmp(p, "AS:i:", 5) == 0) return strtoll(p + 5, NULL, 10);
        p = *end == '\t' ? end + 1 : end;
    }
    return 0;
}

void stPinchIterator_sortFileByScoreInDescendingOrder(const char *alignmentFile, const char *sortedFile) {
    FILE *in = fopen(alignmentFile, "r");
    if (in == NULL) st_errAbort("Encountered an error when sorting the alignments in file: %s\n", alignmentFile);
    int64_t n = 0, cap = 1024;
    ScoredLine *lines = st_malloc(cap * sizeof(ScoredLine));
    char *line = NULL;
    size_t line_cap = 0;
    ssize_t len;
    while ((len = getline(&line, &line_cap, in)) > 0) {
        if (n == cap) lines = st_realloc(lines, (cap *= 2) * sizeof(ScoredLine));
        lines[n].line = stString_copy(line);
        lines[n].score = line_score(line);
        lines[n].index = n;
        n++;
    }
    free(line);
    fclose(in);
    qsort(lines, n, sizeof(ScoredLine), scoredLine_cmp);
    FILE *out = fopen(sortedFile, "w");
    if (out == NULL) st_errAbort("Encountered an error when sorting the alignments in file: %s\n", alignmentFile);
    for (int64_t i = 0; i < n; i++) {
        fputs(lines[i].line, out);
        size_t l = strlen(lines[i].line);
        if (l == 0 || lines[i].line[l - 1] != '\n') fputc('\n', out); // as cut, which ends every line
        free(lines[i].line);
    }
    free(lines);
    if (fclose(out) != 0) st_errAbort("Encountered an error when sorting the alignments in file: %s\n", alignmentFile);
}

stSortedSetIterator *startAlignmentStackForAlignedPairs(stSortedSetIterator *it) {
    while (stSortedSet_getPrevious(it) != NULL) {
        ;
    }
    return it;
}

stPinchIterator *stPinchIterator_constructFromAlignedPairs(stSortedSet *alignedPairs,
        stPinch *(*getNextAlignedPairAlignment)(stSortedSetIterator *, stPinch *)) {
    stPinchIterator *pinchIterator = st_calloc(1, sizeof(stPinchIterator));
    pinchIterator->alignmentArg = stSortedSet_getIterator(alignedPairs);
    pinchIterator->getNextAlignment = (stPinch *(*)(void *, stPinch *)) getNextAlignedPairAlignment;
    pinchIterator->destructAlignmentArg = (void(*)(void *)) stSortedSet_destructIterator;
    pinchIterator->startAlignmentStack = (void *(*)(void *)) startAlignmentStackForAlignedPairs;
    return pinchIterator;
}

void stPinchIterator_setTrim(stPinchIterator *pinchIterator, int64_t alignmentTrim) {
    pinchIterator->alignmentTrim = alignmentTrim;
}
