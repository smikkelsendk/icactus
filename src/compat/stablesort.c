/*
 * Builds outside glibc (WebAssembly, macOS, Windows): qsort and qsort_r as
 * stable merge sorts.
 *
 * glibc's qsort is a merge sort (stable) when it can allocate the buffer,
 * which it always can at the sizes here (glibc 2.39 brought it back);
 * Emscripten's musl qsort is a smoothsort, which orders equal elements
 * differently. A stable sort's result is fully defined, so this one gives
 * the order glibc gives, and so the same alignments as the native build.
 * glibc builds use glibc's (this file is then empty).
 */
#ifdef CC_STABLE_SORT
#include <stdlib.h>
#include <string.h>

typedef int (*cmp_r)(const void *, const void *, void *);
typedef int (*cmp_p)(const void *, const void *);

static int call_plain(const void *a, const void *b, void *f) { return ((cmp_p)f)(a, b); }

/* sort n elements of size s at b, using tmp (n * s bytes) */
static void msort(char *b, size_t n, size_t s, cmp_r cmp, void *arg, char *tmp) {
    if (n <= 1) return;
    size_t n1 = n / 2, n2 = n - n1;
    char *b2 = b + n1 * s;
    msort(b, n1, s, cmp, arg, tmp);
    msort(b2, n2, s, cmp, arg, tmp);
    char *p1 = b, *p2 = b2, *e1 = b2, *e2 = b + n * s, *t = tmp;
    while (p1 < e1 && p2 < e2) {
        if (cmp(p1, p2, arg) <= 0) memcpy(t, p1, s), p1 += s; // ties: the first half's first
        else memcpy(t, p2, s), p2 += s;
        t += s;
    }
    if (p1 < e1) memcpy(t, p1, e1 - p1), t += e1 - p1;
    memcpy(b, tmp, t - tmp); // what is left of the second half is in place
}

void cc_qsort_r(void *base, size_t n, size_t s, cmp_r cmp, void *arg) {
    if (n <= 1 || s == 0) return;
    char *tmp = malloc(n * s);
    if (tmp == NULL) abort();
    msort(base, n, s, cmp, arg, tmp);
    free(tmp);
}

void cc_qsort(void *base, size_t n, size_t s, cmp_p cmp) { cc_qsort_r(base, n, s, call_plain, (void *)cmp); }
#endif
