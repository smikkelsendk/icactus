/*
 * Force-included (-include) into every C file of icactus but lastz's, so
 * that the steps (vendored mains and icactus's own) can run in threads of
 * one process at once, each as if it were a process of its own:
 *
 *  - stdout and stderr (and printf, puts, putchar, vprintf) are the
 *    thread's: a step's output and log go to its own files. A thread started
 *    with pthread_create inherits its creator's (minimap2 writes from its
 *    worker threads); other threads (OpenMP's) write to the process's
 *    default (cc_set_default_stderr), else to the real ones.
 *  - getopt and getopt_long run one thread at a time (glibc's are not
 *    reentrant): a thread holds the lock from its first call until getopt
 *    returns -1 (or cc_getopt_release), and optind, optarg and optopt are
 *    the thread's copies.
 */
#ifndef CC_THREADIO_H
#define CC_THREADIO_H

#include <getopt.h>
#include <pthread.h>
#include <stdio.h>
#include <unistd.h>

FILE *cc_stdout(void);
FILE *cc_stderr(void);
int cc_puts(const char *s);
/* the calling thread's stdout and stderr (NULL: the default); the previous
 * ones are returned in *old_out and *old_err when not NULL */
void cc_set_stdio(FILE *out, FILE *err, FILE **old_out, FILE **old_err);
/* stderr for threads that set none (NULL: the real stderr) */
void cc_set_default_stderr(FILE *err);
/* the real stderr, whatever the thread's */
FILE *cc_real_stderr(void);

int cc_getopt(int argc, char *const argv[], const char *optstring);
int cc_getopt_long(int argc, char *const argv[], const char *optstring, const struct option *longopts, int *longindex);
/* give up the getopt lock if this thread holds it (a main that returned
 * before getopt returned -1) */
void cc_getopt_release(void);
int *cc_optind_p(void);
char **cc_optarg_p(void);
int *cc_optopt_p(void);
int *cc_opterr_p(void);

int cc_pthread_create(pthread_t *thread, const pthread_attr_t *attr, void *(*fn)(void *), void *arg);

#ifdef _WIN32
#include "posix_win.h"
#endif

/* Outside glibc, what glibc's would give, so that the output is the same
 * everywhere (src/compat/stablesort.c, glibc_rand.c):
 *  - stable sorts: glibc's qsort is a merge sort; others order equal
 *    elements otherwise (sonLib's safesort.h then takes glibc's qsort_r)
 *  - rand, srand and rand_r: glibc's generators (not WebAssembly's: musl's,
 *    as it always had) */
#if defined(__EMSCRIPTEN__) || !defined(__GLIBC__)
#define CC_STABLE_SORT 1
#include <stdlib.h>
void cc_qsort(void *base, size_t n, size_t s, int (*cmp)(const void *, const void *));
void cc_qsort_r(void *base, size_t n, size_t s, int (*cmp)(const void *, const void *, void *), void *arg);
#define qsort cc_qsort
#define qsort_r cc_qsort_r
#endif
#if !defined(__EMSCRIPTEN__) && !defined(__GLIBC__)
#define CC_GLIBC_RAND 1
int cc_rand(void);
void cc_srand(unsigned seed);
int cc_rand_r(unsigned *seed);
#undef RAND_MAX
#define RAND_MAX 2147483647
#define rand() cc_rand()
#define srand(s) cc_srand(s)
#define rand_r(s) cc_rand_r(s)
#endif

#ifndef CC_THREADIO_IMPL
#undef stdout
#undef stderr
#define stdout (cc_stdout())
#define stderr (cc_stderr())
#define printf(...) fprintf(stdout, __VA_ARGS__)
#define vprintf(f, a) vfprintf(stdout, f, a)
#define puts(s) cc_puts(s)
#define putchar(c) putc(c, stdout)
#define getopt(c, v, s) cc_getopt(c, v, s)
#define getopt_long(c, v, s, l, i) cc_getopt_long(c, v, s, l, i)
#define optind (*cc_optind_p())
#define optarg (*cc_optarg_p())
#define optopt (*cc_optopt_p())
#define opterr (*cc_opterr_p())
#define pthread_create cc_pthread_create
#endif

#endif
