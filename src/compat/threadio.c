/* Thread-local stdio and serialized getopt: see threadio.h. Built with
 * CC_THREADIO_IMPL, so the names here are the real ones. */
#include "threadio.h"

#include <stdlib.h>

static __thread FILE *t_out, *t_err;
static FILE *default_err;

FILE *cc_stdout(void) { return t_out ? t_out : stdout; }

FILE *cc_stderr(void) {
    if (t_err) return t_err;
    FILE *d = __atomic_load_n(&default_err, __ATOMIC_ACQUIRE);
    return d ? d : stderr;
}

FILE *cc_real_stderr(void) { return stderr; }

int cc_puts(const char *s) {
    FILE *f = cc_stdout();
    return fputs(s, f) == EOF || putc('\n', f) == EOF ? EOF : 1;
}

void cc_set_stdio(FILE *out, FILE *err, FILE **old_out, FILE **old_err) {
    if (old_out) *old_out = t_out;
    if (old_err) *old_err = t_err;
    t_out = out, t_err = err;
}

void cc_set_default_stderr(FILE *err) { __atomic_store_n(&default_err, err, __ATOMIC_RELEASE); }

/* ---- getopt ---- */

static pthread_mutex_t getopt_lock = PTHREAD_MUTEX_INITIALIZER;
static __thread int holding, t_optind = 1, t_optopt = '?', t_opterr = 1;
static __thread char *t_optarg;

int *cc_optind_p(void) { return &t_optind; }
char **cc_optarg_p(void) { return &t_optarg; }
int *cc_optopt_p(void) { return &t_optopt; }
int *cc_opterr_p(void) { return &t_opterr; }

static void take(void) {
    if (holding) return;
    pthread_mutex_lock(&getopt_lock);
    holding = 1;
#if defined(__APPLE__) || defined(__FreeBSD__)
    optreset = 1, optind = 1; // BSD's getopt: start over (a new argv)
#else
    optind = 0; // glibc, musl and MinGW: start over (a new argv)
#endif
    opterr = t_opterr;
}

static int done(int r) {
    t_optind = optind, t_optarg = optarg, t_optopt = optopt;
    if (r == -1) cc_getopt_release();
    return r;
}

void cc_getopt_release(void) {
    if (!holding) return;
    holding = 0;
    pthread_mutex_unlock(&getopt_lock);
}

int cc_getopt(int argc, char *const argv[], const char *optstring) {
    take();
    return done(getopt(argc, argv, optstring));
}

int cc_getopt_long(int argc, char *const argv[], const char *optstring, const struct option *longopts,
                   int *longindex) {
    take();
    return done(getopt_long(argc, argv, optstring, longopts, longindex));
}

/* ---- threads inherit their creator's stdio ---- */

typedef struct {
    void *(*fn)(void *);
    void *arg;
    FILE *out, *err;
} Start;

static void *start(void *p) {
    Start s = *(Start *)p;
    free(p);
    t_out = s.out, t_err = s.err;
    return s.fn(s.arg);
}

int cc_pthread_create(pthread_t *thread, const pthread_attr_t *attr, void *(*fn)(void *), void *arg) {
    Start *s = malloc(sizeof(Start));
    if (s == NULL) return 12; // ENOMEM
    *s = (Start){ fn, arg, t_out, t_err };
    int r = pthread_create(thread, attr, start, s);
    if (r != 0) free(s);
    return r;
}
