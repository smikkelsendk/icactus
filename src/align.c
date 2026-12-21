/*
 * icactus align: the progressive driver, in place of Cactus's Python/Toil
 * workflow (cactus_progressive.py, local_alignment.py, cactus_workflow.py).
 *
 * For each ancestor, children before parents, it does what upstream's
 * progressive_step does, with the same programs and arguments:
 *
 *   1. lastz (or minimap2) between every pair of the ancestor's children,
 *      and from each child to the outgroups, closest first: after each
 *      outgroup only the parts of the child that are still unaligned (plus
 *      flanks) are aligned to the next one;
 *   2. paffy chain / tile / trim / filter, ingroups and outgroups separately;
 *   3. the outgroups trimmed to what aligned (plus flanks);
 *   4. cactus_consolidated, which builds the cactus graph, the block
 *      alignments and the ancestral sequence (the parent's input).
 *
 * Each step is a subcommand of this binary, run in a thread of this process
 * (src/compat/threadio.h gives each thread its own stdout and stderr), or
 * with --subprocesses (and for lastz, whose globals are not per thread) as a
 * process of its own (posix_spawn of itself). Jobs and independent levels
 * run in threads at once; cactus_consolidated (OpenMP-parallel itself, with
 * process-wide state) runs one at a time. A work directory keeps every
 * intermediate file, so that each stage can be compared with upstream's. The levels are then composed into MAF
 * (c2h_maf.c), in place of HAL and hal2maf.
 *
 * Not yet: Red repeat masking (the input's own soft-masking is used; with
 * --preprocessed, FASTAs that went through upstream's preprocessing can be
 * given), FastGA, GPU lastz, unmasking, large-input splitting of the
 * chaining (only matters for parallelism), HAL output.
 */
#include <errno.h>
#include <fcntl.h>
#include <ftw.h>
#include <getopt.h>
#include <pthread.h>
#include <inttypes.h>
#include <limits.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>
#include <unistd.h>
#include <zlib.h>
#ifndef ICACTUS_NO_PROCESSES
#include <spawn.h>
#include <sys/wait.h>
#endif
#ifdef __APPLE__
#include <mach-o/dyld.h> // _NSGetExecutablePath
#endif

/* fopen's "e" (close on exec): glibc's; elsewhere spawned programs get only
 * the files given them (POSIX_SPAWN_CLOEXEC_DEFAULT on macOS), or there are
 * none (Windows: no processes) */
#ifdef __GLIBC__
#define FOPEN_E "e"
#else
#define FOPEN_E ""
#endif

#include "sonLib.h"
#include "c2h_maf.h"
#include "cactus_params_parser.h"
#include "config.h"
#include "level.h"
#include "pafpipe.h"
#include "seqfile.h"
#include "species_tree.h"

/* ------------------------------------------------------------------ */
/* context                                                             */

/* where --mapper auto sends distant pairs: lastz, a program of its own, or
 * (built without programs, ICACTUS_NO_PROCESSES: WebAssembly) pairalign */
#ifdef ICACTUS_NO_PROCESSES
#define FAR_MAPPER "pairalign"
#else
#define FAR_MAPPER "lastz"
#endif

typedef struct {
    char self[PATH_MAX]; // this binary
    char *work;          // work directory (absolute)
    int threads;
    CactusParams *params;
    char *log_path;      // stderr of every command
    char *commands_path; // every command line
    int verbose;
    bool subprocesses;   // run each step as a command, as upstream (the reference path)
    int64_t n_lastz, n_minimap2, n_pairalign; // jobs prepared since the last report
    const char *level;   // what the steps run for (steps.tsv)
} Ctx;

/* steps.tsv in the work directory: every step (start and length in
 * seconds from the start, time waiting for consolidated's lock, the level,
 * the command, here or a process) and every message (mark); for
 * tools/timeline.py */
static FILE *steps_file;
static struct timespec t_start;

static double since_start(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (t.tv_sec - t_start.tv_sec) + (t.tv_nsec - t_start.tv_nsec) / 1e9;
}

static void msg(Ctx *c, const char *fmt, ...) {
    (void)c;
    va_list ap;
    va_start(ap, fmt);
    time_t now = time(NULL);
    struct tm tm;
    char ts[32];
    strftime(ts, sizeof(ts), "%H:%M:%S", localtime_r(&now, &tm));
    char *text = NULL; // one write: levels report from threads
    if (vasprintf(&text, fmt, ap) < 0) text = NULL;
    fprintf(stderr, "[icactus %s] %s\n", ts, text ? text : fmt);
    if (steps_file) fprintf(steps_file, "mark\t%.3f\t0\t0\t%s\t%s\t-\n", since_start(), c && c->level ? c->level : "-",
                            text ? text : fmt);
    free(text);
    va_end(ap);
}

static const char *blast_attr(Ctx *c, const char *name) {
    XmlNode *b = xmlNode_child(c->params->root, "blast");
    const char *v = b ? xmlNode_attr(b, name) : NULL;
    if (v == NULL) st_errAbort("icactus: the config has no <blast %s>", name);
    return v;
}

static const char *blast_attr_opt(Ctx *c, const char *name, const char *def) {
    XmlNode *b = xmlNode_child(c->params->root, "blast");
    const char *v = b ? xmlNode_attr(b, name) : NULL;
    return v ? v : def;
}

/* ------------------------------------------------------------------ */
/* files                                                               */

static void mkdirs(const char *path) {
    char *p = stString_copy(path);
    for (char *s = p + 1; *s; s++) {
        if (*s != '/') continue;
        *s = '\0';
        if (mkdir(p, 0755) != 0 && errno != EEXIST) st_errAbort("icactus: cannot create %s: %s", p, strerror(errno));
        *s = '/';
    }
    if (mkdir(p, 0755) != 0 && errno != EEXIST) st_errAbort("icactus: cannot create %s: %s", p, strerror(errno));
    free(p);
}

static void link_file(const char *target, const char *link_path) {
    unlink(link_path);
    if (symlink(target, link_path) != 0) st_errAbort("icactus: cannot link %s: %s", link_path, strerror(errno));
}

/* concatenate files (NULL-terminated list) into out */
static void cat_files(const char *out, stList *files) {
    FILE *o = fopen(out, "w");
    if (o == NULL) st_errAbort("icactus: cannot write %s", out);
    char buf[1 << 16];
    for (int64_t i = 0; i < stList_length(files); i++) {
        FILE *f = fopen(stList_get(files, i), "r");
        if (f == NULL) st_errAbort("icactus: cannot read %s", (char *)stList_get(files, i));
        size_t n;
        while ((n = fread(buf, 1, sizeof(buf), f)) > 0) fwrite(buf, 1, n, o);
        fclose(f);
    }
    fclose(o);
}

static void copy_file(const char *from, const char *to) {
    stList *l = stList_construct();
    stList_append(l, (void *)from);
    cat_files(to, l);
    stList_destruct(l);
}

/* each line of in, through fn (which may change it in place and returns
 * whether to keep it), to out */
static void filter_lines(const char *in, const char *out, bool (*fn)(char *line, void *arg), void *arg) {
    FILE *i = fopen(in, "r"), *o = fopen(out, "w");
    if (i == NULL || o == NULL) st_errAbort("icactus: cannot filter %s into %s", in, out);
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, i) > 0)
        if (fn(line, arg)) fputs(line, o);
    free(line);
    fclose(i);
    fclose(o);
}

/* sed 's/tp:A:[SI]/tp:A:P/': the leftmost match only */
static bool tag_primary(char *line, void *arg) {
    (void)arg;
    for (char *p = strstr(line, "tp:A:"); p != NULL; p = strstr(p + 1, "tp:A:"))
        if (p[5] == 'S' || p[5] == 'I') { p[5] = 'P'; break; }
    return true;
}

static bool is_constraint(const char *line) {
    const char *p = strstr(line, "\tct:i:1");
    while (p != NULL) {
        if (p[7] == '\t' || p[7] == '\n' || p[7] == '\0') return true;
        p = strstr(p + 1, "\tct:i:1");
    }
    return false;
}

static bool keep_primary(char *line, void *arg) { // grep -v -e 'tp:A:S' -e constraints
    (void)arg;
    return strstr(line, "tp:A:S") == NULL && !is_constraint(line);
}

static bool keep_constraint(char *line, void *arg) {
    (void)arg;
    return is_constraint(line);
}

static bool keep_secondary(char *line, void *arg) {
    (void)arg;
    return strstr(line, "tp:A:S") != NULL;
}

static bool file_empty(const char *path) {
    struct stat st;
    return stat(path, &st) != 0 || st.st_size == 0;
}

/* ------------------------------------------------------------------ */
/* commands                                                            */

typedef struct {
    stList *argv; // char *; argv[0] is the subcommand (dispatch by name)
    char *cwd, *in, *out;
    char *err; // its stderr, if not the log
    char *spawn_err; // (a process's own stderr while it runs, then added to err)
    bool append;
} Cmd;

static Cmd *cmd_new(const char *cwd, const char *out, bool append) {
    Cmd *c = st_calloc(1, sizeof(Cmd));
    c->argv = stList_construct3(0, free);
    c->cwd = cwd ? stString_copy(cwd) : NULL;
    c->out = out ? stString_copy(out) : NULL;
    c->append = append;
    return c;
}

static void cmd_free(void *p) {
    Cmd *c = p;
    stList_destruct(c->argv);
    free(c->cwd), free(c->in), free(c->out), free(c->err), free(c->spawn_err), free(c);
}

static void cmd_arg(Cmd *c, const char *a) { stList_append(c->argv, stString_copy(a)); }

static void cmd_args(Cmd *c, ...) { // NULL-terminated
    va_list ap;
    va_start(ap, c);
    for (const char *a; (a = va_arg(ap, const char *)) != NULL;) cmd_arg(c, a);
    va_end(ap);
}

static void cmd_split_args(Cmd *c, const char *s) { // words of s
    stList *w = stString_split(s);
    for (int64_t i = 0; i < stList_length(w); i++) cmd_arg(c, stList_get(w, i));
    stList_destruct(w);
}

static void log_cmd(Ctx *ctx, Cmd *c) {
    char *line = stString_join2(" ", c->argv);
    char *full = stString_print("%s%s%s%s%s\n", line, c->in ? " < " : "", c->in ? c->in : "",
                                c->out ? (c->append ? " >> " : " > ") : "", c->out ? c->out : "");
    int fd = open(ctx->commands_path, O_WRONLY | O_CREAT | O_APPEND, 0644);
    if (fd >= 0) {
        if (write(fd, full, strlen(full)) < 0) { /* best effort */ }
        close(fd);
    }
    if (ctx->verbose > 1) fprintf(stderr, "  %s", full);
    free(line), free(full);
}

/* where a command's stderr goes */
static const char *cmd_err(Ctx *ctx, Cmd *c) { return c->err ? c->err : ctx->log_path; }

/* A step's messages are kept apart while it runs (steps run at once write
 * to the same log), then added to its log in one piece; when it fails, the
 * last of them are shown too, so the reason is on screen. */
static void add_to_log(const char *path, const char *buf, size_t len) {
    if (len == 0) return;
    FILE *f = fopen(path, "a" FOPEN_E);
    if (f == NULL) return;
    fwrite(buf, 1, len, f);
    fclose(f);
}

static void show_last_lines(const char *buf, size_t len, int max) {
    size_t start = len;
    int lines = 0;
    while (start > 0 && lines < max) { // back over max non-empty lines
        size_t end = start;
        while (end > 0 && (buf[end - 1] == '\n' || buf[end - 1] == '\r')) end--;
        if (end == 0) break;
        size_t b = end;
        while (b > 0 && buf[b - 1] != '\n') b--;
        start = b, lines++;
    }
    FILE *e = cc_real_stderr();
    for (size_t i = start; i < len;) {
        size_t j = i;
        while (j < len && buf[j] != '\n') j++;
        if (j > i) fprintf(e, "  | %.*s\n", (int)(j - i), buf + i);
        i = j + 1;
    }
}

static char *read_all(const char *path, size_t *len) {
    *len = 0;
    FILE *f = fopen(path, "rb" FOPEN_E);
    if (f == NULL) return NULL;
    char *buf = NULL;
    size_t cap = 0, n;
    char tmp[65536];
    while ((n = fread(tmp, 1, sizeof(tmp), f)) > 0) {
        if (*len + n > cap) buf = st_realloc(buf, cap = (*len + n) * 2);
        memcpy(buf + *len, tmp, n), *len += n;
    }
    fclose(f);
    return buf;
}

/* start a command: a process of this binary (which dispatches on argv[0]),
 * in c->cwd, with stdin c->in, stdout c->out and stderr the log */
#ifndef ICACTUS_NO_PROCESSES
extern char **environ;
#endif

#ifndef ICACTUS_NO_PROCESSES
static pid_t cmd_start(Ctx *ctx, Cmd *c) {
    log_cmd(ctx, c);
    // no fflush(NULL): the child's image is replaced, so there is no stdio
    // buffer to duplicate; and since glibc 2.41 it also resets input streams,
    // under other threads reading theirs (corrupt PAF lines in paffy)
    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    if (c->cwd) posix_spawn_file_actions_addchdir_np(&fa, c->cwd);
    if (c->in) posix_spawn_file_actions_addopen(&fa, 0, c->in, O_RDONLY, 0);
    if (c->out)
        posix_spawn_file_actions_addopen(&fa, 1, c->out, O_WRONLY | O_CREAT | (c->append ? O_APPEND : O_TRUNC), 0644);
    posix_spawn_file_actions_addopen(&fa, 2, c->spawn_err ? c->spawn_err : cmd_err(ctx, c), O_WRONLY | O_CREAT | O_APPEND, 0644);
    int64_t n = stList_length(c->argv);
    char **argv = st_malloc((n + 1) * sizeof(char *));
    for (int64_t i = 0; i < n; i++) argv[i] = stList_get(c->argv, i);
    argv[n] = NULL;
    pid_t pid;
    posix_spawnattr_t *attr = NULL;
#ifdef __APPLE__ // only the files above, the others close
    posix_spawnattr_t sa;
    posix_spawnattr_init(&sa);
    posix_spawnattr_setflags(&sa, POSIX_SPAWN_CLOEXEC_DEFAULT);
    attr = &sa;
#endif
    int r = posix_spawn(&pid, ctx->self, &fa, attr, argv, environ);
    if (attr) posix_spawnattr_destroy(attr);
    posix_spawn_file_actions_destroy(&fa);
    free(argv);
    if (r != 0) st_errAbort("icactus: cannot start %s: %s", (char *)stList_get(c->argv, 0), strerror(r));
    return pid;
}

static void cmd_check(Ctx *ctx, Cmd *c, int status) {
    size_t len = 0;
    char *buf = c->spawn_err ? read_all(c->spawn_err, &len) : NULL;
    if (c->spawn_err) add_to_log(cmd_err(ctx, c), buf, len), unlink(c->spawn_err);
    bool ok = WIFEXITED(status) && WEXITSTATUS(status) == 0;
    if (!ok && buf) show_last_lines(buf, len, 5);
    free(buf);
    if (ok) return;
    char *line = stString_join2(" ", c->argv);
    st_errAbort("icactus: command failed (%s %d): %s\n  (its messages are in %s)",
                WIFEXITED(status) ? "exit status" : "signal", WIFEXITED(status) ? WEXITSTATUS(status) : WTERMSIG(status),
                line, cmd_err(ctx, c));
}
#endif

/* ------------------------------------------------------------------ */
/* commands in this process                                            */

/* The subcommands that can run here, by name: their mains are called with
 * the command's argv, in the calling thread, with the thread's stdout and
 * stderr (threadio.h) the command's output and the log, so they write what
 * a process of their own would. They run in the work directory's absolute
 * paths, not in c->cwd (the directory is the process's). */
int cactus_consolidated_main(int argc, char *argv[]);
int sanitize_fasta_headers_main(int argc, char *argv[]);
int mask_main(int argc, char *argv[]);
int fit_minimap2_main(int argc, char *argv[]);
int pairalign_main(int argc, char *argv[]);
int minimap2_main(int argc, char *argv[]);
int paffy_dechunk_main(int argc, char *argv[]);
int paffy_invert_main(int argc, char *argv[]);
int paffy_left_align_main(int argc, char *argv[]);
int paffy_to_bed_main(int argc, char *argv[]);
int paffy_upconvert_main(int argc, char *argv[]);
int faffy_chunk_main(int argc, char *argv[]);
int faffy_extract_main(int argc, char *argv[]);

static const struct {
    const char *name, *sub;
    int (*fn)(int, char **);
} inprocess[] = {
    { "cactus_consolidated", NULL, cactus_consolidated_main },
    { "cactus_sanitizeFastaHeaders", NULL, sanitize_fasta_headers_main },
    { "mask", NULL, mask_main },
    { "fit_minimap2", NULL, fit_minimap2_main },
    { "pairalign", NULL, pairalign_main },
    { "minimap2", NULL, minimap2_main },
    { "paffy", "dechunk", paffy_dechunk_main },
    { "paffy", "invert", paffy_invert_main },
    { "paffy", "left_align", paffy_left_align_main },
    { "paffy", "to_bed", paffy_to_bed_main },
    { "paffy", "upconvert", paffy_upconvert_main },
    { "faffy", "chunk", faffy_chunk_main },
    { "faffy", "extract", faffy_extract_main },
};

/* a command that exits instead of returning (st_errAbort) takes this process
 * with it: say which, on the real stderr (atexit runs in the thread that
 * exits) */
static __thread struct {
    Cmd *cmd;
    const char *log_path;
    FILE *msgs;     // its messages (a memory stream), until it ends
    char **buf;
    size_t *len;
} running_here;

static void running_here_exit(void) {
    if (running_here.cmd == NULL) return;
    fflush(NULL);
    fflush(running_here.msgs); // (fflush(NULL) does not update a memory stream's buffer)
    add_to_log(running_here.log_path, *running_here.buf, *running_here.len);
    show_last_lines(*running_here.buf, *running_here.len, 5);
    char *line = stString_join2(" ", running_here.cmd->argv);
    fprintf(cc_real_stderr(), "icactus: command failed: %s\n  (its messages are in %s)\n", line,
            running_here.log_path);
    free(line);
}

/* cactus_consolidated: one at a time in this process (its OpenMP threads
 * share process-wide state); while one runs, another runs as a process of
 * its own, or (built without processes, ICACTUS_NO_PROCESSES) waits */
static pthread_mutex_t consolidated_lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_once_t hook_once = PTHREAD_ONCE_INIT;
static void hook_exit(void) { atexit(running_here_exit); }

static __thread double last_wait; // of the last cmd_run_here, for consolidated's lock

static bool cmd_run_here(Ctx *ctx, Cmd *c) {
    if (ctx->subprocesses || c->in) return false;
    int64_t n = stList_length(c->argv);
    const char *name = stList_get(c->argv, 0), *sub = n > 1 ? stList_get(c->argv, 1) : "";
    int (*fn)(int, char **) = NULL;
    int skip = 0; // paffy X ...: X's main gets argv from X
    for (size_t i = 0; i < sizeof(inprocess) / sizeof(inprocess[0]); i++) {
        if (strcmp(name, inprocess[i].name) != 0) continue;
        if (inprocess[i].sub && strcmp(sub, inprocess[i].sub) != 0) continue;
        fn = inprocess[i].fn, skip = inprocess[i].sub ? 1 : 0;
        break;
    }
    if (fn == NULL) return false;
    pthread_once(&hook_once, hook_exit);
    bool consolidated = strcmp(name, "cactus_consolidated") == 0;
    struct timespec t0, t1, t2;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    if (consolidated && pthread_mutex_trylock(&consolidated_lock) != 0) {
#ifdef ICACTUS_NO_PROCESSES
        pthread_mutex_lock(&consolidated_lock);
#else
        return false;
#endif
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    last_wait = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;

    log_cmd(ctx, c);
    char *msg_buf = NULL;
    size_t msg_len = 0;
    FILE *out = NULL, *log = open_memstream(&msg_buf, &msg_len);
    if (log == NULL) st_errAbort("icactus: out of memory");
    if (c->out) {
        out = fopen(c->out, c->append ? "a" FOPEN_E : "w" FOPEN_E);
        if (out == NULL) st_errAbort("icactus: cannot write %s: %s", c->out, strerror(errno));
    }
    FILE *old_out, *old_err;
    cc_set_stdio(out, log, &old_out, &old_err);
    running_here.cmd = c, running_here.log_path = cmd_err(ctx, c);
    running_here.msgs = log, running_here.buf = &msg_buf, running_here.len = &msg_len;

    char **argv = st_malloc((n + 1) * sizeof(char *)); // copies: getopt permutes them
    for (int64_t i = skip; i < n; i++) argv[i - skip] = stString_copy(stList_get(c->argv, i));
    argv[n - skip] = NULL;
    int r = fn((int)(n - skip), argv);
    cc_getopt_release(); // if it returned before getopt was done
    bool write_failed = fflush(stdout) != 0 || ferror(stdout);
    for (int64_t i = 0; i < n - skip; i++) free(argv[i]);
    free(argv);

    running_here.cmd = NULL;
    cc_set_stdio(old_out, old_err, NULL, NULL);
    if (out && fclose(out) != 0) write_failed = true;
    fclose(log);
    add_to_log(cmd_err(ctx, c), msg_buf, msg_len);
    if (r != 0 || write_failed) show_last_lines(msg_buf, msg_len, 5);
    free(msg_buf);
    if (consolidated) pthread_mutex_unlock(&consolidated_lock);
    st_setLogLevel(critical); // as a new process would start
    clock_gettime(CLOCK_MONOTONIC, &t2);
    if (ctx->verbose > 1) // with -v -v: the time of each step run here
        fprintf(stderr, "  %.2f s (%.2f s waiting): %s %s\n", (t2.tv_sec - t1.tv_sec) + (t2.tv_nsec - t1.tv_nsec) / 1e9,
                (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9, name, skip ? sub : "");
    if (r != 0 || write_failed) {
        char *line = stString_join2(" ", c->argv);
        st_errAbort("icactus: command failed (%s): %s\n  (its messages are in %s)",
                    write_failed ? "cannot write its output" : "exit status", line, cmd_err(ctx, c));
    }
    return true;
}

static void cmd_run(Ctx *ctx, Cmd *c) {
    double t = since_start();
    last_wait = 0;
    bool here = cmd_run_here(ctx, c);
#ifdef ICACTUS_NO_PROCESSES
    if (!here)
        st_errAbort("icactus: %s would run as a program of its own, which this build cannot start",
                    (char *)stList_get(c->argv, 0));
#else
    if (!here) {
        static int64_t n_spawned = 0;
        free(c->spawn_err);
        c->spawn_err = stString_print("%s.%" PRIi64, cmd_err(ctx, c), __sync_fetch_and_add(&n_spawned, 1));
        pid_t pid = cmd_start(ctx, c);
        int status;
        while (waitpid(pid, &status, 0) < 0)
            if (errno != EINTR) st_errAbort("icactus: waitpid: %s", strerror(errno));
        cmd_check(ctx, c, status);
    }
#endif
    if (steps_file) {
        int64_t n = stList_length(c->argv);
        const char *name = stList_get(c->argv, 0);
        bool two = n > 1 && (strcmp(name, "paffy") == 0 || strcmp(name, "faffy") == 0);
        fprintf(steps_file, "step\t%.3f\t%.3f\t%.3f\t%s\t%s%s%s\t%s\n", t + last_wait, since_start() - t - last_wait,
                last_wait, ctx->level ? ctx->level : "-", name, two ? " " : "", two ? (char *)stList_get(c->argv, 1) : "",
                here ? "here" : "process");
    }
}

/* run a command and free it */
static void run(Ctx *ctx, Cmd *c) {
    cmd_run(ctx, c);
    cmd_free(c);
}

/* threads with room for deep recursion (the defaults can be small) */
static pthread_t thread_start(void *(*fn)(void *), void *arg) {
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setstacksize(&attr, 64 << 20);
    pthread_t t;
    int r = pthread_create(&t, &attr, fn, arg);
    pthread_attr_destroy(&attr);
    if (r != 0) st_errAbort("icactus: cannot start a thread: %s", strerror(r));
    return t;
}

/* Jobs: lists of commands that run one after the other; up to ctx->threads
 * jobs run at once, in threads, each taking the next job when it is done (a
 * failing command ends the process). Frees the jobs. */
typedef struct {
    Ctx *ctx;
    stList *jobs;
    int64_t next;
} JobPool;

static void *job_worker(void *p) {
    JobPool *pool = p;
    for (int64_t j; (j = __atomic_fetch_add(&pool->next, 1, __ATOMIC_RELAXED)) < stList_length(pool->jobs);) {
        stList *job = stList_get(pool->jobs, j);
        for (int64_t i = 0; i < stList_length(job); i++) cmd_run(pool->ctx, stList_get(job, i));
    }
    return NULL;
}

static void run_jobs(Ctx *ctx, stList *jobs) {
    int64_t n = stList_length(jobs);
    JobPool pool = { ctx, jobs, 0 };
    int nt = ctx->threads < n ? ctx->threads : (int)n;
    // fewer jobs than threads (a level has a few): pairalign, threaded
    // itself (its output is the same in any number of threads), takes its
    // share of the rest
    int share = n > 0 ? ctx->threads / (int)n : 1;
    if (share > 1) {
        char *arg = stString_print("--threads=%d", share);
        for (int64_t i = 0; i < n; i++) {
            stList *job = stList_get(jobs, i);
            for (int64_t k = 0; k < stList_length(job); k++) {
                Cmd *c = stList_get(job, k);
                if (strcmp(stList_get(c->argv, 0), "pairalign") == 0) cmd_arg(c, arg);
            }
        }
        free(arg);
    }
    if (nt <= 1) {
        job_worker(&pool);
    } else {
        pthread_t *t = st_malloc(nt * sizeof(pthread_t));
        for (int i = 0; i < nt; i++) t[i] = thread_start(job_worker, &pool);
        for (int i = 0; i < nt; i++) pthread_join(t[i], NULL);
        free(t);
    }
    for (int64_t i = 0; i < n; i++) stList_destruct(stList_get(jobs, i));
    stList_destruct(jobs);
}

static stList *job_new(void) { return stList_construct3(0, cmd_free); }

/* ------------------------------------------------------------------ */
/* pairwise alignment (make_chunked_alignments)                        */

typedef struct {
    char *out;          // the combined alignments
    stList *chunk_pafs; // per chunk pair, in order
} Chunked;

/* the chunks of a fasta (faffy chunk), cached per level by path */
static stList *chunks_of(Ctx *ctx, const char *dir, stHash *cache, const char *fasta) {
    stList *l = stHash_search(cache, (void *)fasta);
    if (l != NULL) return l;
    char *cdir = stString_print("%s/chunks/%" PRIi64, dir, (int64_t)stHash_size(cache));
    mkdirs(cdir);
    char *list_path = stString_print("%s.txt", cdir);
    Cmd *c = cmd_new(NULL, list_path, false);
    cmd_args(c, "faffy", "chunk", "-c", blast_attr(ctx, "chunkSize"), "-o", blast_attr(ctx, "overlapSize"), "--dir", cdir,
             fasta, NULL);
    run(ctx, c);
    l = stList_construct3(0, free);
    FILE *f = fopen(list_path, "r");
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        stList *w = stString_split(line);
        for (int64_t i = 0; i < stList_length(w); i++) stList_append(l, stString_copy(stList_get(w, i)));
        stList_destruct(w);
    }
    free(line);
    fclose(f);
    stHash_insert(cache, stString_copy(fasta), l);
    free(cdir), free(list_path);
    return l;
}

/* Jobs aligning every chunk of genome A to every chunk of genome B (A is the
 * target, B the query), added to jobs; chunked_finish combines them. */
static Chunked *chunked_prepare(Ctx *ctx, const char *dir, stHash *chunk_cache, const char *tag, const char *ev_a,
                                const char *fa_a, const char *ev_b, const char *fa_b, double distance, stList *jobs) {
    Chunked *ch = st_calloc(1, sizeof(Chunked));
    ch->out = stString_print("%s/%s.paf", dir, tag);
    ch->chunk_pafs = stList_construct3(0, free);
    stList *ca = chunks_of(ctx, dir, chunk_cache, fa_a), *cb = chunks_of(ctx, dir, chunk_cache, fa_b);
    // mapper auto (icactus only): minimap2 up to <blast autoMaxMinimap2Distance>
    // (default 0.10; there it aligns rearranged genomes as well as lastz, with
    // fewer false hits, in a third of the time), lastz beyond. -p 0.02 -N 100:
    // every copy a repeat or duplication has (minimap2 drops the secondary
    // hits under 0.8 of the best by default, which loses diverged paralogs)
    const char *mapper = blast_attr(ctx, "mapper");
    const char *mm2_params = blast_attr(ctx, "minimap2_params");
    if (strcmp(mapper, "auto") == 0) {
        double max_d = atof(blast_attr_opt(ctx, "autoMaxMinimap2Distance", "0.10"));
        mapper = distance <= max_d ? "minimap2" : blast_attr_opt(ctx, "autoFarMapper", FAR_MAPPER);
        mm2_params = blast_attr_opt(ctx, "autoMinimap2Params", "-x asm20 -r 1k,1k -p 0.02 -N 100");
    }
    const char *dclass = config_divergence_class(ctx->params, distance);
    for (int64_t i = 0; i < stList_length(ca); i++) {
        for (int64_t j = 0; j < stList_length(cb); j++) {
            char *jdir = stString_print("%s/%s/%" PRIi64 "_%" PRIi64, dir, tag, i, j);
            mkdirs(jdir);
            char *name_a = stString_print("%s_%" PRIi64, ev_a, i), *name_b = stString_print("%s_%" PRIi64, ev_b, j);
            char *file_a = stString_print("%s.fa", name_a), *file_b = stString_print("%s.fa", name_b);
            char *path_a = stString_print("%s/%s", jdir, file_a), *path_b = stString_print("%s/%s", jdir, file_b);
            link_file(stList_get(ca, i), path_a);
            link_file(stList_get(cb, j), path_b);
            char *paf = stString_print("%s/%s_%s.paf", jdir, name_a, name_b);
            stList *job = job_new();
            if (strcmp(mapper, "lastz") == 0 || strcmp(mapper, "pairalign") == 0) {
                // pairalign (icactus's own, in a thread of this process, so
                // with absolute paths) takes lastz's arguments
                bool here = strcmp(mapper, "pairalign") == 0 && !ctx->subprocesses;
                Cmd *c = cmd_new(jdir, paf, false);
                char *a = stString_print("%s[multiple][nameparse=darkspace]", here ? path_a : file_a);
                char *b = stString_print("%s[nameparse=darkspace]", here ? path_b : file_b);
                cmd_args(c, mapper, a, b, "--format=paf:wfmash", NULL);
                XmlNode *la = xmlNode_child(xmlNode_child(ctx->params->root, "blast"), "lastzArguments");
                const char *params = la ? xmlNode_attr(la, dclass) : NULL;
                if (params == NULL) st_errAbort("icactus: no <lastzArguments %s> in the config", dclass);
                cmd_split_args(c, params);
                stList_append(job, c);
                free(a), free(b);
                const char *left = blast_attr_opt(ctx, "leftAlign", "none");
                if (strcmp(left, "none") != 0 && strcmp(left, "0") != 0) {
                    if (strcmp(left, "left") != 0 && strcmp(left, "canonical") != 0)
                        st_errAbort("icactus: <blast leftAlign> must be none, left or canonical, not %s", left);
                    char *out = stString_print("%s.left_align", paf);
                    Cmd *l = cmd_new(jdir, out, false);
                    cmd_args(l, "paffy", "left_align", "-i", paf, NULL);
                    if (strcmp(left, "canonical") == 0) cmd_arg(l, "--canonical");
                    cmd_args(l, path_a, path_b, NULL);
                    stList_append(job, l);
                    free(paf);
                    paf = out;
                }
            } else if (strcmp(mapper, "minimap2") == 0) {
                Cmd *c = cmd_new(jdir, paf, false);
                cmd_args(c, "minimap2", "-c", path_a, path_b, NULL);
                cmd_split_args(c, mm2_params);
                stList_append(job, c);
                // cut at long gaps (which outgroup trimming cannot follow) and
                // score as lastz (the scale of Cactus's thresholds); icactus only
                Cmd *fit = cmd_new(jdir, NULL, false);
                cmd_args(fit, "fit_minimap2", paf, path_a, path_b, blast_attr_opt(ctx, "minimap2_maxGap", "1000"), NULL);
                stList_append(job, fit);
            } else {
                st_errAbort("icactus: <blast mapper=\"%s\"> is not supported (lastz, pairalign, minimap2 or auto)", mapper);
            }
            if (strcmp(mapper, "lastz") == 0) ctx->n_lastz++;
            else if (strcmp(mapper, "pairalign") == 0) ctx->n_pairalign++;
            else ctx->n_minimap2++;
            stList_append(jobs, job);
            stList_append(ch->chunk_pafs, paf);
            free(jdir), free(name_a), free(name_b), free(file_a), free(file_b), free(path_a), free(path_b);
        }
    }
    return ch;
}

/* "N lastz + M minimap2 jobs", of the jobs prepared since the last call */
static char *jobs_described(Ctx *ctx) {
    stList *parts = stList_construct3(0, free);
    if (ctx->n_lastz) stList_append(parts, stString_print("%" PRIi64 " lastz", ctx->n_lastz));
    if (ctx->n_pairalign) stList_append(parts, stString_print("%" PRIi64 " pairalign", ctx->n_pairalign));
    if (ctx->n_minimap2) stList_append(parts, stString_print("%" PRIi64 " minimap2", ctx->n_minimap2));
    if (stList_length(parts) == 0) stList_append(parts, stString_copy("0"));
    char *j = stString_join2(" + ", parts);
    char *d = stString_print("%s jobs", j);
    free(j);
    stList_destruct(parts);
    ctx->n_lastz = ctx->n_minimap2 = ctx->n_pairalign = 0;
    return d;
}

/* combine_chunks: paffy dechunk of each chunk's alignments, appended */
static char *chunked_finish(Ctx *ctx, Chunked *ch) {
    FILE *f = fopen(ch->out, "w"); // also when there is nothing to combine
    if (f == NULL) st_errAbort("icactus: cannot write %s", ch->out);
    fclose(f);
    for (int64_t i = 0; i < stList_length(ch->chunk_pafs); i++) {
        Cmd *c = cmd_new(NULL, ch->out, true);
        cmd_args(c, "paffy", "dechunk", "-i", stList_get(ch->chunk_pafs, i), NULL);
        run(ctx, c);
    }
    char *out = ch->out;
    stList_destruct(ch->chunk_pafs);
    free(ch);
    return out;
}

/* ------------------------------------------------------------------ */
/* chaining (chain_alignments, chain_tile_trim_filter_one_contig)      */

static void chain_cmd(Ctx *ctx, Cmd *c) {
    cmd_args(c, "paffy", "chain", "--maxGapLength", blast_attr(ctx, "chainMaxGapLength"), "--chainGapOpen",
             blast_attr(ctx, "chainGapOpen"), "--chainGapExtend", blast_attr(ctx, "chainGapExtend"), "--trimFraction",
             blast_attr(ctx, "chainTrimFraction"), "--logLevel", "INFO", NULL);
}

static int64_t blast_int(Ctx *ctx, const char *name) {
    return atoll(blast_attr(ctx, name));
}

static char *chain_alignments(Ctx *ctx, const char *dir, const char *tag, stList *files, bool include_inverted) {
    if (strcmp(blast_attr(ctx, "outputSecondaryAlignments"), "0") != 0)
        st_errAbort("icactus: <blast outputSecondaryAlignments> is not supported yet");
    if (!ctx->subprocesses) {
        PafChainParams p = {
            .max_gap_length = blast_int(ctx, "chainMaxGapLength"),
            .chain_gap_open = blast_int(ctx, "chainGapOpen"),
            .chain_gap_extend = blast_int(ctx, "chainGapExtend"),
            .trim_fraction = atof(blast_attr(ctx, "chainTrimFraction")),
            .trim_identity = atof(blast_attr(ctx, "pafTrimIdentity")),
            .min_chain_score = blast_int(ctx, "minPrimaryChainScore"),
        };
        char *out = stString_print("%s/%s.chained.paf", dir, tag);
        paf_chain_pipeline(files, include_inverted, &p, out);
        return out;
    }
    char *merged = stString_print("%s/%s.merged.paf", dir, tag);
    cat_files(merged, files);
    if (include_inverted) {
        char *copy = stString_print("%s/%s.merged_copy.paf", dir, tag);
        copy_file(merged, copy);
        Cmd *c = cmd_new(NULL, merged, true);
        cmd_args(c, "paffy", "invert", "--inputFile", copy, NULL);
        run(ctx, c);
        unlink(copy);
        free(copy);
    }
    // chain | tile | trim | filter --maxTileLevel 1 | chain | filter --minChainScore | tag primaries
    char *s[6];
    for (int i = 0; i < 6; i++) s[i] = stString_print("%s/%s.step%d.paf", dir, tag, i + 1);
    Cmd *c = cmd_new(NULL, s[0], false);
    chain_cmd(ctx, c);
    cmd_args(c, "--inputFile", merged, NULL);
    run(ctx, c);
    c = cmd_new(NULL, s[1], false), c->in = stString_copy(s[0]);
    cmd_args(c, "paffy", "tile", "--logLevel", "INFO", NULL);
    run(ctx, c);
    c = cmd_new(NULL, s[2], false), c->in = stString_copy(s[1]);
    cmd_args(c, "paffy", "trim", "--trimIdentity", blast_attr(ctx, "pafTrimIdentity"), NULL);
    run(ctx, c);
    c = cmd_new(NULL, s[3], false), c->in = stString_copy(s[2]);
    cmd_args(c, "paffy", "filter", "--maxTileLevel", "1", NULL);
    run(ctx, c);
    c = cmd_new(NULL, s[4], false), c->in = stString_copy(s[3]);
    chain_cmd(ctx, c);
    run(ctx, c);
    c = cmd_new(NULL, s[5], false), c->in = stString_copy(s[4]);
    cmd_args(c, "paffy", "filter", "--minChainScore", blast_attr(ctx, "minPrimaryChainScore"), NULL);
    run(ctx, c);
    char *out = stString_print("%s/%s.chained.paf", dir, tag);
    filter_lines(s[5], out, tag_primary, NULL);
    for (int i = 0; i < 6; i++) free(s[i]);
    free(merged);
    return out;
}

/* add_secondary_alignments: the alignments of each file, in order, that are
 * not already in out (by their first 9 columns and cigar), as secondaries */
static char *paf_key(const char *line) {
    stList *t = stString_splitByString(line, "\t");
    stList *k = stList_construct();
    for (int64_t i = 0; i < stList_length(t) && i < 9; i++) stList_append(k, stList_get(t, i));
    for (int64_t i = 12; i < stList_length(t); i++)
        if (strncmp(stList_get(t, i), "cg:", 3) == 0) stList_append(k, stList_get(t, i));
    char *key = stString_join2("\t", k);
    stList_destruct(k);
    stList_destruct(t);
    return key;
}

static void add_secondary_alignments(const char *path, stList *secondary_files) {
    stSet *keys = stSet_construct3(stHash_stringKey, stHash_stringEqualKey, free);
    FILE *f = fopen(path, "r");
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        line[strcspn(line, "\n")] = '\0';
        stSet_insert(keys, paf_key(line));
    }
    fclose(f);
    FILE *o = fopen(path, "a");
    for (int64_t i = 0; i < stList_length(secondary_files); i++) {
        FILE *s = fopen(stList_get(secondary_files, i), "r");
        while (getline(&line, &cap, s) > 0) {
            line[strcspn(line, "\n")] = '\0';
            char *k = paf_key(line);
            bool seen = stSet_search(keys, k) != NULL;
            free(k);
            if (seen) continue;
            char *tp = strstr(line, "\ttp:A:");
            if (tp != NULL && tp[6] != '\0') tp[6] = 'S', fprintf(o, "%s\n", line);
            else fprintf(o, "%s\ttp:A:S\n", line);
        }
        fclose(s);
    }
    free(line);
    fclose(o);
    stSet_destruct(keys);
}

/* ------------------------------------------------------------------ */
/* one level                                                           */

static void leaves_preorder(const Tree *t, int v, stList *out) {
    if (tree_is_leaf(t, v)) {
        stList_append(out, (void *)(intptr_t)v);
        return;
    }
    for (int i = 0; i < t->nodes[v].n_children; i++) leaves_preorder(t, t->nodes[v].children[i], out);
}

typedef struct {
    int node;
    double distance;
    int64_t order;
} OgOrder;

static int cmp_og_order(const void *a, const void *b) { // stable sort by distance
    const OgOrder *x = a, *y = b;
    if (x->distance != y->distance) return x->distance < y->distance ? -1 : 1;
    return x->order < y->order ? -1 : x->order > y->order;
}

typedef struct {
    char *c2h, *fasta;
    stList *outgroups; // names
} LevelResult;

/* a level's outputs (in its work directory); with seqs, its ancestral
 * sequence is added to them */
static LevelResult *level_result(Ctx *ctx, const Tree *tree, int anc, int *og, int n_og, stHash *seqs) {
    const char *a = tree->nodes[anc].name;
    LevelResult *res = st_calloc(1, sizeof(LevelResult));
    res->c2h = stString_print("%s/%s/cons/%s.c2h", ctx->work, a, a);
    res->fasta = stString_print("%s/%s/cons/%s.c2h.fa", ctx->work, a, a);
    res->outgroups = stList_construct3(0, free);
    for (int i = 0; i < n_og; i++) stList_append(res->outgroups, stString_copy(tree->nodes[og[i]].name));
    if (seqs != NULL) stHash_insert(seqs, stString_copy(a), stString_print("%s/%s/cons/%s.ref", ctx->work, a, a));
    return res;
}

static LevelResult *run_level(Ctx *ctx, const Tree *tree, const Tree *scaled, int anc, int *og, int n_og, stHash *seqs) {
    const char *anc_name = tree->nodes[anc].name;
    ctx->level = anc_name;
    char *dir = stString_print("%s/%s", ctx->work, anc_name);
    mkdirs(dir);
    stHash *chunk_cache = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, free, (void (*)(void *))stList_destruct);

    // the level's tree, its ingroups (the ancestor's children) and the
    // outgroups by distance (make_paf_alignments)
    Tree *span = level_spanning_tree(scaled, anc, og, n_og);
    int s_anc = tree_find(span, anc_name);
    stList *ingroups = stList_construct(), *all_leaves = stList_construct();
    leaves_preorder(span, s_anc, ingroups);
    leaves_preorder(span, 0, all_leaves);
    int n_in = stList_length(ingroups);
    OgOrder *ogs = st_calloc(stList_length(all_leaves) + 1, sizeof(OgOrder));
    int n_ogev = 0;
    for (int64_t i = 0; i < stList_length(all_leaves); i++) {
        int v = (int)(intptr_t)stList_get(all_leaves, i);
        if (stList_contains(ingroups, (void *)(intptr_t)v)) continue;
        ogs[n_ogev] = (OgOrder){ v, tree_distance(span, s_anc, v), n_ogev };
        n_ogev++;
    }
    qsort(ogs, n_ogev, sizeof(OgOrder), cmp_og_order);
#define NAME(v) (span->nodes[(v)].name)
#define SEQ(name)                                                                                                          \
    ({                                                                                                                     \
        const char *_s = stHash_search(seqs, (void *)(name));                                                              \
        if (_s == NULL) st_errAbort("icactus: no sequence for %s", (name));                                                \
        _s;                                                                                                                \
    })
    {
        stList *names = stList_construct();
        for (int i = 0; i < n_in; i++) stList_append(names, NAME((int)(intptr_t)stList_get(ingroups, i)));
        char *a = stString_join2(" ", names);
        stList_destruct(names);
        names = stList_construct();
        for (int i = 0; i < n_ogev; i++) stList_append(names, NAME(ogs[i].node));
        char *b = stString_join2(" ", names);
        stList_destruct(names);
        msg(ctx, "%s: ingroups %s; outgroups %s", anc_name, a, n_ogev ? b : "(none)");
        free(a), free(b);
    }
    int n_children = n_in;
    bool pair_secondaries = n_children > 2 && strcmp(blast_attr_opt(ctx, "multifurcationPairSecondaries", "1"), "0") != 0 &&
                            strcmp(blast_attr_opt(ctx, "pickIngroupPrimaryAlignmentsSeparatelyToOutgroups", "0"), "0") != 0;
    if (strcmp(blast_attr(ctx, "pickIngroupPrimaryAlignmentsSeparatelyToOutgroups"), "0") == 0)
        st_errAbort("icactus: <blast pickIngroupPrimaryAlignmentsSeparatelyToOutgroups=\"0\"> is not supported yet");

    // round 0: every pair of ingroups, and each ingroup to the closest outgroup
    stList *jobs = stList_construct();
    int n_pairs = n_in * (n_in - 1) / 2;
    Chunked **pair_ch = st_calloc(n_pairs + 1, sizeof(Chunked *));
    char **pair_name = st_calloc(n_pairs + 1, sizeof(char *));
    double *pair_dist = st_calloc(n_pairs + 1, sizeof(double));
    int k = 0;
    for (int i = 0; i < n_in; i++) {
        for (int j = i + 1; j < n_in; j++) {
            int a = (int)(intptr_t)stList_get(ingroups, i), b = (int)(intptr_t)stList_get(ingroups, j);
            pair_dist[k] = tree_distance(span, a, b);
            pair_name[k] = stString_print("%s-%s_vs_%s", anc_name, NAME(a), NAME(b));
            char *tag = stString_print("pair_%s_%s", NAME(a), NAME(b));
            pair_ch[k] = chunked_prepare(ctx, dir, chunk_cache, tag, NAME(a), SEQ(NAME(a)), NAME(b), SEQ(NAME(b)),
                                         pair_dist[k], jobs);
            free(tag);
            k++;
        }
    }
    bool trim_ingroups = strcmp(blast_attr(ctx, "trimIngroups"), "0") != 0;
    if (!trim_ingroups && n_ogev > 0) st_errAbort("icactus: <blast trimIngroups=\"0\"> is not supported yet");
    // per ingroup: the sequence aligned in each round, and the alignments
    char ***og_seq = st_calloc(n_in + 1, sizeof(char **));
    char ***og_aln = st_calloc(n_in + 1, sizeof(char **));
    Chunked **og_ch = st_calloc(n_in + 1, sizeof(Chunked *));
    for (int i = 0; i < n_in; i++) {
        og_seq[i] = st_calloc(n_ogev + 1, sizeof(char *));
        og_aln[i] = st_calloc(n_ogev + 1, sizeof(char *));
        if (n_ogev == 0) continue;
        const char *g = NAME((int)(intptr_t)stList_get(ingroups, i));
        og_seq[i][0] = stString_copy(SEQ(g));
        char *tag = stString_print("og_%s_0_%s", g, NAME(ogs[0].node));
        og_ch[i] = chunked_prepare(ctx, dir, chunk_cache, tag, NAME(ogs[0].node), SEQ(NAME(ogs[0].node)), g, og_seq[i][0],
                                   tree_distance(span, (int)(intptr_t)stList_get(ingroups, i), ogs[0].node), jobs);
        free(tag);
    }
    char *jd = jobs_described(ctx);
    msg(ctx, "%s: aligning (%s)", anc_name, jd);
    free(jd);
    run_jobs(ctx, jobs);
    char **pair_paf = st_calloc(n_pairs + 1, sizeof(char *));
    for (int p = 0; p < n_pairs; p++) pair_paf[p] = chunked_finish(ctx, pair_ch[p]);
    for (int i = 0; i < n_in && n_ogev > 0; i++) og_aln[i][0] = chunked_finish(ctx, og_ch[i]);

    // rounds 1...: what is still unaligned of each ingroup to the next outgroup
    for (int r = 1; r < n_ogev; r++) {
        jobs = stList_construct();
        for (int i = 0; i < n_in; i++) {
            const char *g = NAME((int)(intptr_t)stList_get(ingroups, i));
            char *bed = stString_print("%s/og_%s_%d.bed", dir, g, r);
            Cmd *c = cmd_new(NULL, bed, false);
            cmd_args(c, "paffy", "to_bed", "--excludeAligned", "--binary", "--minSize", blast_attr(ctx, "trimMinSize"), "-i",
                     og_aln[i][r - 1], "--queryFastaFile", og_seq[i][r - 1], "--logLevel", "INFO", NULL);
            run(ctx, c);
            og_seq[i][r] = stString_print("%s/og_%s_%d_subseq.fa", dir, g, r);
            c = cmd_new(NULL, og_seq[i][r], false);
            cmd_args(c, "faffy", "extract", "-i", bed, og_seq[i][r - 1], "--flank", blast_attr(ctx, "trimFlanking"),
                     "--logLevel", "INFO", NULL);
            run(ctx, c);
            free(bed);
            char *tag = stString_print("og_%s_%d_%s", g, r, NAME(ogs[r].node));
            og_ch[i] = chunked_prepare(ctx, dir, chunk_cache, tag, NAME(ogs[r].node), SEQ(NAME(ogs[r].node)), g,
                                       og_seq[i][r],
                                       tree_distance(span, (int)(intptr_t)stList_get(ingroups, i), ogs[r].node), jobs);
            free(tag);
        }
        char *jd = jobs_described(ctx);
        msg(ctx, "%s: aligning the rest to outgroup %d (%s)", anc_name, r + 1, jd);
        free(jd);
        run_jobs(ctx, jobs);
        for (int i = 0; i < n_in; i++) og_aln[i][r] = chunked_finish(ctx, og_ch[i]);
    }
    // each ingroup's outgroup alignments, from the last round back: the
    // later rounds' coordinates corrected to the ingroup's (paffy dechunk
    // --query), then all inverted (outgroups as the query)
    stList *og_files = stList_construct3(0, free);
    for (int i = 0; i < n_in && n_ogev > 0; i++) {
        const char *g = NAME((int)(intptr_t)stList_get(ingroups, i));
        char *res = stString_copy(og_aln[i][n_ogev - 1]);
        for (int r = n_ogev - 2; r >= 0; r--) {
            char *corrected = stString_print("%s/og_%s_%d.corrected.paf", dir, g, r + 1);
            Cmd *c = cmd_new(NULL, corrected, false);
            cmd_args(c, "paffy", "dechunk", "-i", res, "--query", "--logLevel", "INFO", NULL);
            run(ctx, c);
            char *merged = stString_print("%s/og_%s_%d.merged.paf", dir, g, r);
            stList *l = stList_construct();
            stList_append(l, og_aln[i][r]);
            stList_append(l, corrected);
            cat_files(merged, l);
            stList_destruct(l);
            free(corrected), free(res);
            res = merged;
        }
        char *inv = stString_print("%s/og_%s.inverted.paf", dir, g);
        Cmd *c = cmd_new(NULL, inv, false);
        cmd_args(c, "paffy", "invert", "-i", res, NULL);
        run(ctx, c);
        stList_append(og_files, inv);
        free(res);
    }

    // chaining: ingroups to each other, and separately outgroups to ingroups
    msg(ctx, "%s: chaining", anc_name);
    stList *in_files = stList_construct();
    for (int p = 0; p < n_pairs; p++) stList_append(in_files, pair_paf[p]);
    stList *pair_secondary_files = stList_construct3(0, free);
    if (pair_secondaries) { // each pair chained on its own, closest first
        int *order = st_malloc((n_pairs + 1) * sizeof(int));
        for (int p = 0; p < n_pairs; p++) order[p] = p;
        for (int a = 1; a < n_pairs; a++) // insertion sort by (distance, name)
            for (int b = a; b > 0; b--) {
                int x = order[b - 1], y = order[b];
                if (pair_dist[y] < pair_dist[x] || (pair_dist[y] == pair_dist[x] && strcmp(pair_name[y], pair_name[x]) < 0))
                    order[b - 1] = y, order[b] = x;
                else break;
            }
        for (int a = 0; a < n_pairs; a++) {
            stList *one = stList_construct();
            stList_append(one, pair_paf[order[a]]);
            char *tag = stString_print("pairsec_%d", order[a]);
            stList_append(pair_secondary_files, chain_alignments(ctx, dir, tag, one, true));
            free(tag);
            stList_destruct(one);
        }
        free(order);
    }
    char *chained_in = chain_alignments(ctx, dir, "ingroups", in_files, true);
    char *chained_og = chain_alignments(ctx, dir, "outgroups", og_files, false);
    char *paf = stString_print("%s/%s.paf", dir, anc_name);
    stList *l = stList_construct();
    stList_append(l, chained_in);
    stList_append(l, chained_og);
    cat_files(paf, l);
    stList_destruct(l);
    if (pair_secondaries) add_secondary_alignments(paf, pair_secondary_files);

    // the outgroups trimmed to what aligned, plus flanks (trim_unaligned_sequences)
    char *cdir = stString_print("%s/cons", dir);
    mkdirs(cdir);
    stList *cons_seqs = stList_construct3(0, free); // pairs: event, fasta
    for (int i = 0; i < n_in; i++) {
        const char *g = NAME((int)(intptr_t)stList_get(ingroups, i));
        stList_append(cons_seqs, stString_copy(g));
        stList_append(cons_seqs, stString_copy(SEQ(g)));
    }
    if (n_og > 0 && strcmp(blast_attr(ctx, "trimOutgroups"), "0") != 0) {
        msg(ctx, "%s: trimming the outgroups", anc_name);
        char *bed = stString_print("%s.bed", paf);
        Cmd *c = cmd_new(NULL, bed, false);
        cmd_args(c, "paffy", "to_bed", "--binary", "--excludeUnaligned", "--includeInverted", "-i", paf, "--logLevel", "INFO",
                 NULL);
        run(ctx, c);
        Cmd *up = cmd_new(NULL, NULL, false);
        char *trimmed_paf = stString_print("%s.trim", paf);
        up->out = stString_copy(trimmed_paf);
        cmd_args(up, "paffy", "upconvert", "-i", paf, "--logLevel", "INFO", NULL);
        for (int i = 0; i < n_og; i++) {
            const char *name = tree->nodes[og[i]].name;
            char *t = stString_print("%s/%d.fa.trim", dir, i);
            c = cmd_new(NULL, t, false);
            cmd_args(c, "faffy", "extract", "-i", bed, SEQ(name), "--skipMissing", "--minSize", "1", "--flank",
                     blast_attr(ctx, "trimOutgroupFlanking"), "--logLevel", "INFO", NULL);
            run(ctx, c);
            cmd_arg(up, t);
            stList_append(cons_seqs, stString_copy(name));
            stList_append(cons_seqs, t);
        }
        run(ctx, up);
        free(bed);
        free(paf);
        paf = trimmed_paf;
    } else {
        for (int i = 0; i < n_og; i++) {
            const char *name = tree->nodes[og[i]].name;
            stList_append(cons_seqs, stString_copy(name));
            stList_append(cons_seqs, stString_copy(SEQ(name)));
        }
    }

    // cactus_consolidated (cactus_cons)
    msg(ctx, "%s: cactus_consolidated", anc_name);
    char *seqfile = stString_print("%s/%s.seqfile", cdir, anc_name);
    FILE *sf = fopen(seqfile, "w");
    char *nw = tree_newick(span);
    fprintf(sf, "%s\n", nw);
    free(nw);
    for (int64_t i = 0; i < stList_length(cons_seqs); i += 2) {
        const char *ev = stList_get(cons_seqs, i);
        char *link = stString_print("%s/%s.fa", cdir, ev);
        char *target = realpath(stList_get(cons_seqs, i + 1), NULL);
        if (target == NULL) st_errAbort("icactus: missing %s", (char *)stList_get(cons_seqs, i + 1));
        link_file(target, link);
        // relative to cdir, as upstream's, where consolidated runs as a
        // process; in a thread (the directory is the process's) absolute
        if (ctx->subprocesses) fprintf(sf, "%s\t%s.fa\n", ev, ev);
        else fprintf(sf, "%s\t%s\n", ev, link);
        free(link), free(target);
    }
    fclose(sf);
    CactusParams *lp = cactusParams_copy(ctx->params);
    nw = tree_newick(tree);
    cactusParams_set_string(lp, 2, "reference", "reconstructionTree", nw);
    free(nw);
    cactusParams_set_string(lp, 2, "consolidated", "retain_pages", "1");
    if (pair_secondaries) {
        XmlNode *caf = xmlNode_child(lp->root, "caf");
        const char *f = caf ? xmlNode_attr(caf, "secondaryAlignmentFilter") : NULL;
        if (f == NULL || f[0] == '\0') cactusParams_set_string(lp, 2, "caf", "secondaryAlignmentFilter", "sharedSpecies");
    }
    char *config = stString_print("%s/%s.config.xml", cdir, anc_name);
    FILE *cf = fopen(config, "w");
    cactusParams_write(lp, cf);
    fclose(cf);
    cactusParams_destruct(lp);
    char *primary = stString_print("%s/%s_primary.paf", cdir, anc_name);
    filter_lines(paf, primary, keep_primary, NULL);
    char *constraint = stString_print("%s/%s_constraint.paf", cdir, anc_name);
    filter_lines(paf, constraint, keep_constraint, NULL);
    char *secondary = NULL;
    if (pair_secondaries) {
        secondary = stString_print("%s/%s_secondary.paf", cdir, anc_name);
        filter_lines(paf, secondary, keep_secondary, NULL);
    }
    LevelResult *res = level_result(ctx, tree, anc, og, n_og, NULL);
    char *ref = stString_print("%s/%s.ref", cdir, anc_name);
    stList *og_names = stList_construct();
    for (int i = 0; i < n_og; i++) stList_append(og_names, tree->nodes[og[i]].name);
    char *og_arg = stString_join2(" ", og_names);
    stList_destruct(og_names);
    char *threads = stString_print("%d", ctx->threads);
    Cmd *c = cmd_new(cdir, NULL, false);
    cmd_args(c, "cactus_consolidated", "--seqFile", seqfile, "--logLevel", "INFO", "--alignments", primary, "--params",
             config, "--outputFile", res->c2h, "--outputHalFastaFile", res->fasta, "--outputReferenceFile", ref,
             "--outgroupEvents", og_arg, "--referenceEvent", anc_name, "--threads", threads, NULL);
    c->err = stString_print("%s/consolidated.log", cdir); // its own: stage times (tools/timeline.py)
    if (secondary) cmd_args(c, "--secondaryAlignments", secondary, NULL);
    if (!file_empty(constraint)) cmd_args(c, "--constraintAlignments", constraint, NULL);
    run(ctx, c);
    free(ref);
    if (steps_file) fprintf(steps_file, "mark\t%.3f\t0\t0\t%s\t%s: level done\t-\n", since_start(), anc_name, anc_name);

    free(threads), free(og_arg), free(primary), free(constraint), free(secondary), free(config), free(seqfile), free(cdir);
    free(paf), free(chained_in), free(chained_og);
    stList_destruct(cons_seqs);
    stList_destruct(in_files);
    stList_destruct(pair_secondary_files);
    stList_destruct(og_files);
    for (int p = 0; p < n_pairs; p++) free(pair_paf[p]), free(pair_name[p]);
    free(pair_paf), free(pair_name), free(pair_dist), free(pair_ch);
    for (int i = 0; i < n_in; i++) {
        for (int r = 0; r < n_ogev; r++) free(og_seq[i][r]), free(og_aln[i][r]);
        free(og_seq[i]), free(og_aln[i]);
    }
    free(og_seq), free(og_aln), free(og_ch), free(ogs);
    stList_destruct(ingroups);
    stList_destruct(all_leaves);
    tree_free(span);
    stHash_destruct(chunk_cache);
    free(dir);
#undef NAME
#undef SEQ
    return res;
}

/* a level in a thread of its own, with its own context (thread count and
 * job counters) */
typedef struct {
    Ctx ctx;
    const Tree *tree, *scaled;
    int anc, *og, n_og;
    stHash *seqs; // read only
} LevelRun;

static void *level_thread(void *p) {
    LevelRun *l = p;
    LevelResult *r = run_level(&l->ctx, l->tree, l->scaled, l->anc, l->og, l->n_og, l->seqs);
    free(r->c2h), free(r->fasta), stList_destruct(r->outgroups), free(r);
    return NULL;
}

/* ------------------------------------------------------------------ */
/* preprocessing                                                       */

/* cactus_sanitizeFastaHeaders, then the header cut at the first blank
 * (cutHeaders cutAfter=" \t") */
static bool cut_header(char *line, void *arg) {
    (void)arg;
    if (line[0] == '>') {
        size_t n = strcspn(line, " \t\r\n");
        line[n] = '\n', line[n + 1] = '\0';
    }
    return true;
}

/* whether a FASTA needs a plain copy before Cactus's tools read it: gzipped
 * (they read raw bytes), or with Windows line ends (\r, which they reject;
 * such a file has one on its first line) */
static bool needs_plain_copy(const char *path) {
    FILE *f = fopen(path, "rb");
    if (f == NULL) return false;
    unsigned char buf[65536];
    size_t n = fread(buf, 1, sizeof(buf), f);
    fclose(f);
    if (n >= 2 && buf[0] == 0x1f && buf[1] == 0x8b) return true;
    return memchr(buf, '\r', n) != NULL;
}

/* path, decompressed if gzipped, without \r, to out */
static void plain_copy(const char *path, const char *out, const char *genome) {
    gzFile in = gzopen(path, "rb");
    FILE *f = in ? fopen(out, "wb") : NULL;
    if (in == NULL || f == NULL) st_errAbort("icactus: cannot read %s (for %s)", path, genome);
    char buf[1 << 16], clean[1 << 16];
    int n;
    while ((n = gzread(in, buf, sizeof(buf))) > 0) {
        int k = 0;
        for (int i = 0; i < n; i++)
            if (buf[i] != '\r') clean[k++] = buf[i];
        if (fwrite(clean, 1, k, f) != (size_t)k) st_errAbort("icactus: cannot write %s", out);
    }
    int err;
    const char *msg = gzerror(in, &err);
    if (n < 0 || (err != Z_OK && err != Z_STREAM_END))
        st_errAbort("icactus: %s (for %s) is damaged: %s", path, genome, msg);
    gzclose(in);
    if (fclose(f) != 0) st_errAbort("icactus: cannot write %s", out);
}

static char *preprocess(Ctx *ctx, const char *genome, const char *path, bool preprocessed, bool mask) {
    char *dir = stString_print("%s/genomes", ctx->work);
    mkdirs(dir);
    char *out = stString_print("%s/%s.fa", dir, genome);
    char *abs = realpath(path, NULL);
    if (abs == NULL) st_errAbort("icactus: cannot find %s (for %s)", path, genome);
    if (needs_plain_copy(abs)) { // gzipped or \r\n: a plain copy, read from here on
        char *plain = stString_print("%s.input", out);
        plain_copy(abs, plain, genome);
        free(abs);
        abs = plain;
    }
    if (preprocessed) {
        if (strcmp(abs + strlen(abs) - 6, ".input") == 0) rename(abs, out);
        else link_file(abs, out);
    } else {
        char *tmp = stString_print("%s.sanitized", out);
        Cmd *c = cmd_new(NULL, tmp, false);
        cmd_args(c, "cactus_sanitizeFastaHeaders", abs, genome, NULL);
        run(ctx, c);
        if (mask) {
            char *cut = stString_print("%s.cut", out);
            filter_lines(tmp, cut, cut_header, NULL);
            Cmd *m = cmd_new(NULL, out, false);
            cmd_args(m, "mask", cut, NULL);
            run(ctx, m);
            unlink(cut);
            free(cut);
        } else {
            filter_lines(tmp, out, cut_header, NULL);
        }
        unlink(tmp);
        free(tmp);
        if (strcmp(abs + strlen(abs) - 6, ".input") == 0) unlink(abs); // (a plain copy)
    }
    free(abs), free(dir);
    return out;
}

/* ------------------------------------------------------------------ */
/* main                                                                */

static void usage(void) {
    fprintf(stderr,
            "Usage: icactus [align] [options] SEQFILE OUT.maf\n"
            "Progressive Cactus alignment of the genomes of a Cactus seqfile (a newick\n"
            "tree, then one \"name path\" line per genome).\n\n"
            "  -w, --workDir DIR     keep intermediate files here (default: OUT.maf.work,\n"
            "                        removed at the end unless --keep)\n"
            "  -k, --keep            keep the work directory\n"
            "  -t, --threads N       parallel jobs and threads (default: all CPUs)\n"
            "  -c, --config FILE     Cactus config XML (default: built in, upstream's)\n"
            "      --mapper NAME     auto (default): per pair, minimap2 up to distance\n"
            "                        0.10 in the tree, lastz beyond (blast.\n"
            "                        autoMaxMinimap2Distance, autoMinimap2Params,\n"
            "                        autoFarMapper); lastz (upstream's: with it every\n"
            "                        level is as upstream's, byte for byte); pairalign\n"
            "                        (icactus's own, lastz's method, in this process);\n"
            "                        minimap2 (fast, close genomes). With --config, the\n"
            "                        default is the config's <blast mapper>. The\n"
            "                        WebAssembly build has no lastz: pairalign instead\n"
            "      --preprocessed    the FASTAs are already sanitized and masked as by\n"
            "                        Cactus's preprocessor (headers id=GENOME|name)\n"
            "      --noMask          no repeat masking (icactus mask, in place of Cactus's\n"
            "                        Red); the input's own soft-masking is still used\n"
            "      --root-only       only alignments that reach the root (as hal2maf\n"
            "                        --refGenome ROOT); default: every alignment\n"
            "      --ancestors       include ancestral genomes in the MAF\n"
            "      --maxGap N        merge collinear blocks across up to N unaligned bases\n"
            "                        per row (default 100; -1: gapless blocks)\n"
            "      --xmfa FILE       also write Mauve XMFA (and FILE.backbone), for Mauve's\n"
            "                        viewer: one block per locally collinear region (LCB)\n"
            "      --lcbMinWeight N  drop LCBs of fewer aligned columns, as Mauve's\n"
            "                        breakpoint elimination (default 1000)\n"
            "      --set E.A=V       set attribute A of config element E (E may be a\n"
            "                        path: blast.lastzArguments.one=...), e.g.\n"
            "                        --set 'blast.minimap2_params=-x asm20 -k 15'\n"
            "      --subprocesses    run every step as its own command, as upstream does\n"
            "                        (the reference path; same result, slower)\n"
            "  -v, --verbose         also print every command\n");
}

static int remove_entry(const char *path, const struct stat *st, int flag, struct FTW *ftw) {
    (void)st, (void)ftw;
    return flag == FTW_DP ? rmdir(path) : remove(path); // (Windows: remove takes files only)
}

int icactus_align_main(int argc, char *argv[]) {
    clock_gettime(CLOCK_MONOTONIC, &t_start);
    Ctx ctx;
    memset(&ctx, 0, sizeof(ctx));
    const char *work = NULL, *config = NULL, *mapper = NULL;
    bool keep = false, preprocessed = false, root_only = false, ancestors = false;
    const char *xmfa_path = NULL;
    bool mask = true;
    stList *sets = stList_construct(); // --set ELEMENT[.ELEMENT...].ATTRIBUTE=VALUE
    int64_t max_gap = 100, lcb_min_weight = 1000;
    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    ctx.threads = ncpu > 0 ? (int)ncpu : 1;
#ifdef __EMSCRIPTEN__
    // WebAssembly: one address space of at most 4 GB, a 64 MB stack per thread
    if (ctx.threads > 4) ctx.threads = 4;
#endif
    static struct option opts[] = {
        { "workDir", required_argument, 0, 'w' }, { "keep", no_argument, 0, 'k' },
        { "threads", required_argument, 0, 't' }, { "config", required_argument, 0, 'c' },
        { "mapper", required_argument, 0, 'm' },  { "preprocessed", no_argument, 0, 'P' },
        { "root-only", no_argument, 0, 'R' },     { "ancestors", no_argument, 0, 'A' },
        { "verbose", no_argument, 0, 'v' },       { "help", no_argument, 0, 'h' },
        { "xmfa", required_argument, 0, 'X' },    { "maxGap", required_argument, 0, 'G' },
        { "lcbMinWeight", required_argument, 0, 'L' }, { "noMask", no_argument, 0, 'M' },
        { "subprocesses", no_argument, 0, 'S' }, { "set", required_argument, 0, 'E' },
        { 0, 0, 0, 0 },
    };
    optind = 1;
    int o;
    while ((o = getopt_long(argc, argv, "w:kt:c:vh", opts, NULL)) != -1) {
        switch (o) {
        case 'w': work = optarg; break;
        case 'k': keep = true; break;
        case 't': ctx.threads = atoi(optarg) > 0 ? atoi(optarg) : 1; break;
        case 'c': config = optarg; break;
        case 'm': mapper = optarg; break;
        case 'P': preprocessed = true; break;
        case 'R': root_only = true; break;
        case 'A': ancestors = true; break;
        case 'v': ctx.verbose++; break;
        case 'X': xmfa_path = optarg; break;
        case 'M': mask = false; break;
        case 'S': ctx.subprocesses = true; break;
        case 'E': stList_append(sets, optarg); break;
        case 'G': max_gap = atoll(optarg); break;
        case 'L': lcb_min_weight = atoll(optarg); break;
        case 'h': usage(); return 0;
        default: usage(); return 1;
        }
    }
    if (argc - optind != 2) {
        usage();
        return 1;
    }
    const char *sf_path = argv[optind], *out_path = argv[optind + 1];
#ifdef ICACTUS_NO_PROCESSES
    if (ctx.subprocesses) st_errAbort("icactus: --subprocesses: this build cannot start programs");
#else
#ifdef __APPLE__
    uint32_t size = sizeof(ctx.self);
    if (_NSGetExecutablePath(ctx.self, &size) != 0) st_errAbort("icactus: cannot find its own executable");
#else
    ssize_t n = readlink("/proc/self/exe", ctx.self, sizeof(ctx.self) - 1);
    if (n <= 0) st_errAbort("icactus: cannot find its own executable (/proc/self/exe)");
    ctx.self[n] = '\0';
#endif
#endif

    ctx.params = config ? cactusParams_load((char *)config) : cactusParams_load_default();
    if (ctx.params == NULL) st_errAbort("icactus: cannot read the config");
    // the built-in config's mapper is upstream's lastz; icactus's default is
    // auto (as accurate, paralogs included, and faster on real genomes)
    if (mapper || config == NULL) cactusParams_set_string(ctx.params, 2, "blast", "mapper", mapper ? mapper : "auto");
    for (int64_t i = 0; i < stList_length(sets); i++) {
        char *a = stList_get(sets, i), *eq = strchr(a, '=');
        char *path = eq ? stString_getSubString(a, 0, eq - a) : NULL;
        char *dot = path ? strrchr(path, '.') : NULL;
        if (dot == NULL) st_errAbort("icactus: --set wants ELEMENT.ATTRIBUTE=VALUE, not %s", a);
        *dot = '\0';
        XmlNode *n = ctx.params->root;
        stList *names = stString_splitByString(path, ".");
        for (int64_t j = 0; j < stList_length(names); j++) {
            n = xmlNode_child(n, stList_get(names, j));
            if (n == NULL) st_errAbort("icactus: --set %s: the config has no element %s", a, path);
        }
        xmlNode_set_attr(n, dot + 1, eq + 1);
        stList_destruct(names);
        free(path);
    }
    stList_destruct(sets);

    char *work_dir = work ? stString_copy(work) : stString_print("%s.work", out_path);
    mkdirs(work_dir);
    ctx.work = realpath(work_dir, NULL);
    ctx.log_path = stString_print("%s/log.txt", ctx.work);
    ctx.commands_path = stString_print("%s/commands.txt", ctx.work);
    unlink(ctx.log_path), unlink(ctx.commands_path);
    // threads of the steps' own (OpenMP's) log there; this program's own
    // threads keep the terminal
    FILE *default_log = fopen(ctx.log_path, "a" FOPEN_E);
    if (default_log == NULL) st_errAbort("icactus: cannot write %s", ctx.log_path);
    setvbuf(default_log, NULL, _IOLBF, 0);
    cc_set_stdio(NULL, cc_real_stderr(), NULL, NULL);
    cc_set_default_stderr(default_log);
    char *steps_path = stString_print("%s/steps.tsv", ctx.work);
    steps_file = fopen(steps_path, "w" FOPEN_E);
    if (steps_file == NULL) st_errAbort("icactus: cannot write %s", steps_path);
    setvbuf(steps_file, NULL, _IOLBF, 0);
    fprintf(steps_file, "kind\tstart\tseconds\twait\tlevel\twhat\twhere\n");
    free(steps_path);
    ctx.level = "preprocess";

    SeqFile *sf = seqfile_read(sf_path, config_default_branch_len(ctx.params));
    Tree *tree = sf->tree;
    int **og = st_calloc(tree->n, sizeof(int *));
    int *n_og = st_calloc(tree->n, sizeof(int));
    config_outgroups(ctx.params, sf, og, n_og);
    Tree *scaled = config_scaled_tree(ctx.params, tree);
    {
        char *a = tree_newick(tree), *b = tree_newick(scaled);
        msg(&ctx, "tree: %s", a);
        msg(&ctx, "alignment tree (ancestors upweighted): %s", b);
        free(a), free(b);
    }

    // sequences: leaves now, ancestors as their levels finish
    stHash *seqs = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, free, free);
    for (int v = 0; v < tree->n; v++) {
        if (!tree_is_leaf(tree, v)) continue;
        const char *name = tree->nodes[v].name;
        stHash_insert(seqs, stString_copy(name), preprocess(&ctx, name, seqfile_path(sf, name), preprocessed, mask));
    }
    if (!preprocessed && !mask) msg(&ctx, "note: no repeat masking (--noMask): the input's soft-masking is used as it is");

    int *post = st_malloc(tree->n * sizeof(int));
    int np = tree_post_order(tree, 0, post);
    // a level runs once the ancestors it uses are done: its children, and any
    // outgroup that is an ancestor (progressive_schedule's dependencies)
    stList *levels = stList_construct();
    bool *done = st_calloc(tree->n, sizeof(bool));
    int n_internal = 0, n_done = 0;
    for (int v = 0; v < tree->n; v++) n_internal += !tree_is_leaf(tree, v);
    while (n_done < n_internal) {
        int *ready = st_malloc(tree->n * sizeof(int)), n_ready = 0;
        for (int i = 0; i < np; i++) {
            int v = post[i];
            if (tree_is_leaf(tree, v) || done[v]) continue;
            bool ok = true;
            for (int c = 0; c < tree->nodes[v].n_children; c++) {
                int ch = tree->nodes[v].children[c];
                ok &= tree_is_leaf(tree, ch) || done[ch];
            }
            for (int k = 0; k < n_og[v]; k++) ok &= tree_is_leaf(tree, og[v][k]) || done[og[v][k]];
            if (ok) ready[n_ready++] = v;
        }
        if (n_ready == 0) st_errAbort("icactus: the outgroups make a cycle between levels");
        if (n_ready == 1) {
            run_level(&ctx, tree, scaled, ready[0], og[ready[0]], n_og[ready[0]], seqs);
        } else { // levels that do not depend on each other, at once, sharing the threads
            LevelRun *lr = st_calloc(n_ready, sizeof(LevelRun));
            pthread_t *t = st_malloc(n_ready * sizeof(pthread_t));
            for (int i = 0; i < n_ready; i++) {
                lr[i] = (LevelRun){ ctx, tree, scaled, ready[i], og[ready[i]], n_og[ready[i]], seqs };
                lr[i].ctx.threads = ctx.threads / n_ready > 0 ? ctx.threads / n_ready : 1;
                t[i] = thread_start(level_thread, &lr[i]);
            }
            for (int i = 0; i < n_ready; i++) pthread_join(t[i], NULL);
            free(t), free(lr);
        }
        for (int i = 0; i < n_ready; i++) {
            int v = ready[i];
            stList_append(levels, level_result(&ctx, tree, v, og[v], n_og[v], seqs));
            done[v] = true;
            n_done++;
        }
        free(ready);
    }
    free(done);

    // compose the levels into MAF
    ctx.level = "output";
    msg(&ctx, "writing %s", out_path);
    int64_t nl = stList_length(levels);
    C2hLevel *lv = st_calloc(nl, sizeof(C2hLevel));
    for (int64_t i = 0; i < nl; i++) {
        LevelResult *r = stList_get(levels, i);
        lv[i].c2h_path = r->c2h;
        lv[i].fasta_path = r->fasta;
        lv[i].n_outgroups = stList_length(r->outgroups);
        lv[i].outgroups = st_malloc((lv[i].n_outgroups + 1) * sizeof(char *));
        for (int64_t j = 0; j < lv[i].n_outgroups; j++) lv[i].outgroups[j] = stList_get(r->outgroups, j);
    }
    C2hOutput opt;
    memset(&opt, 0, sizeof(opt));
    opt.include_ancestors = ancestors;
    opt.only_top = root_only ? tree->nodes[0].name : NULL;
    opt.max_gap = max_gap;
    opt.lcb_min_weight = lcb_min_weight;
    opt.maf = fopen(out_path, "w");
    if (opt.maf == NULL) st_errAbort("icactus: cannot write %s", out_path);
    C2hGenome *genomes = st_calloc(tree->n, sizeof(C2hGenome));
    char *bb_path = NULL;
    if (xmfa_path) {
        for (int v = 0; v < tree->n; v++) {
            if (!tree_is_leaf(tree, v)) continue;
            C2hGenome *g = &genomes[opt.n_genomes++];
            g->name = tree->nodes[v].name;
            g->fasta = stHash_search(seqs, (void *)g->name);
            g->display = seqfile_path(sf, g->name);
        }
        opt.genomes = genomes;
        opt.xmfa = fopen(xmfa_path, "w");
        bb_path = stString_print("%s.backbone", xmfa_path);
        opt.backbone = fopen(bb_path, "w");
        if (opt.xmfa == NULL || opt.backbone == NULL) st_errAbort("icactus: cannot write %s", xmfa_path);
        opt.backbone_name = bb_path;
    }
    c2h_maf_write(lv, nl, &opt);
    fclose(opt.maf);
    if (opt.xmfa) fclose(opt.xmfa), fclose(opt.backbone);

    if (!keep && !work) {
        if (nftw(ctx.work, remove_entry, 64, FTW_DEPTH | FTW_PHYS) != 0)
            fprintf(stderr, "icactus: could not remove %s\n", ctx.work);
    }
    msg(&ctx, "done");
    if (steps_file) fclose(steps_file), steps_file = NULL;
    // (the process exits now: what is left is freed with it)
    return 0;
}
