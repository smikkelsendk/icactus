/*
 * Windows (MinGW-w64): see posix_win.h.
 */
#ifdef _WIN32
#include "posix_win.h"
// (already included, through threadio.h: here they are the C library's)
#undef fflush
#undef fclose
#undef gethostname // (windows.h declares winsock's)
#include <pthread.h>
#include <stdbool.h>
#include <windows.h>

ssize_t cc_getline(char **line, size_t *cap, FILE *f) {
    if (*line == NULL || *cap == 0) *cap = 128, *line = realloc(*line, *cap);
    size_t n = 0;
    int c;
    while ((c = getc(f)) != EOF) {
        if (n + 2 > *cap) *cap *= 2, *line = realloc(*line, *cap);
        (*line)[n++] = (char)c;
        if (c == '\n') break;
    }
    (*line)[n] = '\0';
    return n == 0 ? -1 : (ssize_t)n;
}

/* ---- memory streams ----
 * Temporary files, deleted when closed, and kept for reuse (a stream per
 * alignment in pairalign): what is written stays in the file cache. */
typedef struct {
    FILE *f;
    char **buf; // open_memstream's; NULL: fmemopen's
    size_t *len;
} MemStream;

static SRWLOCK ms_lock_ = SRWLOCK_INIT; // (not winpthreads': this runs in atexit handlers too)
#define LOCK() AcquireSRWLockExclusive(&ms_lock_)
#define UNLOCK() ReleaseSRWLockExclusive(&ms_lock_)
static MemStream *ms;
static int n_ms, cap_ms;
static FILE *pool[64];
static int n_pool;

static FILE *temp_file(void) {
    LOCK();
    FILE *f = n_pool > 0 ? pool[--n_pool] : NULL;
    UNLOCK();
    if (f) {
        rewind(f), clearerr(f);
        if (_chsize_s(_fileno(f), 0) != 0) fclose(f), f = NULL;
        if (f) return f;
    }
    char dir[MAX_PATH + 1], path[MAX_PATH + 1];
    if (GetTempPathA(sizeof(dir), dir) == 0) strcpy(dir, ".");
    if (GetTempFileNameA(dir, "icc", 0, path) == 0) return NULL;
    return fopen(path, "w+bTD"); // T: short-lived, D: deleted when closed
}

static int ms_find(FILE *f) { // (under the lock)
    for (int i = 0; i < n_ms; i++)
        if (ms[i].f == f) return i;
    return -1;
}

static void ms_add(FILE *f, char **buf, size_t *len) {
    LOCK();
    if (n_ms == cap_ms) ms = realloc(ms, (cap_ms = cap_ms * 2 + 16) * sizeof(MemStream));
    ms[n_ms++] = (MemStream){ f, buf, len };
    UNLOCK();
}

/* *buf and *len from the file: what was written, and a '\0' */
static void ms_sync(MemStream *m) {
    FILE *f = m->f;
    fflush(f);
    long long pos = _ftelli64(f);
    _fseeki64(f, 0, SEEK_END);
    long long size = _ftelli64(f);
    char *b = realloc(*m->buf, (size_t)size + 1);
    _fseeki64(f, 0, SEEK_SET);
    size_t got = fread(b, 1, (size_t)size, f);
    b[got] = '\0';
    *m->buf = b, *m->len = got;
    _fseeki64(f, pos, SEEK_SET);
}

FILE *cc_open_memstream(char **buf, size_t *len) {
    FILE *f = temp_file();
    if (f == NULL) return NULL;
    *buf = calloc(1, 1), *len = 0;
    ms_add(f, buf, len);
    return f;
}

FILE *cc_fmemopen(void *buf, size_t size, const char *mode) {
    (void)mode; // (read only here)
    FILE *f = temp_file();
    if (f == NULL) return NULL;
    if (fwrite(buf, 1, size, f) != size) {
        fclose(f);
        return NULL;
    }
    rewind(f);
    ms_add(f, NULL, NULL);
    return f;
}

int cc_fflush(FILE *f) {
    if (f == NULL) {
        LOCK();
        for (int i = 0; i < n_ms; i++)
            if (ms[i].buf) ms_sync(&ms[i]);
        UNLOCK();
        return fflush(NULL);
    }
    LOCK();
    int i = ms_find(f);
    if (i >= 0 && ms[i].buf) ms_sync(&ms[i]);
    UNLOCK();
    return i >= 0 ? 0 : fflush(f);
}

int cc_fclose(FILE *f) {
    LOCK();
    int i = ms_find(f);
    if (i < 0) {
        UNLOCK();
        return fclose(f);
    }
    if (ms[i].buf) ms_sync(&ms[i]);
    ms[i] = ms[--n_ms];
    bool keep = n_pool < (int)(sizeof(pool) / sizeof(pool[0]));
    if (keep) pool[n_pool++] = f;
    UNLOCK();
    if (!keep) fclose(f);
    return 0;
}

/* ---- files ---- */
char *cc_realpath(const char *path, char *resolved) {
    if (_access(path, 0) != 0) {
        errno = ENOENT;
        return NULL;
    }
    char *r = _fullpath(resolved, path, resolved ? MAX_PATH : 0);
    if (r)
        for (char *p = r; *p; p++)
            if (*p == '\\') *p = '/';
    return r;
}

int cc_rename(const char *from, const char *to) {
    if (MoveFileExA(from, to, MOVEFILE_REPLACE_EXISTING | MOVEFILE_COPY_ALLOWED)) return 0;
    errno = EACCES;
    return -1;
}

int cc_symlink(const char *target, const char *path) {
    if (CopyFileA(target, path, FALSE)) return 0;
    errno = EACCES;
    return -1;
}

ssize_t cc_readlink(const char *path, char *buf, size_t n) {
    (void)path, (void)buf, (void)n;
    errno = EINVAL;
    return -1;
}

long cc_sysconf(int name) {
    if (name == _SC_NPROCESSORS_ONLN) return (long)GetActiveProcessorCount(ALL_PROCESSOR_GROUPS);
    if (name == _SC_PAGESIZE) {
        SYSTEM_INFO si;
        GetSystemInfo(&si);
        return (long)si.dwPageSize;
    }
    errno = EINVAL;
    return -1;
}

int cc_gethostname(char *name, int n) {
    DWORD size = (DWORD)n;
    return GetComputerNameA(name, &size) ? 0 : -1;
}

struct tm *cc_localtime_r(const time_t *t, struct tm *out) { return localtime_s(out, t) == 0 ? out : NULL; }

/* ---- sys/resource.h ---- */
#include "win/sys/resource.h"
#include <psapi.h>
int getrusage(int who, struct rusage *r) {
    (void)who;
    memset(r, 0, sizeof(*r));
    FILETIME c, e, k, u;
    if (GetProcessTimes(GetCurrentProcess(), &c, &e, &k, &u)) {
        unsigned long long uk = ((unsigned long long)k.dwHighDateTime << 32 | k.dwLowDateTime) / 10;
        unsigned long long uu = ((unsigned long long)u.dwHighDateTime << 32 | u.dwLowDateTime) / 10;
        r->ru_utime.tv_sec = (long)(uu / 1000000), r->ru_utime.tv_usec = (long)(uu % 1000000);
        r->ru_stime.tv_sec = (long)(uk / 1000000), r->ru_stime.tv_usec = (long)(uk % 1000000);
    }
    PROCESS_MEMORY_COUNTERS pm;
    if (K32GetProcessMemoryInfo(GetCurrentProcess(), &pm, sizeof(pm))) r->ru_maxrss = (long)(pm.PeakWorkingSetSize / 1024);
    return 0;
}
#endif
