/*
 * Windows (MinGW-w64): the POSIX calls icactus and the vendored code make
 * that the C runtime lacks, from src/compat/posix_win.c. Included by
 * threadio.h, so into every file. Stub headers (sys/resource.h, dlfcn.h,
 * ftw.h) are in src/compat/win/.
 */
#ifndef ICACTUS_POSIX_WIN_H
#define ICACTUS_POSIX_WIN_H
#ifdef _WIN32
#include <direct.h>
#include <errno.h>
#include <fcntl.h>
#include <io.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <time.h>
#include <unistd.h>

ssize_t cc_getline(char **line, size_t *cap, FILE *f);
#define getline cc_getline

/* memory streams, on temporary files: open_memstream's *buf and *len are
 * brought up to date by fflush and fclose (as in POSIX) */
FILE *cc_open_memstream(char **buf, size_t *len);
FILE *cc_fmemopen(void *buf, size_t size, const char *mode);
int cc_fflush(FILE *f);
int cc_fclose(FILE *f);
#define open_memstream cc_open_memstream
#define fmemopen cc_fmemopen
#define fflush(f) cc_fflush(f) // (posix_win.c undefines them)
#define fclose(f) cc_fclose(f)

/* files: mkdir without a mode; realpath (with /); rename over a file; a
 * copy for a symbolic link; no links to read */
#define mkdir(p, m) _mkdir(p)
char *cc_realpath(const char *path, char *resolved);
int cc_rename(const char *from, const char *to);
int cc_symlink(const char *target, const char *path);
ssize_t cc_readlink(const char *path, char *buf, size_t n);
#define realpath cc_realpath
#define rename cc_rename
#define symlink cc_symlink
#define readlink cc_readlink

#define _SC_PAGESIZE 30
#define _SC_NPROCESSORS_ONLN 84
long cc_sysconf(int name);
#define sysconf cc_sysconf

#define fsync(fd) _commit(fd)
int cc_gethostname(char *name, int n); // (as winsock2.h declares it)
#define gethostname cc_gethostname

#ifndef localtime_r
struct tm *cc_localtime_r(const time_t *t, struct tm *out);
#define localtime_r cc_localtime_r
#endif
#endif
#endif
