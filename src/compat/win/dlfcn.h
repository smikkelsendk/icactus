/* Windows: no dynamic loading (cactus_consolidated only asks for jemalloc) */
#ifndef ICACTUS_WIN_DLFCN_H
#define ICACTUS_WIN_DLFCN_H
#define RTLD_LAZY 1
static inline void *dlopen(const char *f, int m) { (void)f, (void)m; return 0; }
static inline void *dlsym(void *h, const char *s) { (void)h, (void)s; return 0; }
#endif
