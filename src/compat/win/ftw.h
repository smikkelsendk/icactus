/* Windows: nftw, depth first (FTW_DEPTH), for removing the work directory */
#ifndef ICACTUS_WIN_FTW_H
#define ICACTUS_WIN_FTW_H
#include <dirent.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#define FTW_F 0
#define FTW_D 1
#define FTW_DNR 2
#define FTW_NS 3
#define FTW_DP 5
#define FTW_PHYS 1
#define FTW_DEPTH 8
struct FTW {
    int base, level;
};
static inline int cc_nftw_at(const char *path, int (*fn)(const char *, const struct stat *, int, struct FTW *), int level) {
    struct stat st;
    struct FTW ftw = { (int)(strrchr(path, '/') ? strrchr(path, '/') - path + 1 : 0), level };
    if (stat(path, &st) != 0) return fn(path, &st, FTW_NS, &ftw);
    if (S_ISDIR(st.st_mode)) {
        DIR *d = opendir(path);
        if (d) {
            struct dirent *e;
            while ((e = readdir(d)) != NULL) {
                if (strcmp(e->d_name, ".") == 0 || strcmp(e->d_name, "..") == 0) continue;
                size_t n = strlen(path) + strlen(e->d_name) + 2;
                char *sub = malloc(n);
                strcpy(sub, path), strcat(sub, "/"), strcat(sub, e->d_name);
                int r = cc_nftw_at(sub, fn, level + 1);
                free(sub);
                if (r != 0) { closedir(d); return r; }
            }
            closedir(d);
        }
        return fn(path, &st, d ? FTW_DP : FTW_DNR, &ftw);
    }
    return fn(path, &st, FTW_F, &ftw);
}
static inline int nftw(const char *path, int (*fn)(const char *, const struct stat *, int, struct FTW *), int fds, int flags) {
    (void)fds, (void)flags; // (depth first, physical: the only use)
    return cc_nftw_at(path, fn, 0);
}
#endif
