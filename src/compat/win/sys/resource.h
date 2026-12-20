/* Windows: getrusage, for the times and peak memory the tools report */
#ifndef ICACTUS_WIN_SYS_RESOURCE_H
#define ICACTUS_WIN_SYS_RESOURCE_H
#include <sys/time.h>
#define RUSAGE_SELF 0
#define RUSAGE_CHILDREN (-1)
struct rusage {
    struct timeval ru_utime, ru_stime;
    long ru_maxrss; // kB
};
int getrusage(int who, struct rusage *r);
#endif
