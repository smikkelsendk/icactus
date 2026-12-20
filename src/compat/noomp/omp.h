/*
 * Builds without OpenMP (make NO_OPENMP=1, or macOS without Homebrew's
 * libomp): what the vendored code calls of it, for one thread. Its
 * #pragma omp loops then run serially (as in the WebAssembly build).
 */
#ifndef ICACTUS_NOOMP_H
#define ICACTUS_NOOMP_H
#include <pthread.h>
#include <time.h>

typedef pthread_mutex_t omp_lock_t;
static inline void omp_init_lock(omp_lock_t *l) { pthread_mutex_init(l, NULL); }
static inline void omp_destroy_lock(omp_lock_t *l) { pthread_mutex_destroy(l); }
static inline void omp_set_lock(omp_lock_t *l) { pthread_mutex_lock(l); }
static inline void omp_unset_lock(omp_lock_t *l) { pthread_mutex_unlock(l); }
static inline void omp_set_num_threads(int n) { (void)n; }
static inline int omp_get_thread_num(void) { return 0; }
static inline int omp_get_num_threads(void) { return 1; }
static inline int omp_get_max_threads(void) { return 1; }
static inline double omp_get_wtime(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec / 1e9;
}
#endif
