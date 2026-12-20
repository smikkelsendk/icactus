/*
 * Builds outside glibc but WebAssembly (macOS, Windows): rand, srand and
 * rand_r as glibc's, so that what depends on them is the same everywhere.
 * glibc's rand is random(): an additive feedback generator, x[i] = x[i-3] +
 * x[i-31], seeded by a Park-Miller generator, 310 values discarded; one
 * state for the process (behind a lock, as glibc's).
 */
#ifdef CC_GLIBC_RAND
#include <pthread.h>
#include <stdint.h>

static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static int32_t state[31];
static int f, r, seeded;

static int32_t next(void) {
    state[f] += (uint32_t)state[r];
    int32_t v = (int32_t)((uint32_t)state[f] >> 1);
    f = f + 1 == 31 ? 0 : f + 1;
    r = r + 1 == 31 ? 0 : r + 1;
    return v;
}

static void seed(unsigned s) {
    if (s == 0) s = 1;
    int32_t word = (int32_t)s;
    state[0] = word;
    for (int i = 1; i < 31; i++) {
        int32_t hi = word / 127773, lo = word % 127773;
        word = 16807 * lo - 2836 * hi;
        if (word < 0) word += 2147483647;
        state[i] = word;
    }
    f = 3, r = 0, seeded = 1;
    for (int i = 0; i < 310; i++) next();
}

void cc_srand(unsigned s) {
    pthread_mutex_lock(&lock);
    seed(s);
    pthread_mutex_unlock(&lock);
}

int cc_rand(void) {
    pthread_mutex_lock(&lock);
    if (!seeded) seed(1);
    int v = next();
    pthread_mutex_unlock(&lock);
    return v;
}

int cc_rand_r(unsigned *s) {
    unsigned next = *s;
    int result;
    next *= 1103515245, next += 12345;
    result = (unsigned)(next / 65536) % 2048;
    next *= 1103515245, next += 12345;
    result <<= 10, result ^= (unsigned)(next / 65536) % 1024;
    next *= 1103515245, next += 12345;
    result <<= 10, result ^= (unsigned)(next / 65536) % 1024;
    *s = next;
    return result;
}
#endif
