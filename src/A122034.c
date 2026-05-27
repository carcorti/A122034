/*
 * A122034.c
 *
 * OEIS A122034: primes p with exactly five representations p = a^2 + b^3
 * in positive integers (a,b).
 *
 * Language: ISO C17, optional OpenMP
 *
 * Build examples:
 *   gcc -std=c17 -O3 -march=znver4 -mtune=znver4 -flto -funroll-loops -fomit-frame-pointer -fopenmp -Wall -Wextra -Wshadow -Wconversion -Wdouble-promotion A122034.c -lm -o A122034
 *   gcc -std=c17 -O2 -g -Wall -Wextra -Wshadow -Wconversion -Wdouble-promotion -fsanitize=address,undefined A122034.c -lm -o A122034_san
 *
 * Main idea:
 *   Segment the p-range [low, high]. For the current segment, enumerate all
 *   positive pairs (a,b) for which low <= a^2 + b^3 <= high, retain only
 *   residues compatible with primality, sort the retained values, and scan
 *   equal runs. Runs of length 5 are then checked by deterministic Miller-Rabin.
 *
 * The p-range segmentation is exact: each value p belongs to exactly one
 * segment, and all its representations are counted inside that segment.
 */

#define _POSIX_C_SOURCE 200809L

#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#ifdef _OPENMP
#include <omp.h>
#else
#if defined(__GNUC__) || defined(__clang__)
#define A122034_UNUSED __attribute__((unused))
#else
#define A122034_UNUSED
#endif
static A122034_UNUSED int omp_get_max_threads(void) { return 1; }
static A122034_UNUSED int omp_get_thread_num(void) { return 0; }
static A122034_UNUSED void omp_set_num_threads(int n) { (void)n; }
#endif

#define PROGRAM_VERSION "A122034"
#define TARGET_REPS 5u
#define DEFAULT_LOW 1ULL
#define DEFAULT_HIGH 184799233ULL
#define DEFAULT_INITIAL_CAPACITY (1u << 20)
#define RESIDUE_MODULUS 30030u /* 2*3*5*7*11*13 */
/* This residue filter is necessary for primes > 13; A122034's known range starts far above 13. */
#define CACHELINE_BYTES 64u
#define DEFAULT_CHECKPOINT_INTERVAL_B 128ULL
#define DEFAULT_MAX_RAM_GIB 40.0
#define RETAINED_SORT_PEAK_BYTES_PER_VALUE 24.0
#define MAX_WITNESSES 32u

#define ARRAY_LEN(a) (sizeof(a) / sizeof((a)[0]))

static const uint64_t known_a122034[] = {
    3193361ULL, 4251817ULL, 4297609ULL, 17969129ULL, 22618657ULL,
    25266041ULL, 30003697ULL, 46918369ULL, 58896881ULL, 61953641ULL,
    64166273ULL, 70045993ULL, 70735409ULL, 76033889ULL, 82761857ULL,
    95049881ULL, 102087721ULL, 120618073ULL, 127318537ULL, 131584841ULL,
    177350489ULL, 184799233ULL
};

typedef struct __attribute__((aligned(CACHELINE_BYTES))) {
    uint64_t *data;
    size_t size;
    size_t cap;
} U64Vec;

_Static_assert(sizeof(U64Vec) % CACHELINE_BYTES == 0,
               "U64Vec must occupy an integral number of cache lines");
_Static_assert(_Alignof(U64Vec) >= CACHELINE_BYTES,
               "U64Vec must be cache-line aligned");

typedef struct {
    uint64_t *p;
    size_t size;
    size_t cap;
} HitList;

typedef struct {
    uint64_t a;
    uint64_t b;
} Witness;

typedef struct {
    uint64_t low;
    uint64_t high;
    int threads;
    size_t initial_capacity_per_thread;
    int use_mod_sieve;
    int validate;
    int bench_only;
    int quiet;
    const char *out_path;
    double target_minutes;
    const char *checkpoint_path;
    const char *resume_path;
    uint64_t checkpoint_interval_b;
    uint64_t stop_after_b;
    int stop_after_requested;
    double max_ram_gib;
} Config;

typedef struct {
    uint64_t pair_range_count;
    uint64_t pair_retained_count;
    size_t retained_values;
    uint64_t progress_total_pairs;
    uint64_t next_b;
    int stopped_early;
    double t_total;
    double t_enumerate;
    double t_merge;
    double t_checkpoint;
    double t_sort;
    double t_scan;
} Stats;

typedef struct {
    uint32_t square_mod[RESIDUE_MODULUS];
    uint32_t cube_mod[RESIDUE_MODULUS];
    uint8_t residue_ok[RESIDUE_MODULUS];
} ModTables;

static void die(const char *msg) {
    fprintf(stderr, "error: %s\n", msg);
    exit(EXIT_FAILURE);
}

static void die_errno(const char *msg) {
    fprintf(stderr, "error: %s: %s\n", msg, strerror(errno));
    exit(EXIT_FAILURE);
}

static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) die_errno("malloc failed");
    return p;
}

static void *xaligned_alloc(size_t alignment, size_t n) {
    void *p = NULL;
    int rc = posix_memalign(&p, alignment, n ? n : alignment);
    if (rc != 0) {
        errno = rc;
        die_errno("posix_memalign failed");
    }
    return p;
}

static void *xrealloc(void *ptr, size_t n) {
    void *p = realloc(ptr, n ? n : 1);
    if (!p) die_errno("realloc failed");
    return p;
}

static void u64vec_init(U64Vec *v, size_t cap) {
    if (cap > SIZE_MAX / sizeof(uint64_t)) die("initial vector capacity overflow");
    v->size = 0;
    v->cap = cap;
    v->data = cap ? (uint64_t *)xmalloc(cap * sizeof(uint64_t)) : NULL;
}

static void u64vec_free(U64Vec *v) {
    free(v->data);
    v->data = NULL;
    v->size = 0;
    v->cap = 0;
}

static void u64vec_reserve(U64Vec *v, size_t need) {
    if (need <= v->cap) return;
    size_t newcap = v->cap ? v->cap : 1024;
    while (newcap < need) {
        if (newcap > SIZE_MAX / 2) die("vector capacity overflow");
        newcap *= 2;
    }
    if (newcap > SIZE_MAX / sizeof(uint64_t)) die("vector byte-size overflow");
    v->data = (uint64_t *)xrealloc(v->data, newcap * sizeof(uint64_t));
    v->cap = newcap;
}

static inline void u64vec_push(U64Vec *v, uint64_t x) {
    if (v->size == v->cap) u64vec_reserve(v, v->size + 1);
    v->data[v->size++] = x;
}

static void u64vec_append(U64Vec *dst, const uint64_t *src, size_t n) {
    if (n == 0) return;
    if (dst->size > SIZE_MAX - n) die("vector append overflow");
    u64vec_reserve(dst, dst->size + n);
    memcpy(dst->data + dst->size, src, n * sizeof(uint64_t));
    dst->size += n;
}

static void hitlist_init(HitList *h) {
    h->p = NULL;
    h->size = 0;
    h->cap = 0;
}


static void hitlist_push(HitList *h, uint64_t p) {
    if (h->size == h->cap) {
        if (h->cap > SIZE_MAX / 2u) die("hit list capacity overflow");
        size_t newcap = h->cap ? 2u * h->cap : 64u;
        if (newcap > SIZE_MAX / sizeof(uint64_t)) die("hit list byte-size overflow");
        h->p = (uint64_t *)xrealloc(h->p, newcap * sizeof(uint64_t));
        h->cap = newcap;
    }
    h->p[h->size++] = p;
}

static double now_seconds(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) die_errno("clock_gettime failed");
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1.0e-9;
}

static uint64_t parse_u64_arg(const char *s, const char *name) {
    if (!s || *s == '\0' || *s == '-') {
        fprintf(stderr, "invalid %s: '%s'\n", name, s ? s : "(null)");
        exit(EXIT_FAILURE);
    }
    errno = 0;
    char *end = NULL;
    unsigned long long v = strtoull(s, &end, 0);
    if (errno != 0 || end == s || *end != '\0') {
        fprintf(stderr, "invalid %s: '%s'\n", name, s);
        exit(EXIT_FAILURE);
    }
    return (uint64_t)v;
}

static size_t parse_size_arg(const char *s, const char *name) {
    uint64_t v = parse_u64_arg(s, name);
    if (v > (uint64_t)SIZE_MAX) die("size_t argument overflow");
    return (size_t)v;
}

static double parse_double_arg(const char *s, const char *name) {
    errno = 0;
    char *end = NULL;
    double v = strtod(s, &end);
    if (errno != 0 || end == s || *end != '\0' || !(v >= 0.0)) {
        fprintf(stderr, "invalid %s: '%s'\n", name, s);
        exit(EXIT_FAILURE);
    }
    return v;
}

static void usage(FILE *fp) {
    fprintf(fp,
        "%s: segmented search for OEIS A122034\n\n"
        "Usage:\n"
        "  ./" PROGRAM_VERSION " [options]\n\n"
        "Options:\n"
        "  --low N                   lower inclusive p-bound; must be >= 1 (default: 1)\n"
        "  --high N                  upper inclusive p-bound (default: 184799233)\n"
        "  --threads T               OpenMP thread count (default: omp_get_max_threads())\n"
        "  --capacity N              initial uint64 slots per thread (default: 1048576)\n"
        "  --out FILE                write hits to FILE as TSV (atomic temp+rename)\n"
        "  --validate                run the known-term validation interval only\n"
        "                            (operational flags such as --threads, --no-mod-sieve, and --quiet still apply)\n"
        "  --bench                   enumerate/sort/scan but do not write output file\n"
        "                            (may be combined with --validate to time the canonical interval)\n"
        "  --target-minutes M        advisory target; warn if elapsed time exceeds M (0 disables)\n"
        "  --max-ram-gib G           fail before enumeration if estimated sort peak exceeds G GiB\n"
        "                            (default: 40; use 0 to disable the guard)\n"
        "  --checkpoint FILE         atomically save resumable enumeration state\n"
        "  --resume FILE             resume from a checkpoint written by --checkpoint\n"
        "  --checkpoint-interval-b N checkpoint every N completed b-values (default: 128)\n"
        "  --stop-after-b N          testing hook: stop at first checkpoint boundary >= N\n"
        "  --no-mod-sieve            disable residue filter modulo 2*3*5*7*11*13\n"
        "  --quiet                   suppress progress messages\n"
        "  --help                    show this help\n\n"
        "Repeated value options use last occurrence wins semantics.\n"
        "Output columns: index_in_segment, p, representation_count, witnesses\n"
        "Operational note: for searches up to 10^15, use p-segments sized by --max-ram-gib;\n"
        "a single unsegmented [1,10^15] run is intentionally rejected by the RAM guard.\n",
        PROGRAM_VERSION);
}

static void parse_args(int argc, char **argv, Config *cfg) {
    int explicit_low = 0;
    int explicit_high = 0;

    cfg->low = DEFAULT_LOW;
    cfg->high = DEFAULT_HIGH;
    cfg->threads = omp_get_max_threads();
    cfg->initial_capacity_per_thread = DEFAULT_INITIAL_CAPACITY;
    cfg->use_mod_sieve = 1;
    cfg->validate = 0;
    cfg->bench_only = 0;
    cfg->quiet = 0;
    cfg->out_path = NULL;
    cfg->target_minutes = 90.0;
    cfg->checkpoint_path = NULL;
    cfg->resume_path = NULL;
    cfg->checkpoint_interval_b = DEFAULT_CHECKPOINT_INTERVAL_B;
    cfg->stop_after_b = 0;
    cfg->stop_after_requested = 0;
    cfg->max_ram_gib = DEFAULT_MAX_RAM_GIB;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--low") == 0) {
            if (++i >= argc) die("--low needs an argument");
            cfg->low = parse_u64_arg(argv[i], "--low");
            explicit_low = 1;
        } else if (strcmp(argv[i], "--high") == 0) {
            if (++i >= argc) die("--high needs an argument");
            cfg->high = parse_u64_arg(argv[i], "--high");
            explicit_high = 1;
        } else if (strcmp(argv[i], "--threads") == 0) {
            if (++i >= argc) die("--threads needs an argument");
            uint64_t t = parse_u64_arg(argv[i], "--threads");
            if (t == 0 || t > 1024) die("--threads must be in [1,1024]");
            cfg->threads = (int)t;
        } else if (strcmp(argv[i], "--capacity") == 0) {
            if (++i >= argc) die("--capacity needs an argument");
            cfg->initial_capacity_per_thread = parse_size_arg(argv[i], "--capacity");
        } else if (strcmp(argv[i], "--out") == 0) {
            if (++i >= argc) die("--out needs an argument");
            cfg->out_path = argv[i];
        } else if (strcmp(argv[i], "--validate") == 0) {
            cfg->validate = 1;
        } else if (strcmp(argv[i], "--bench") == 0) {
            cfg->bench_only = 1;
        } else if (strcmp(argv[i], "--target-minutes") == 0) {
            if (++i >= argc) die("--target-minutes needs an argument");
            cfg->target_minutes = parse_double_arg(argv[i], "--target-minutes");
        } else if (strcmp(argv[i], "--max-ram-gib") == 0) {
            if (++i >= argc) die("--max-ram-gib needs an argument");
            cfg->max_ram_gib = parse_double_arg(argv[i], "--max-ram-gib");
        } else if (strcmp(argv[i], "--checkpoint") == 0) {
            if (++i >= argc) die("--checkpoint needs an argument");
            cfg->checkpoint_path = argv[i];
        } else if (strcmp(argv[i], "--resume") == 0) {
            if (++i >= argc) die("--resume needs an argument");
            cfg->resume_path = argv[i];
        } else if (strcmp(argv[i], "--checkpoint-interval-b") == 0) {
            if (++i >= argc) die("--checkpoint-interval-b needs an argument");
            cfg->checkpoint_interval_b = parse_u64_arg(argv[i], "--checkpoint-interval-b");
            if (cfg->checkpoint_interval_b == 0) die("--checkpoint-interval-b must be positive");
        } else if (strcmp(argv[i], "--stop-after-b") == 0) {
            if (++i >= argc) die("--stop-after-b needs an argument");
            cfg->stop_after_b = parse_u64_arg(argv[i], "--stop-after-b");
            cfg->stop_after_requested = 1;
        } else if (strcmp(argv[i], "--no-mod-sieve") == 0) {
            cfg->use_mod_sieve = 0;
        } else if (strcmp(argv[i], "--quiet") == 0) {
            cfg->quiet = 1;
        } else if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            usage(stdout);
            exit(EXIT_SUCCESS);
        } else {
            fprintf(stderr, "unknown option: %s\n", argv[i]);
            usage(stderr);
            exit(EXIT_FAILURE);
        }
    }

    if (cfg->validate) {
        if ((explicit_low && cfg->low != DEFAULT_LOW) ||
            (explicit_high && cfg->high != DEFAULT_HIGH)) {
            die("--validate requires the canonical interval [1,184799233]");
        }
        cfg->low = DEFAULT_LOW;
        cfg->high = DEFAULT_HIGH;
    }

    if (cfg->resume_path && !cfg->checkpoint_path) {
        if (!cfg->quiet) {
            fprintf(stderr,
                    "[%s] note: --checkpoint unset; future checkpoints will overwrite '%s'.\n",
                    PROGRAM_VERSION, cfg->resume_path);
        }
        cfg->checkpoint_path = cfg->resume_path;
    }
    if (cfg->stop_after_requested && !cfg->checkpoint_path) {
        die("--stop-after-b requires --checkpoint");
    }
    if (cfg->bench_only && cfg->out_path) {
        die("--bench cannot be combined with --out because benchmark mode does not write hits");
    }
    if (cfg->bench_only && (cfg->checkpoint_path || cfg->resume_path || cfg->stop_after_requested)) {
        die("--bench cannot be combined with checkpoint/resume controls");
    }
    if (cfg->low == 0) die("low must be >= 1 because A122034 uses positive a,b");
    if (cfg->low > cfg->high) die("low must be <= high");
    if (cfg->threads < 1) cfg->threads = 1;
}

static uint64_t isqrt_u64(uint64_t n) {
    uint64_t x = (uint64_t)sqrtl((long double)n);
    while ((__uint128_t)(x + 1) * (x + 1) <= n) ++x;
    while ((__uint128_t)x * x > n) --x;
    return x;
}

static uint64_t icbrt_u64(uint64_t n) {
    uint64_t x = (uint64_t)cbrtl((long double)n);
    while ((__uint128_t)(x + 1) * (x + 1) * (x + 1) <= n) ++x;
    while ((__uint128_t)x * x * x > n) --x;
    return x;
}

static int is_square_u64(uint64_t n, uint64_t *root_out) {
    uint64_t r = isqrt_u64(n);
    if ((__uint128_t)r * r == n) {
        if (root_out) *root_out = r;
        return 1;
    }
    return 0;
}

static void init_mod_tables(ModTables *mt) {
    for (uint32_t r = 0; r < RESIDUE_MODULUS; ++r) {
        mt->square_mod[r] = (uint32_t)(((uint64_t)r * r) % RESIDUE_MODULUS);
        mt->cube_mod[r] = (uint32_t)(((__uint128_t)r * r * r) % RESIDUE_MODULUS);
    }
    for (uint32_t r = 0; r < RESIDUE_MODULUS; ++r) {
        mt->residue_ok[r] = (uint8_t)((r & 1u) && (r % 3u) && (r % 5u) &&
                                      (r % 7u) && (r % 11u) && (r % 13u));
    }
}

static inline uint64_t mul_mod_u64(uint64_t a, uint64_t b, uint64_t m) {
    return (uint64_t)((__uint128_t)a * b % m);
}

static uint64_t pow_mod_u64(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1 % m;
    a %= m;
    while (e) {
        if (e & 1u) r = mul_mod_u64(r, a, m);
        e >>= 1u;
        if (e) a = mul_mod_u64(a, a, m);
    }
    return r;
}

static int is_prime_u64(uint64_t n) {
    static const uint32_t small_primes[] = {
        2u, 3u, 5u, 7u, 11u, 13u, 17u, 19u, 23u, 29u, 31u, 37u,
        41u, 43u, 47u, 53u, 59u, 61u, 67u, 71u, 73u, 79u, 83u, 89u, 97u
    };
    if (n < 2) return 0;
    for (size_t i = 0; i < ARRAY_LEN(small_primes); ++i) {
        uint32_t p = small_primes[i];
        if (n == p) return 1;
        if (n % p == 0) return 0;
    }

    uint64_t d = n - 1;
    unsigned s = 0;
    while ((d & 1u) == 0) {
        d >>= 1u;
        ++s;
    }

    /* Deterministic Miller-Rabin bases for all 64-bit unsigned integers. */
    static const uint64_t bases[] = {
        2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL
    };

    for (size_t i = 0; i < ARRAY_LEN(bases); ++i) {
        uint64_t a = bases[i] % n;
        if (a == 0) continue;
        uint64_t x = pow_mod_u64(a, d, n);
        if (x == 1 || x == n - 1) continue;
        int witness = 1;
        for (unsigned r = 1; r < s; ++r) {
            x = mul_mod_u64(x, x, n);
            if (x == n - 1) {
                witness = 0;
                break;
            }
        }
        if (witness) return 0;
    }
    return 1;
}

static void radix_sort_u64(uint64_t *a, size_t n) {
    if (n < 2) return;
    if (n > SIZE_MAX / sizeof(uint64_t)) die("radix sort allocation overflow");
    uint64_t *tmp = (uint64_t *)xmalloc(n * sizeof(uint64_t));
    uint64_t *src = a;
    uint64_t *dst = tmp;

    for (unsigned pass = 0; pass < 8; ++pass) {
        size_t count[256] = {0};
        const unsigned shift = 8u * pass;
        for (size_t i = 0; i < n; ++i) {
            ++count[(src[i] >> shift) & 0xffu];
        }
        size_t sum = 0;
        for (size_t b = 0; b < 256; ++b) {
            size_t c = count[b];
            count[b] = sum;
            sum += c;
        }
        for (size_t i = 0; i < n; ++i) {
            uint8_t key = (uint8_t)((src[i] >> shift) & 0xffu);
            dst[count[key]++] = src[i];
        }
        uint64_t *swap = src;
        src = dst;
        dst = swap;
    }

    if (src != a) memcpy(a, src, n * sizeof(uint64_t));
    free(tmp);
}

static size_t collect_witnesses(uint64_t p, Witness *w, size_t max_w) {
    size_t count = 0;
    uint64_t bmax = icbrt_u64(p);
    for (uint64_t b = 1; b <= bmax; ++b) {
        uint64_t b3 = (uint64_t)((__uint128_t)b * b * b);
        if (b3 >= p) break;
        uint64_t rem = p - b3;
        uint64_t a = 0;
        if (is_square_u64(rem, &a) && a > 0) {
            if (count < max_w) {
                /*
                 * For every uint64_t p, isqrt(p) <= UINT32_MAX and
                 * icbrt(p) is much smaller, but the witness display type is
                 * uint64_t in v6 so future wider-range adaptations remain
                 * lossless at the output boundary.
                 */
                w[count].a = a;
                w[count].b = b;
            }
            ++count;
        }
    }
    return count;
}

static uint64_t ceil_sqrt_u64(uint64_t n) {
    uint64_t r = isqrt_u64(n);
    if ((__uint128_t)r * r < n) ++r;
    return r;
}

static int bounds_for_b(const Config *cfg, uint64_t b,
                        uint64_t *out_amin, uint64_t *out_amax,
                        uint64_t *out_b3) {
    const __uint128_t b3w = (__uint128_t)b * b * b;
    if (b3w > cfg->high) return 0;

    const uint64_t b3 = (uint64_t)b3w;
    const uint64_t rem_high = cfg->high - b3;
    if (rem_high == 0) return 0;

    const uint64_t amax = isqrt_u64(rem_high);
    if (amax == 0) return 0;

    uint64_t amin = 1;
    if (b3 < cfg->low) {
        const uint64_t diff = cfg->low - b3;
        if (diff > 1) amin = ceil_sqrt_u64(diff);
    }

    if (amin > amax) return 0;
    *out_amin = amin;
    *out_amax = amax;
    *out_b3 = b3;
    return 1;
}

static uint64_t count_pairs_in_range_exact(const Config *cfg, uint64_t bmax) {
    uint64_t total = 0;
    for (uint64_t b = 1; b <= bmax; ++b) {
        uint64_t amin = 0, amax = 0, b3 = 0;
        if (!bounds_for_b(cfg, b, &amin, &amax, &b3)) continue;
        (void)b3;
        const uint64_t n = amax - amin + 1u;
        if (UINT64_MAX - total < n) die("pair count overflow");
        total += n;
    }
    return total;
}

static void enumerate_b_range(const Config *cfg, const ModTables *mt,
                              uint64_t b_first, uint64_t b_last,
                              U64Vec *locals, int nthreads,
                              uint64_t *out_pair_range_count,
                              uint64_t *out_pair_retained_count) {
    for (int t = 0; t < nthreads; ++t) locals[t].size = 0;

    uint64_t pair_range_count = 0;
    uint64_t pair_retained_count = 0;

#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads) reduction(+:pair_range_count,pair_retained_count)
    {
        const int tid = omp_get_thread_num();
        U64Vec *vec = &locals[tid];
#pragma omp for schedule(dynamic, 16)
        for (int64_t bb = (int64_t)b_first; bb <= (int64_t)b_last; ++bb) {
            const uint64_t b = (uint64_t)bb;
            uint64_t amin = 0, amax = 0, b3 = 0;
            if (!bounds_for_b(cfg, b, &amin, &amax, &b3)) continue;

            __uint128_t a2 = (__uint128_t)amin * amin;
            uint32_t amod = (uint32_t)(amin % (uint64_t)RESIDUE_MODULUS);
            const uint32_t b3mod = mt->cube_mod[(uint32_t)(b % (uint64_t)RESIDUE_MODULUS)];

            for (uint64_t a = amin; a <= amax; ++a) {
                const uint64_t p = (uint64_t)(a2 + b3);
                ++pair_range_count;

                if (cfg->use_mod_sieve) {
                    uint32_t r = mt->square_mod[amod] + b3mod;
                    if (r >= RESIDUE_MODULUS) r -= RESIDUE_MODULUS;
                    if (!mt->residue_ok[r]) goto next_a;
                }

                u64vec_push(vec, p);
                ++pair_retained_count;

next_a:
                if (a == amax) break;
                a2 += 2u * a + 1u;
                ++amod;
                if (amod == RESIDUE_MODULUS) amod = 0U;
            }
        }
    }
#else
    (void)nthreads;
    U64Vec *vec = &locals[0];
    for (uint64_t b = b_first; b <= b_last; ++b) {
        uint64_t amin = 0, amax = 0, b3 = 0;
        if (!bounds_for_b(cfg, b, &amin, &amax, &b3)) continue;

        __uint128_t a2 = (__uint128_t)amin * amin;
        uint32_t amod = (uint32_t)(amin % (uint64_t)RESIDUE_MODULUS);
        const uint32_t b3mod = mt->cube_mod[(uint32_t)(b % (uint64_t)RESIDUE_MODULUS)];

        for (uint64_t a = amin; a <= amax; ++a) {
            const uint64_t p = (uint64_t)(a2 + b3);
            ++pair_range_count;
            if (cfg->use_mod_sieve) {
                uint32_t r = mt->square_mod[amod] + b3mod;
                if (r >= RESIDUE_MODULUS) r -= RESIDUE_MODULUS;
                if (!mt->residue_ok[r]) goto serial_next_a;
            }
            u64vec_push(vec, p);
            ++pair_retained_count;
serial_next_a:
            if (a == amax) break;
            a2 += 2u * a + 1u;
            ++amod;
            if (amod == RESIDUE_MODULUS) amod = 0U;
        }
    }
#endif

    *out_pair_range_count = pair_range_count;
    *out_pair_retained_count = pair_retained_count;
}

static char *checkpoint_tmp_path(const char *path) {
    const size_t n = strlen(path) + 64u;
    char *tmp = (char *)xmalloc(n);
    snprintf(tmp, n, "%s.tmp.%ld", path, (long)getpid());
    return tmp;
}

static void checkpoint_cleanup_and_die(const char *msg, FILE *fp, char *tmp) {
    const int saved_errno = errno;
    if (fp) (void)fclose(fp);
    if (tmp) {
        (void)unlink(tmp);
        free(tmp);
    }
    errno = saved_errno;
    die_errno(msg);
}

static void fsync_parent_directory(const char *path) {
    const char *slash = strrchr(path, '/');
    char *dir = NULL;

    if (!slash) {
        dir = (char *)xmalloc(2);
        strcpy(dir, ".");
    } else if (slash == path) {
        dir = (char *)xmalloc(2);
        strcpy(dir, "/");
    } else {
        const size_t n = (size_t)(slash - path);
        dir = (char *)xmalloc(n + 1u);
        memcpy(dir, path, n);
        dir[n] = '\0';
    }

    int fd = open(dir, O_RDONLY);
    if (fd < 0) {
        free(dir);
        die_errno("cannot open checkpoint parent directory");
    }
    if (fsync(fd) != 0) {
        const int saved_errno = errno;
        (void)close(fd);
        free(dir);
        errno = saved_errno;
        die_errno("cannot fsync checkpoint parent directory");
    }
    if (close(fd) != 0) {
        free(dir);
        die_errno("cannot close checkpoint parent directory");
    }
    free(dir);
}

static void write_checkpoint_atomic(const char *path, const Config *cfg,
                                    uint64_t next_b,
                                    uint64_t pair_range_count,
                                    uint64_t pair_retained_count,
                                    const U64Vec *values) {
    if (!path) return;

    char *tmp = checkpoint_tmp_path(path);
    FILE *fp = fopen(tmp, "wb");
    if (!fp) {
        free(tmp);
        die_errno("cannot open checkpoint temp file");
    }

    if (fprintf(fp,
                "A122034_V8_CHECKPOINT 1\n"
                "low %" PRIu64 "\n"
                "high %" PRIu64 "\n"
                "next_b %" PRIu64 "\n"
                "pair_range_count %" PRIu64 "\n"
                "pair_retained_count %" PRIu64 "\n"
                "values_count %zu\n"
                "mod_sieve %d\n"
                "END_HEADER\n",
                cfg->low, cfg->high, next_b,
                pair_range_count, pair_retained_count, values->size,
                cfg->use_mod_sieve) < 0) {
        checkpoint_cleanup_and_die("cannot write checkpoint header", fp, tmp);
    }

    if (values->size &&
        fwrite(values->data, sizeof(uint64_t), values->size, fp) != values->size) {
        checkpoint_cleanup_and_die("cannot write checkpoint payload", fp, tmp);
    }

    if (fflush(fp) != 0) checkpoint_cleanup_and_die("cannot flush checkpoint", fp, tmp);
    if (fsync(fileno(fp)) != 0) checkpoint_cleanup_and_die("cannot fsync checkpoint", fp, tmp);
    if (fclose(fp) != 0) {
        const int saved_errno = errno;
        (void)unlink(tmp);
        free(tmp);
        errno = saved_errno;
        die_errno("cannot close checkpoint");
    }
    fp = NULL;

    if (rename(tmp, path) != 0) {
        const int saved_errno = errno;
        (void)unlink(tmp);
        free(tmp);
        errno = saved_errno;
        die_errno("cannot install checkpoint");
    }
    fsync_parent_directory(path);
    free(tmp);
}

static void read_checkpoint(const char *path, const Config *cfg,
                            uint64_t bmax,
                            uint64_t *next_b,
                            uint64_t *pair_range_count,
                            uint64_t *pair_retained_count,
                            U64Vec *values) {
    FILE *fp = fopen(path, "rb");
    if (!fp) die_errno("cannot open resume checkpoint");

    char line[256] = {0};
    char key[64] = {0};
    unsigned version = 0;
    if (!fgets(line, sizeof(line), fp) ||
        sscanf(line, "%63s %u", key, &version) != 2 ||
        (strcmp(key, "A122034_V8_CHECKPOINT") != 0 &&
         strcmp(key, "A122034_V7_CHECKPOINT") != 0 &&
         strcmp(key, "A122034_V6_CHECKPOINT") != 0 &&
         strcmp(key, "A122034_V5_CHECKPOINT") != 0 &&
         strcmp(key, "A122034_V4_CHECKPOINT") != 0 &&
         strcmp(key, "A122034_V3_CHECKPOINT") != 0) ||
        version != 1u) {
        (void)fclose(fp);
        die("invalid checkpoint header");
    }

    uint64_t low = 0, high = 0, nb = 0, range_count = 0, retained_count = 0;
    size_t values_count = 0;
    int checkpoint_mod_sieve = -1;
    int saw_low = 0, saw_high = 0, saw_next_b = 0, saw_range = 0;
    int saw_retained = 0, saw_values = 0;

    while (fgets(line, sizeof(line), fp)) {
        if (strcmp(line, "END_HEADER\n") == 0) {
            break;
        }

        if (sscanf(line, "low %" SCNu64, &low) == 1) {
            saw_low = 1;
        } else if (sscanf(line, "high %" SCNu64, &high) == 1) {
            saw_high = 1;
        } else if (sscanf(line, "next_b %" SCNu64, &nb) == 1) {
            saw_next_b = 1;
        } else if (sscanf(line, "pair_range_count %" SCNu64, &range_count) == 1) {
            saw_range = 1;
        } else if (sscanf(line, "pair_retained_count %" SCNu64, &retained_count) == 1) {
            saw_retained = 1;
        } else if (sscanf(line, "values_count %zu", &values_count) == 1) {
            saw_values = 1;
        } else if (sscanf(line, "mod_sieve %d", &checkpoint_mod_sieve) == 1) {
            if (checkpoint_mod_sieve != 0 && checkpoint_mod_sieve != 1) {
                (void)fclose(fp);
                die("checkpoint contains invalid mod_sieve state");
            }
        } else {
            (void)fclose(fp);
            die("invalid checkpoint metadata");
        }
    }

    if (strcmp(line, "END_HEADER\n") != 0) {
        (void)fclose(fp);
        die("invalid checkpoint end marker");
    }
    if (!saw_low || !saw_high || !saw_next_b || !saw_range ||
        !saw_retained || !saw_values) {
        (void)fclose(fp);
        die("checkpoint metadata is incomplete");
    }

    if (checkpoint_mod_sieve >= 0 && checkpoint_mod_sieve != cfg->use_mod_sieve) {
        (void)fclose(fp);
        die("checkpoint mod_sieve state does not match current CLI flags");
    }
    if (checkpoint_mod_sieve < 0 && !cfg->use_mod_sieve) {
        (void)fclose(fp);
        die("legacy checkpoint lacks mod_sieve state; resume it with the default modular sieve enabled");
    }

    if (low != cfg->low || high != cfg->high) {
        (void)fclose(fp);
        die("checkpoint range does not match --low/--high");
    }
    if (nb == 0 || nb > bmax + 1u) {
        (void)fclose(fp);
        die("checkpoint contains invalid next_b");
    }

    const uint64_t pair_upper = count_pairs_in_range_exact(cfg, bmax);
    if ((uint64_t)values_count > pair_upper) {
        (void)fclose(fp);
        die("checkpoint values_count exceeds pair upper bound");
    }
    if (retained_count > range_count || retained_count > pair_upper ||
        range_count > pair_upper || (uint64_t)values_count != retained_count) {
        (void)fclose(fp);
        die("checkpoint counters are inconsistent");
    }

    u64vec_reserve(values, values_count);
    values->size = values_count;
    if (values_count &&
        fread(values->data, sizeof(uint64_t), values_count, fp) != values_count) {
        (void)fclose(fp);
        die("truncated checkpoint payload");
    }
    if (fclose(fp) != 0) die_errno("cannot close checkpoint");

    *next_b = nb;
    *pair_range_count = range_count;
    *pair_retained_count = retained_count;
}

static double estimate_retained_values(uint64_t pair_count, int use_mod_sieve) {
    const double retained_fraction = use_mod_sieve ? (5760.0 / 30030.0) : 1.0;
    return (double)pair_count * retained_fraction;
}

static double estimate_retained_bytes(uint64_t pair_count, int use_mod_sieve) {
    return estimate_retained_values(pair_count, use_mod_sieve) * (double)sizeof(uint64_t);
}

static double estimate_sort_peak_bytes(uint64_t pair_count, int use_mod_sieve) {
    /*
     * Conservative working estimate:
     *   - up to ~2N uint64_t slots for values[] after geometric growth;
     *   - N uint64_t slots for radix-sort scratch.
     * This deliberately excludes OS/page/cache allocator overhead and checkpoint
     * payloads, so production campaigns should leave additional headroom.
     */
    return estimate_retained_values(pair_count, use_mod_sieve) *
           RETAINED_SORT_PEAK_BYTES_PER_VALUE;
}

static uint64_t *run_segment(const Config *cfg, const ModTables *mt,
                             size_t *out_n, Stats *st) {
    memset(st, 0, sizeof(*st));
    const double t0 = now_seconds();
    const uint64_t bmax = icbrt_u64(cfg->high);
    const int nthreads = cfg->threads;

    U64Vec values;
    u64vec_init(&values, 0);

    uint64_t next_b = 1;
    uint64_t pair_range_count = 0;
    uint64_t pair_retained_count = 0;

    if (cfg->resume_path) {
        read_checkpoint(cfg->resume_path, cfg, bmax, &next_b, &pair_range_count,
                        &pair_retained_count, &values);
        if (!cfg->quiet) {
            fprintf(stderr, "[%s] resumed checkpoint: next_b=%" PRIu64
                    ", retained=%zu\n", PROGRAM_VERSION, next_b, values.size);
        }
    }

    if (next_b > bmax + 1u) die("checkpoint next_b is beyond this segment");

    st->progress_total_pairs = count_pairs_in_range_exact(cfg, bmax);

    const double est_values = estimate_retained_values(st->progress_total_pairs,
                                                       cfg->use_mod_sieve);
    const double est_array_gib = estimate_retained_bytes(st->progress_total_pairs,
                                                         cfg->use_mod_sieve) /
                                 1073741824.0;
    const double est_peak_gib = estimate_sort_peak_bytes(st->progress_total_pairs,
                                                         cfg->use_mod_sieve) /
                                1073741824.0;

    if (cfg->max_ram_gib > 0.0 && est_peak_gib > cfg->max_ram_gib) {
        fprintf(stderr,
                "[%s] estimated retained values %.3e, retained array %.2f GiB, "
                "sort peak %.2f GiB; RAM guard is %.2f GiB.\n",
                PROGRAM_VERSION, est_values, est_array_gib, est_peak_gib,
                cfg->max_ram_gib);
        fprintf(stderr,
                "[%s] refuse to enumerate this segment. Split the p-range with "
                "--low/--high, raise --max-ram-gib, or use --max-ram-gib 0 to disable.\n",
                PROGRAM_VERSION);
        die("estimated peak RAM exceeds --max-ram-gib");
    }

    if (!cfg->quiet) {
        fprintf(stderr,
                "[%s] RAM estimate: retained %.3e values, array %.2f GiB, "
                "sort peak %.2f GiB, guard %.2f GiB%s\n",
                PROGRAM_VERSION, est_values, est_array_gib, est_peak_gib,
                cfg->max_ram_gib,
                cfg->max_ram_gib > 0.0 ? "" : " (disabled)");
    }

    if (est_values > 0.0 && est_values < (double)SIZE_MAX && values.cap < (size_t)est_values) {
        u64vec_reserve(&values, (size_t)est_values);
    }

    U64Vec *locals = (U64Vec *)xaligned_alloc(CACHELINE_BYTES,
                                              (size_t)nthreads * sizeof(U64Vec));
    for (int t = 0; t < nthreads; ++t) {
        u64vec_init(&locals[t], cfg->initial_capacity_per_thread);
    }

    while (next_b <= bmax) {
        const uint64_t interval = cfg->checkpoint_path ? cfg->checkpoint_interval_b : (bmax ? bmax : 1u);
        uint64_t end_b = next_b;
        if (UINT64_MAX - end_b + 1u < interval) {
            end_b = bmax;
        } else {
            end_b = next_b + interval - 1u;
            if (end_b > bmax) end_b = bmax;
        }

        uint64_t chunk_pair_range = 0;
        uint64_t chunk_pair_retained = 0;

        const double t_enum0 = now_seconds();
        enumerate_b_range(cfg, mt, next_b, end_b, locals, nthreads,
                          &chunk_pair_range, &chunk_pair_retained);
        st->t_enumerate += now_seconds() - t_enum0;

        const double t_merge0 = now_seconds();
        for (int t = 0; t < nthreads; ++t) {
            u64vec_append(&values, locals[t].data, locals[t].size);
            locals[t].size = 0;
        }
        st->t_merge += now_seconds() - t_merge0;

        pair_range_count += chunk_pair_range;
        pair_retained_count += chunk_pair_retained;
        next_b = end_b + 1u;

        st->pair_range_count = pair_range_count;
        st->pair_retained_count = pair_retained_count;
        st->retained_values = values.size;
        st->next_b = next_b;

        if (cfg->checkpoint_path) {
            const double t_ckpt0 = now_seconds();
            write_checkpoint_atomic(cfg->checkpoint_path, cfg, next_b,
                                    pair_range_count, pair_retained_count,
                                    &values);
            st->t_checkpoint += now_seconds() - t_ckpt0;
        }

        if (!cfg->quiet && st->progress_total_pairs) {
            const double frac = (double)pair_range_count / (double)st->progress_total_pairs;
            const double elapsed = now_seconds() - t0;
            const double eta = (frac > 0.0) ? elapsed * (1.0 / frac - 1.0) : 0.0;
            fprintf(stderr,
                    "[%s] progress: b=%" PRIu64 "/%" PRIu64
                    ", pairs=%" PRIu64 "/%" PRIu64 " (%.2f%%), ETA %.1fs\n",
                    PROGRAM_VERSION, end_b, bmax, pair_range_count,
                    st->progress_total_pairs, 100.0 * frac, eta);
        }

        if (cfg->stop_after_requested && end_b >= cfg->stop_after_b) {
            for (int t = 0; t < nthreads; ++t) u64vec_free(&locals[t]);
            free(locals);
            u64vec_free(&values);
            st->stopped_early = 1;
            st->t_total = now_seconds() - t0;
            *out_n = 0;
            return NULL;
        }
    }

    for (int t = 0; t < nthreads; ++t) u64vec_free(&locals[t]);
    free(locals);

    st->retained_values = values.size;
    st->pair_range_count = pair_range_count;
    st->pair_retained_count = pair_retained_count;
    st->next_b = next_b;

    const double t_sort0 = now_seconds();
    radix_sort_u64(values.data, values.size);
    st->t_sort = now_seconds() - t_sort0;

    HitList hits;
    hitlist_init(&hits);
    const double t_scan0 = now_seconds();
    for (size_t i = 0; i < values.size;) {
        size_t j = i + 1;
        while (j < values.size && values.data[j] == values.data[i]) ++j;
        const size_t run = j - i;
        if (run == TARGET_REPS && is_prime_u64(values.data[i])) {
            hitlist_push(&hits, values.data[i]);
        }
        i = j;
    }
    st->t_scan = now_seconds() - t_scan0;

    u64vec_free(&values);

    st->t_total = now_seconds() - t0;
    *out_n = hits.size;
    return hits.p; /* ownership transferred */
}



static char *make_temp_path(const char *path, const char *tag) {
    const int n = snprintf(NULL, 0, "%s.%s.%ld", path, tag, (long)getpid());
    if (n < 0) die("snprintf failed while constructing temporary path");
    char *tmp = (char *)xmalloc((size_t)n + 1u);
    const int m = snprintf(tmp, (size_t)n + 1u, "%s.%s.%ld", path, tag, (long)getpid());
    if (m != n) {
        free(tmp);
        die("temporary path construction changed length");
    }
    return tmp;
}

static void preflight_output_path(const char *path) {
    if (!path) return;
    char *tmp = make_temp_path(path, "probe");
    FILE *fp = fopen(tmp, "w");
    if (!fp) {
        free(tmp);
        die_errno("cannot create temporary output file in target directory");
    }
    if (fclose(fp) != 0) {
        const int saved = errno;
        (void)unlink(tmp);
        free(tmp);
        errno = saved;
        die_errno("cannot close temporary output probe");
    }
    if (unlink(tmp) != 0) {
        const int saved = errno;
        free(tmp);
        errno = saved;
        die_errno("cannot remove temporary output probe");
    }
    free(tmp);
}

static void write_hits(const char *path, const uint64_t *hits, size_t n) {
    char *tmp_path = NULL;
    FILE *fp = stdout;

    if (path) {
        tmp_path = make_temp_path(path, "tmp");
        fp = fopen(tmp_path, "w");
        if (!fp) {
            free(tmp_path);
            die_errno("cannot open temporary output file");
        }
    }

    if (fprintf(fp, "# index_in_segment\tp\trepresentation_count\twitnesses\n") < 0) {
        die_errno("cannot write output header");
    }

    Witness w[MAX_WITNESSES];
    for (size_t i = 0; i < n; ++i) {
        size_t cnt = collect_witnesses(hits[i], w, MAX_WITNESSES);
        if (fprintf(fp, "%zu\t%" PRIu64 "\t%zu\t", i + 1u, hits[i], cnt) < 0) {
            die_errno("cannot write output row");
        }
        for (size_t k = 0; k < cnt && k < MAX_WITNESSES; ++k) {
            if (fprintf(fp, "%s(%" PRIu64 ",%" PRIu64 ")", k ? "," : "", w[k].a, w[k].b) < 0) {
                die_errno("cannot write witness");
            }
        }
        if (cnt > MAX_WITNESSES && fprintf(fp, ",...") < 0) {
            die_errno("cannot write witness truncation marker");
        }
        if (fprintf(fp, "\n") < 0) die_errno("cannot terminate output row");
    }

    if (path) {
        if (fflush(fp) != 0) die_errno("cannot flush temporary output file");
        if (fsync(fileno(fp)) != 0) die_errno("cannot fsync temporary output file");
        if (fclose(fp) != 0) die_errno("cannot close temporary output file");
        if (rename(tmp_path, path) != 0) {
            const int saved = errno;
            (void)unlink(tmp_path);
            free(tmp_path);
            errno = saved;
            die_errno("cannot atomically install output file");
        }
        free(tmp_path);
        fsync_parent_directory(path);
    } else {
        if (fflush(fp) != 0) die_errno("cannot flush stdout");
    }
}

static int validate_hits(const uint64_t *hits, size_t n) {
    const size_t k = ARRAY_LEN(known_a122034);
    if (n != k) { fprintf(stderr, "validation failed: expected %zu hits, got %zu\n", k, n); return 0; }
    for (size_t i = 0; i < k; ++i) if (hits[i] != known_a122034[i]) {
        fprintf(stderr, "validation failed at index %zu: expected %" PRIu64 ", got %" PRIu64 "\n", i + 1, known_a122034[i], hits[i]);
        return 0;
    }
    return 1;
}

static void print_stats(const Config *cfg, const Stats *st, size_t hits_n) {
    double pairs_per_s = st->t_enumerate > 0.0 ? (double)st->pair_range_count / st->t_enumerate : 0.0;
    double retained_ratio = st->pair_range_count ? (double)st->pair_retained_count / (double)st->pair_range_count : 0.0;
    fprintf(stderr, "\n[%s] run summary\n", PROGRAM_VERSION);
    fprintf(stderr, "  p-range:        [%" PRIu64 ", %" PRIu64 "]\n", cfg->low, cfg->high);
    fprintf(stderr, "  threads:        %d\n", cfg->threads);
    fprintf(stderr, "  mod sieve:      %s\n", cfg->use_mod_sieve ? "on" : "off");
    fprintf(stderr, "  pairs in range: %" PRIu64 "\n", st->pair_range_count);
    fprintf(stderr, "  retained:       %" PRIu64 " (%.3f)\n", st->pair_retained_count, retained_ratio);
    fprintf(stderr, "  retained array: %zu values (%.3f MiB before sort scratch)\n", st->retained_values, (double)(st->retained_values * sizeof(uint64_t)) / 1048576.0);
    fprintf(stderr, "  RAM guard:      %.2f GiB%s\n", cfg->max_ram_gib, cfg->max_ram_gib > 0.0 ? "" : " (disabled)");
    fprintf(stderr, "  progress pairs: %" PRIu64 "\n", st->progress_total_pairs);
    if (cfg->checkpoint_path) fprintf(stderr, "  checkpoint:     %s (next_b=%" PRIu64 ")\n", cfg->checkpoint_path, st->next_b);
    fprintf(stderr, "  hits:           %zu\n", hits_n);
    fprintf(stderr, "  timing: enum %.3fs, merge %.3fs, checkpoint %.3fs, sort %.3fs, scan %.3fs, total %.3fs\n",
            st->t_enumerate, st->t_merge, st->t_checkpoint, st->t_sort, st->t_scan, st->t_total);
    fprintf(stderr, "  enum speed:     %.3e pair-values/s in segment range\n", pairs_per_s);
    if (st->stopped_early) fprintf(stderr, "  stopped early after checkpoint; resume with --resume %s\n", cfg->checkpoint_path ? cfg->checkpoint_path : "<checkpoint>");
    if (cfg->target_minutes > 0.0 && st->t_total > 60.0 * cfg->target_minutes) fprintf(stderr, "  warning: elapsed time exceeded target %.2f minutes; use narrower p-segments.\n", cfg->target_minutes);
}

int main(int argc, char **argv) {
    Config cfg; parse_args(argc, argv, &cfg); omp_set_num_threads(cfg.threads);
    if (!cfg.bench_only) preflight_output_path(cfg.out_path);
    if (!cfg.quiet) {
        fprintf(stderr, "[%s] low=%" PRIu64 " high=%" PRIu64 " threads=%d\n", PROGRAM_VERSION, cfg.low, cfg.high, cfg.threads);
        fprintf(stderr, "[%s] segmenting is controlled by --low and --high; --max-ram-gib protects long campaigns.\n", PROGRAM_VERSION);
    }
    ModTables mt; init_mod_tables(&mt);
    Stats st; size_t n_hits = 0; uint64_t *hits = run_segment(&cfg, &mt, &n_hits, &st);

    if (st.stopped_early) {
        print_stats(&cfg, &st, n_hits);
        free(hits);
        return EXIT_SUCCESS;
    }

    if (cfg.validate) {
        if (!validate_hits(hits, n_hits)) {
            if (!cfg.bench_only) write_hits(cfg.out_path, hits, n_hits);
            free(hits);
            if (!cfg.quiet) print_stats(&cfg, &st, n_hits);
            return EXIT_FAILURE;
        }
        if (!cfg.quiet) {
            fprintf(stderr,
                    "validation passed: all %zu known A122034 terms reproduced exactly.\n",
                    ARRAY_LEN(known_a122034));
        }
    }
    if (!cfg.bench_only) {
        write_hits(cfg.out_path, hits, n_hits);
    }
    if (!cfg.quiet) print_stats(&cfg, &st, n_hits);
    free(hits);
    return EXIT_SUCCESS;
}
