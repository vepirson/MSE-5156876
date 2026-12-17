// quadratic_engine.cpp - EXHAUSTIVE search by size, cache-partitioned (2026-12-12), for
// a^k + b^k + c^k = d^k + e^k, k = 2 and 4 (MSE 5156876): every solution in positive integers with d != e and
// largest term c in (Nmin, N]. Quadratic in N: every (c, u) is visited, pairs are found through a
// fingerprint of the squarefree kernel:
//   u = a + b, v = b - a, 0 <= v < u < c (v = 0 is the case a = b, included). A pair (u, v) can give a solution only if (c-u)(c+u) and (c-v)(c+v) have the same
//   squarefree kernel. The kernel is replaced by a 64-bit fingerprint H[c-u] xor H[c+u] (H[n] = xor of one fixed
//   random word per prime dividing n to an odd power). Equal kernels ALWAYS give equal fingerprints, so no
//   solution can be lost. Every candidate pair is re-tested exactly (r^2 == product in 128 bits), so a fingerprint
//   collision costs time, never correctness.
// Cache layout (speed only): a duplicate filter of one bit table of 16c bits per c leaves the
// cache for c above about 10^6 (measured 20 ns per (c,u) at 10^5, 103 ns at 10^7). Here the u values of one c
// are first radix-partitioned by the top fingerprint bits into buckets of at most about 8192 entries (histogram
// pass, then a scatter pass through 64-byte write-combining buffers), and the duplicate filter and the sort run
// inside one bucket at a time, in cache.
// An entry is one 64-bit word: the top 38 fingerprint bits and u in the low 26 bits (so N < 2^26). Dropping the
// low fingerprint bits can only merge groups (more exact tests), never split one.
//
// Output (stdout): "HIT a b c d e" lines, "PROGRESS ..." lines (about 100), a final "DONE ..." line.
// This program is a FILTER: every HIT is re-verified exactly in Python (scripts/check_certificate.py).
//
// usage: quadratic_engine N threads [Nmin]
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <omp.h>

typedef long long ll;
typedef unsigned long long ull;
typedef unsigned __int128 u128;

static const int UBITS = 26;
static const ull UMASK = (1ULL << UBITS) - 1;

static inline ull mix(ull x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static inline ull isqrt_u128(u128 n) {
    long double f = sqrtl((long double)n);
    u128 r = (u128)f;
    while (r * r > n) --r;
    while ((r + 1) * (r + 1) <= n) ++r;
    return (ull)r;
}

static inline bool is_square_ull(ull n, ull& root) {
    ull r = (ull)sqrtl((long double)n);
    while (r * r > n) --r;
    while ((r + 1) * (r + 1) <= n) ++r;
    root = r;
    return r * r == n;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: %s N threads [Nmin]\n", argv[0]);
        return 2;
    }
    // strict parsing: "1e7" or an empty window must not end in a DONE line
    char* end1 = nullptr;
    char* end2 = nullptr;
    char* end3 = nullptr;
    const ll N = strtoll(argv[1], &end1, 10);
    const int threads = (int)strtol(argv[2], &end2, 10);
    const ll Nmin = argc > 3 ? strtoll(argv[3], &end3, 10) : 0;
    if (*end1 != 0 || *end2 != 0 || (end3 && *end3 != 0) || N < 1 || Nmin < 0 || Nmin >= N || threads < 1) {
        fprintf(stderr, "bad arguments: need integers with 0 <= Nmin < N and threads >= 1\n");
        return 2;
    }
    if (N >= (1LL << UBITS)) {
        fprintf(stderr, "N must be below 2^%d\n", UBITS);
        return 2;
    }
    omp_set_num_threads(threads);

    // fingerprint of the squarefree kernel of every integer up to 2N
    const size_t M = (size_t)(2 * N + 1);
    std::vector<ull> H(M + 1, 0);
    {
        std::vector<unsigned> rem(M + 1);
        for (size_t i = 0; i <= M; ++i) rem[i] = (unsigned)i;
        for (size_t p = 2; p * p <= M; ++p) {
            if (rem[p] != p) continue;
            const ull hp = mix(p);
            for (size_t q = p; q <= M; q += p) {
                int e = 0;
                while (rem[q] % p == 0) { rem[q] /= (unsigned)p; e ^= 1; }
                if (e) H[q] ^= hp;
            }
        }
        for (size_t i = 2; i <= M; ++i)
            if (rem[i] > 1) H[i] ^= mix(rem[i]);
    }
    const auto t0 = std::chrono::steady_clock::now();
    printf("START v3 N=%lld Nmin=%lld threads=%d (fingerprint table built)\n", N, Nmin, threads);
    fflush(stdout);

    const double total_work = ((double)N * N - (double)Nmin * Nmin) / 2.0;
    double done_work = 0;
    double next_report = 0.01;
    std::atomic<ull> tot_surv(0), tot_pairs(0), tot_exact(0), tot_hits(0);
    ll max_c_done = 0;

#pragma omp parallel
    {
        std::vector<ull> ent, seen, dup, sv, wc;
        std::vector<size_t> start, pos;
        std::vector<unsigned char> fill;
        const ull* Hp = H.data();
#pragma omp for schedule(dynamic, 4)
        for (ll c = Nmin + 1; c <= N; ++c) {
            const size_t n = (size_t)c;  // u = 0 .. c-1 (u = 0 is the case a = b, v = 0)
            if (n < 2) continue;
            int lgB = 0;
            while (((size_t)c >> lgB) > 8192) ++lgB;
            const size_t B = (size_t)1 << lgB;
            if (ent.size() < n + 8) ent.resize(n + 8);
            start.assign(B + 1, 0);
            // histogram of the bucket index (top lgB fingerprint bits)
            if (lgB == 0) {
                start[1] = n;
                for (ll u = 0; u < c; ++u) ent[u] = ((Hp[c - u] ^ Hp[c + u]) & ~UMASK) | (ull)u;
            } else {
                const int sh = 64 - lgB;
                for (ll u = 0; u < c; ++u) ++start[((Hp[c - u] ^ Hp[c + u]) >> sh) + 1];
                for (size_t b = 0; b < B; ++b) start[b + 1] += start[b];
                pos.assign(start.begin(), start.begin() + B);
                if (wc.size() < 8 * B) wc.resize(8 * B);
                fill.assign(B, 0);
                for (ll u = 0; u < c; ++u) {
                    const ull h = Hp[c - u] ^ Hp[c + u];
                    const size_t b = (size_t)(h >> sh);
                    ull* buf = &wc[8 * b];
                    unsigned k = fill[b];
                    buf[k++] = (h & ~UMASK) | (ull)u;
                    if (k == 8) {
                        memcpy(&ent[pos[b]], buf, 64);
                        pos[b] += 8;
                        k = 0;
                    }
                    fill[b] = (unsigned char)k;
                }
                for (size_t b = 0; b < B; ++b)
                    for (unsigned k = 0; k < fill[b]; ++k) ent[pos[b]++] = wc[8 * b + k];
            }
            ull pairs = 0, exact = 0, hits = 0, surv = 0;
            const ull c2 = (ull)c * c;
            for (size_t b = 0; b < B; ++b) {
                const size_t lo = start[b], hi = start[b + 1], nb = hi - lo;
                if (nb < 2) continue;
                size_t m = 64;
                while (m < 16 * nb) m <<= 1;
                const size_t words = m >> 6;
                const ull mask = (ull)m - 1;
                if (seen.size() < words) { seen.resize(words); dup.resize(words); }
                std::fill(seen.begin(), seen.begin() + words, 0ULL);
                std::fill(dup.begin(), dup.begin() + words, 0ULL);
                for (size_t i = lo; i < hi; ++i) {
                    const ull j = (ent[i] >> UBITS) & mask;
                    const ull bit = 1ULL << (j & 63);
                    dup[j >> 6] |= seen[j >> 6] & bit;
                    seen[j >> 6] |= bit;
                }
                sv.clear();
                for (size_t i = lo; i < hi; ++i) {
                    const ull j = (ent[i] >> UBITS) & mask;
                    if (dup[j >> 6] & (1ULL << (j & 63))) sv.push_back(ent[i]);
                }
                surv += sv.size();
                std::sort(sv.begin(), sv.end());
                size_t i = 0;
                while (i < sv.size()) {
                    size_t j = i + 1;
                    const ull key = sv[i] >> UBITS;
                    while (j < sv.size() && (sv[j] >> UBITS) == key) ++j;
                    for (size_t p = i; p < j; ++p) {
                        for (size_t q = p + 1; q < j; ++q) {
                            ull u = sv[p] & UMASK, v = sv[q] & UMASK;
                            if ((u ^ v) & 1ULL) continue;
                            if (u < v) std::swap(u, v);
                            ++pairs;
                            const ull Pu = c2 - u * u, Pv = c2 - v * v;
                            const u128 prod = (u128)Pu * Pv;
                            const ull r = isqrt_u128(prod);
                            if ((u128)r * r != prod) continue;  // fingerprint collision, kernels differ
                            ++exact;
                            const ull s1 = c2 + (u * u + v * v) / 2;
                            if ((s1 - r) & 1ULL) continue;
                            ull d, e;
                            if (!is_square_ull((s1 - r) / 2, d)) continue;
                            if (!is_square_ull((s1 + r) / 2, e)) continue;
                            ++hits;
#pragma omp critical(out)
                            {
                                printf("HIT %llu %llu %lld %llu %llu\n", (u - v) / 2, (u + v) / 2, c, d, e);
                                fflush(stdout);
                            }
                        }
                    }
                    i = j;
                }
            }
            tot_surv += surv;
            tot_pairs += pairs;
            tot_exact += exact;
            tot_hits += hits;
#pragma omp critical(out)
            {
                done_work += (double)c;
                if (c > max_c_done) max_c_done = c;
                if (done_work >= next_report * total_work) {
                    while (next_report * total_work <= done_work) next_report += 0.01;
                    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                    double frac = done_work / total_work;
                    printf("PROGRESS %.1f%% of the (c,u) space done, largest c finished %lld (not a resume point: smaller c may be unfinished, a window is resumed whole), elapsed %.1fs eta %.1fs "
                           "survivors %llu pairs_tested %llu same_kernel %llu hits_so_far %llu\n",
                           100.0 * frac, max_c_done, el, el * (1.0 - frac) / frac, (ull)tot_surv, (ull)tot_pairs,
                           (ull)tot_exact, (ull)tot_hits);
                    fflush(stdout);
                }
            }
        }
    }
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    printf("DONE v3 N=%lld Nmin=%lld survivors %llu pairs_tested %llu same_kernel %llu hits %llu elapsed %.1fs\n", N, Nmin,
           (ull)tot_surv, (ull)tot_pairs, (ull)tot_exact, (ull)tot_hits, el);
    return 0;
}
