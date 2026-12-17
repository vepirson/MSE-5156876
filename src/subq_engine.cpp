// subq_engine.cpp -- the sub-quadratic search engine (2026-12-14)
// for a^2+b^2+c^2 = d^2+e^2, a^4+b^4+c^4 = d^4+e^4 (MSE 5156876). It lists every same-kernel pair by the two-sided
// enumeration of proof/ENUMERATION.md, with the pruning rules p o d u c w k of proof/RULES.md always on, and:
//   exact bounds: the P4 bound of rule c (2 chi t^2 D0Q^2 - 1 over a b s^2 j Qd^2), the P5 bound and the h cut are
//      computed in EXACT multi-limb integers (struct Big, up to 640 bits, CHECK on a limb overflow), so they cannot wrap.
//      Every other 128-bit product of the per-conic setup, the per-class setup and the per-row bounds goes through
//      __builtin_mul_overflow / __builtin_add_overflow with a CHECK (exit 3): an overflow is CAUGHT, never silent.
//      The per-candidate products are unchecked, with these bounds (C3: n' <= npmax <= isqrt(R), C2': a2 m' < b2 n'):
//        a b2 n'^2 <= a b2 R <= 2 chi e t^2 / j <= 2 chi t^2 < 2^72 ; a2 b m'^2 < a b2 n'^2 ;
//        2 a a2 m' n' = 2 t^2 m' n' <= 2 (t/s) (a b2 n'^2) <= 4 chi T^3 < 2^95 ;
//      F'' <= 2 e chi <= 2 T^2 chi < 2^62 (config CHECK) before the cast to 64 bits.
//   widths: c < 2^31 (so 2 x 10^9 is inside), u and v packed in 31 bits each, per-thread generation counters instead of K in
//      the stamp arrays (K0 may pass 2^32), arrays sized by the window [clo, chi], K factored by a segmented sieve per
//      unit (no table up to K0), the squarefree d by a bitset up to chi.
//   the cuts h and P5 of proof/RULES.md always on.
//   threads (std::thread): side 1 split by units of K (each thread owns stamp arrays of the window width), side 2 split
//      by t (one t per unit, largest first), per-thread counters, stores and HIT buffers, no shared mutable state but
//      the unit counters, the progress mutex and the output mutex.
//   the SOLUTION TEST of quadratic_engine.cpp on every emitted pair: (c^2-u^2)(c^2-v^2) = r^2 (CHECKed: every
//      emitted pair IS a same-kernel pair), d^2 = (s1 - r)/2, e^2 = (s1 + r)/2, s1 = c^2 + (u^2+v^2)/2, same HIT line
//      "HIT a b c d e" with a = (u-v)/2, b = (u+v)/2.
//   progress lines (about 1 percent per phase: position, pairs, hits, rate, ETA) and a DONE line with the counts.
//
// usage: subq_engine clo chi K0 threads mode out_prefix listmax sides tlo thi arm
//   window [clo, chi] (inclusive), K0 the side threshold (side 1 lists kernels K < K0, side 2 the pairs with k' >= K0,
//   T = isqrt(chi^2 / K0)), mode = gate (store the pair set per c, write <out>_summary.txt "c count hash" and
//   <out>_list.txt for c <= listmax) | count (production: no store), sides = 12 | 1 | 2, side-2 t range [tlo, thi]
//   (0 0 = [2, T]), arm = none | red_tight (side-1 chain flush drops the last element) | red_e (side-2 e range off by
//   one) | red_drop (side-1 unit 1 dropped) | red_f1 (the old 128-bit P4 products, overflow-checked: must fire in the
//   overflow region) | red_pack21 (the old 21-bit packing in the gate store) | dump_bounds (threads 1: writes the
//   P4, P5, h values to <out>_bounds.txt for an exact recheck).
// Pair hash (order free, summed mod 2^64): splitmix64((c<<42)|(u<<21)|v) when chi < 2^21 (as brute_pairs.cpp),
//   else splitmix64(splitmix64(c) ^ ((u<<32)|v)) (as brute_pairs.cpp).
// Verification discipline: exact enumeration, the pair SET must equal the brute-force set (scripts/gate.py), asserts
// on the conic equation of every side-2 point and on the square product of every emitted pair, floating point never
// decides membership (it only picks bases and estimates that are corrected exactly). This engine is a FILTER for the
// solutions: every HIT is re-verified exactly in Python by the campaign runner (scripts/campaign.py).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <thread>
#include <mutex>
#include <atomic>
#include <unistd.h>
using namespace std;
typedef long long ll;
typedef unsigned long long ull;
typedef __int128 L;
typedef unsigned __int128 UL;

#define CHECK(cond, msg) do { if (!(cond)) { fprintf(stderr, "ASSERTION FAILED: %s (line %d)\n", msg, __LINE__); fflush(stderr); fflush(stdout); _exit(3); } } while (0)

static inline L mulc_(L a, L b, int line) {
    L r;
    if (__builtin_mul_overflow(a, b, &r)) { fprintf(stderr, "ASSERTION FAILED: 128-bit product overflow (line %d)\n", line); fflush(stderr); fflush(stdout); _exit(3); }
    return r;
}
static inline L addc_(L a, L b, int line) {
    L r;
    if (__builtin_add_overflow(a, b, &r)) { fprintf(stderr, "ASSERTION FAILED: 128-bit sum overflow (line %d)\n", line); fflush(stderr); fflush(stdout); _exit(3); }
    return r;
}
static inline L subc_(L a, L b, int line) {
    L r;
    if (__builtin_sub_overflow(a, b, &r)) { fprintf(stderr, "ASSERTION FAILED: 128-bit difference overflow (line %d)\n", line); fflush(stderr); fflush(stdout); _exit(3); }
    return r;
}
#define MC(a, b) mulc_((L)(a), (L)(b), __LINE__)
#define AC(a, b) addc_((L)(a), (L)(b), __LINE__)
#define SC(a, b) subc_((L)(a), (L)(b), __LINE__)

// ---------------- exact multi-limb nonnegative integers ----------------
struct Big { ull w[10]; int n; };
static inline void big_norm(Big& x) { while (x.n > 0 && x.w[x.n - 1] == 0) x.n--; }
static inline Big big_from(L v) {
    CHECK(v >= 0, "Big from a negative value");
    Big b; b.w[0] = (ull)v; b.w[1] = (ull)((UL)v >> 64); b.n = 2; big_norm(b); return b;
}
static inline void big_mul64(Big& x, ull m) {
    UL carry = 0;
    for (int i = 0; i < x.n; i++) { UL p = (UL)x.w[i] * m + carry; x.w[i] = (ull)p; carry = p >> 64; }
    if (carry) { CHECK(x.n < 10, "Big limb overflow"); x.w[x.n++] = (ull)carry; }
    big_norm(x);
}
static inline void big_add_shift1(Big& x, const Big& y) {  // x += y * 2^64
    int n = max(x.n, y.n + 1);
    CHECK(n <= 9, "Big limb overflow (add)");
    for (int i = x.n; i < n + 1; i++) x.w[i] = 0;
    UL carry = 0;
    for (int i = 1; i <= n; i++) {
        UL s = (UL)x.w[i] + (i - 1 < y.n ? y.w[i - 1] : 0) + carry;
        x.w[i] = (ull)s; carry = s >> 64;
    }
    x.n = n + 1; big_norm(x);
}
static inline void big_mulpos(Big& x, L m) {
    CHECK(m >= 0, "Big times a negative value");
    ull lo = (ull)m, hi = (ull)((UL)m >> 64);
    if (hi == 0) { big_mul64(x, lo); return; }
    Big y = x; big_mul64(x, lo); big_mul64(y, hi); big_add_shift1(x, y);
}
static inline int big_cmp(const Big& a, const Big& b) {
    if (a.n != b.n) return a.n < b.n ? -1 : 1;
    for (int i = a.n - 1; i >= 0; i--) if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
    return 0;
}
static inline long double big_ld(const Big& a) {
    long double r = 0;
    for (int i = a.n - 1; i >= 0; i--) r = r * 18446744073709551616.0L + (long double)a.w[i];
    return r;
}
// largest e in [0, cap] with e*Y < X (strict) or e*Y <= X (not strict); returns cap when cap < 1. X > 0, Y > 0.
static L cap_lin(L cap, const Big& X, const Big& Y, bool strict) {
    if (cap < 1) return cap;
    auto ok = [&](L e) { Big z = Y; big_mulpos(z, e); int c = big_cmp(z, X); return strict ? c < 0 : c <= 0; };
    if (ok(cap)) return cap;
    long double q = big_ld(X) / big_ld(Y);
    L est = (q < (long double)cap) ? (L)floorl(q) : cap - 1;
    if (est < 0) est = 0;
    if (est >= cap) est = cap - 1;
    int steps = 0;
    while (est > 0 && !ok(est)) { est--; CHECK(++steps < 100000, "cap_lin estimate"); }
    while (est + 1 < cap && ok(est + 1)) { est++; CHECK(++steps < 100000, "cap_lin estimate"); }
    return est;
}
// largest n in [0, cap] with n^2 * Y <= X; returns cap when cap < 1. X >= 0, Y > 0.
static L cap_sq(L cap, const Big& X, const Big& Y) {
    if (cap < 1) return cap;
    auto ok = [&](L n) { Big z = Y; big_mulpos(z, n); big_mulpos(z, n); return big_cmp(z, X) <= 0; };
    if (ok(cap)) return cap;
    long double q = sqrtl(big_ld(X) / big_ld(Y));
    L est = (q < (long double)cap) ? (L)floorl(q) : cap - 1;
    if (est < 0) est = 0;
    if (est >= cap) est = cap - 1;
    int steps = 0;
    while (est > 0 && !ok(est)) { est--; CHECK(++steps < 100000, "cap_sq estimate"); }
    while (est + 1 < cap && ok(est + 1)) { est++; CHECK(++steps < 100000, "cap_sq estimate"); }
    return est;
}
static string Lstr(L x) {
    if (x == 0) return "0";
    bool neg = x < 0; UL y = neg ? (UL)(-x) : (UL)x; string s;
    while (y) { s.push_back('0' + (int)(y % 10)); y /= 10; }
    if (neg) s.push_back('-');
    reverse(s.begin(), s.end()); return s;
}

static inline ull gcdu(ull a, ull b) {
    if (a == 0) return b; if (b == 0) return a;
    int sh = __builtin_ctzll(a | b);
    a >>= __builtin_ctzll(a);
    do { b >>= __builtin_ctzll(b); if (a > b) { ull t = a; a = b; b = t; } b -= a; } while (b);
    return a << sh;
}
static inline ll isqrt64(ll x) {
    if (x <= 0) return 0;
    ll r = (ll)sqrt((double)x);
    while (r * r > x) r--;
    while ((r + 1) * (r + 1) <= x) r++;
    return r;
}
static inline L absL(L a) { return a < 0 ? -a : a; }
static inline L floordivL(L a, L b) {
    long double qd = (long double)a / (long double)b;
    if (!(fabsl(qd) < 1e17L)) { L q = a / b; L rr = a % b; if (rr != 0 && ((rr < 0) != (b < 0))) q--; return q; }
    L r = (L)floorl(qd);
    if (b > 0) { while (r * b > a) r--; while ((r + 1) * b <= a) r++; }
    else { while (r * b < a) r--; while ((r + 1) * b >= a) r++; }
    return r;
}
static inline L ceildivL(L a, L b) { return -floordivL(-a, b); }
static inline ll floordiv64(ll a, ll b) { ll q = a / b; ll r = a % b; if (r != 0 && ((r < 0) != (b < 0))) q--; return q; }
static inline ll ceildiv64(ll a, ll b) { return -floordiv64(-a, b); }
static L isqrtL(L x) {
    if (x <= 0) return 0;
    L y = (L)sqrtl((long double)x);
    while (y > 0 && y * y > x) y--;
    while ((y + 1) * (y + 1) <= x) y++;
    return y;
}
static L ceilsqrtL(L x) { if (x <= 0) return 0; L y = isqrtL(x); if (y * y < x) y++; return y; }
static inline ull splitmix64(ull x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
static inline ull isqrt_u128(UL n) {
    long double f = sqrtl((long double)n);
    UL r = (UL)f;
    while (r * r > n) --r;
    while ((r + 1) * (r + 1) <= n) ++r;
    return (ull)r;
}
static bool qr64[64];
static inline bool is_square_ull(ull n, ull& root) {
    if (!qr64[n & 63]) return false;  // exact: n mod 64 is not a square residue
    ull r = (ull)sqrtl((long double)n);
    while (r * r > n) --r;
    while ((r + 1) * (r + 1) <= n) ++r;
    root = r;
    return r * r == n;
}

// ---------------- globals (read-only after setup) ----------------
static ll clo, chi, K0, Tg, W;
static int nthreads;
static bool gate_mode, small_hash;
static string arm, out_prefix;
static vector<int> spf;           // smallest prime factor up to 2T + 2 (side 2)
static vector<ll> primes;         // primes up to max(isqrt(K0), 2T + 2) + 1
static vector<ull> sqbits;        // bit d set iff d squarefree, d <= chi
static auto t_start = chrono::steady_clock::now();
static double elapsed() { return chrono::duration<double>(chrono::steady_clock::now() - t_start).count(); }
static mutex out_mtx, prog_mtx;
static atomic<ull> g_pairs(0), g_hits(0);
static FILE* fdump = nullptr;
static ull dump_lines = 0;

static inline ull pairhash(ll c, ll u, ll v) {
    if (small_hash) return splitmix64(((ull)c << 42) | ((ull)u << 21) | (ull)v);
    return splitmix64(splitmix64((ull)c) ^ (((ull)u << 32) | (ull)v));
}

struct Stats {
    ull s1_K = 0, s1_draw = 0, s1_tuples = 0, s1_rows = 0, s1_iter = 0, s1_reps = 0, s1_dedup = 0, e1 = 0, e2 = 0;
    ull s2_conics = 0, s2_ab = 0, s2_classes = 0, s2_rows = 0, s2_cands = 0, s2_prim = 0, s2_points = 0, s2_kfiltered = 0;
    ull s2_p5cut = 0, s2_hcut = 0, hits = 0, hashsum = 0;
    void add(const Stats& o) {
        s1_K += o.s1_K; s1_draw += o.s1_draw; s1_tuples += o.s1_tuples; s1_rows += o.s1_rows; s1_iter += o.s1_iter;
        s1_reps += o.s1_reps; s1_dedup += o.s1_dedup; e1 += o.e1; e2 += o.e2; s2_conics += o.s2_conics; s2_ab += o.s2_ab;
        s2_classes += o.s2_classes; s2_rows += o.s2_rows; s2_cands += o.s2_cands; s2_prim += o.s2_prim;
        s2_points += o.s2_points; s2_kfiltered += o.s2_kfiltered; s2_p5cut += o.s2_p5cut; s2_hcut += o.s2_hcut;
        hits += o.hits; hashsum += o.hashsum;
    }
};

struct Ent { uint32_t u, x; int32_t next; };
struct Thr {
    int id = 0;
    Stats st;
    vector<vector<ull>> store;     // gate mode: per c packed (u << 31) | v
    // side 1
    vector<uint32_t> gen; vector<int32_t> headI; vector<Ent> ents; vector<int32_t> multi;
    vector<pair<ll, ll>> chain; vector<ll> divs; uint32_t g = 0;
    // side 2
    vector<ll> Dt2, Ds2, Dj;
    ll s = 0, t = 0, j = 0, Qd = 0, P = 0;
    L D0Q = 0, Rn = 0, Rd = 0, B5 = 0;
    bool useL = false;
    Big H0;                        // 2 chi Rd^2 (h cut, per conic)
};

static inline void solution_test(Thr& th, ll c, ll u, ll v) {
    const ull c2 = (ull)c * (ull)c;
    const ull Pu = c2 - (ull)u * (ull)u, Pv = c2 - (ull)v * (ull)v;
    const UL prod = (UL)Pu * Pv;
    const ull r = isqrt_u128(prod);
    CHECK((UL)r * r == prod, "emitted pair is not a same-kernel pair");
    const ull s1 = c2 + ((ull)u * (ull)u + (ull)v * (ull)v) / 2;
    if ((s1 - r) & 1ULL) return;
    ull d, e;
    if (!is_square_ull((s1 - r) / 2, d)) return;
    if (!is_square_ull((s1 + r) / 2, e)) return;
    th.st.hits++;
    lock_guard<mutex> lk(out_mtx);
    printf("HIT %llu %llu %lld %llu %llu\n", (ull)(u - v) / 2, (ull)(u + v) / 2, c, d, e);
    fflush(stdout);
}

static inline void emit(Thr& th, ll c, ll u, ll v, int side) {
    if (side == 1) th.st.e1++; else th.st.e2++;
    CHECK(0 <= v && v < u && u < c && c >= clo && c <= chi && ((u - v) & 1) == 0, "emit range");
    th.st.hashsum += pairhash(c, u, v);
    if (gate_mode) {
        ull pk = arm == "red_pack21" ? ((((ull)u & 0x1FFFFF) << 21) | ((ull)v & 0x1FFFFF)) : (((ull)u << 31) | (ull)v);
        th.store[c - clo].push_back(pk);
    }
    solution_test(th, c, u, v);
}

static inline int factor_into(ll x, ll* ps, int* es, int k) {
    while (x > 1) {
        ll p = spf[x]; int e = 0; while (x % p == 0) { x /= p; e++; }
        int i = 0; while (i < k && ps[i] != p) i++;
        if (i < k) es[i] += e; else { ps[k] = p; es[k] = e; k++; }
    }
    return k;
}
static inline void divisors_of(const ll* ps, const int* es, int k, int mult, vector<ll>& out) {
    out.clear(); out.push_back(1);
    for (int i = 0; i < k; i++) {
        size_t sz = out.size(); ll pk = 1;
        for (int r = 1; r <= es[i] * mult; r++) { pk *= ps[i]; for (size_t z = 0; z < sz; z++) out.push_back(out[z] * pk); }
    }
}

// ---------------- side 1 ----------------
static inline void push_elem(Thr& th, ll c, ll u, ll x) {
    th.st.s1_reps++;
    ll idx = c - clo;
    if (th.gen[idx] != th.g) {
        th.gen[idx] = th.g; th.headI[idx] = (int32_t)th.ents.size(); th.ents.push_back({(uint32_t)u, (uint32_t)x, -1});
    } else {
        int32_t h = th.headI[idx];
        bool was_single = (th.ents[h].next == -1);
        th.ents.push_back({(uint32_t)u, (uint32_t)x, h});
        th.headI[idx] = (int32_t)th.ents.size() - 1;
        if (was_single) th.multi.push_back((int32_t)idx);
    }
}

static void side1_K(Thr& th, ll K, const ll* ps, int k) {
    th.st.s1_K++;
    vector<ll>& divs = th.divs;
    divs.clear(); divs.push_back(1);
    for (int i = 0; i < k; i++) { size_t sz = divs.size(); for (size_t z = 0; z < sz; z++) divs.push_back(divs[z] * ps[i]); }
    th.g++; CHECK(th.g != 0, "generation counter wrapped");
    th.ents.clear(); th.multi.clear();
    for (ll k1 : divs) {
        ll k2 = K / k1;
        ll qn = (k1 + k2 - 1) / k2;
        ll n0 = isqrt64(qn); if (n0 * n0 < qn) n0++;
        ll minS = k1 + k2 * n0 * n0;
        ll dmax = (2 * chi) / minS;
        bool orientB = 2 * k1 > k2;
        ll nwords = dmax / 64 + 1;
        for (ll wi = 0; wi < nwords; wi++) {
            ull wbits = sqbits[wi];
            while (wbits) {
                int bpos = __builtin_ctzll(wbits); wbits &= wbits - 1;
                ll d = wi * 64 + bpos;
                if (d > dmax) break;
                th.st.s1_draw++;
                bool ok = true; for (int i = 0; i < k; i++) if (d % ps[i] == 0) { ok = false; break; }
                if (!ok) continue;
                th.st.s1_tuples++;
                ll X = (2 * chi) / d;
                ll lo2 = 2 * clo;  // need d (k1 m^2 + k2 n^2) >= 2 clo
                int pc = 0;
                if (d & 1) { if ((k1 & 1) && (k2 & 1)) pc = 1; else if (!(k1 & 1)) pc = 2; else pc = 3; }
                ll dk1 = d * k1, dk2 = d * k2;
                if (!orientB) {
                    // window trim: a row n with d k2 n^2 < clo is empty, since m <= mcap gives
                    // k1 m^2 <= k2 n^2 and so c = d (k1 m^2 + k2 n^2) / 2 <= d k2 n^2 < clo.
                    ll nstart = n0, nstep = 1;
                    if (clo > 1) { ll q = ceildiv64(clo, dk2); ll r = isqrt64(q); if (r * r < q) r++; if (r > nstart) nstart = r; }
                    if (pc == 2) { nstep = 2; if (nstart & 1) nstart++; }
                    for (ll n = nstart; k1 + k2 * n * n <= X; n += nstep) {
                        th.st.s1_rows++;
                        ll k2n2 = k2 * n * n;
                        ll mmax = isqrt64((X - k2n2) / k1);
                        ll mcap = isqrt64(k2n2 / k1);
                        if (mcap < mmax) mmax = mcap;
                        ll mmin = 1;
                        ll Bv = dk2 * n * n;  // c + u
                        if (lo2 > Bv) { ll need = ceildiv64(lo2 - Bv, dk1); ll r = isqrt64(need); if (r * r < need) r++; if (r > mmin) mmin = r; }
                        ll mstep = 1;
                        if (pc == 1) { mstep = 2; if ((mmin ^ n) & 1) mmin++; }
                        else if (pc == 3) { mstep = 2; if (mmin & 1) mmin++; }
                        if (mmin > mmax) continue;
                        ll dn = d * n;
                        ll Av = dk1 * mmin * mmin, dA = dk1 * (2 * mmin * mstep + mstep * mstep), ddA = 2 * dk1 * mstep * mstep;
                        for (ll m = mmin; m <= mmax; m += mstep) {
                            th.st.s1_iter++;
                            ll c = (Av + Bv) >> 1, u = (Bv - Av) >> 1;
                            push_elem(th, c, u, dn * m);
                            Av += dA; dA += ddA;
                        }
                    }
                } else {
                    ll mstart = 1, mstep = 1;
                    if (pc == 3) { mstep = 2; mstart = 2; }
                    for (ll m = mstart;; m += mstep) {
                        ll k1m2 = k1 * m * m;
                        ll qq = (k1m2 + k2 - 1) / k2;
                        ll nmin = isqrt64(qq); if (nmin * nmin < qq) nmin++;
                        if (k1m2 + k2 * nmin * nmin > X) break;
                        th.st.s1_rows++;
                        ll nmax = isqrt64((X - k1m2) / k2);
                        ll Av = dk1 * m * m;  // c - u
                        if (lo2 > Av) { ll need = ceildiv64(lo2 - Av, dk2); ll r = isqrt64(need); if (r * r < need) r++; if (r > nmin) nmin = r; }
                        ll nstep = 1;
                        if (pc == 1) { nstep = 2; if ((nmin ^ m) & 1) nmin++; }
                        else if (pc == 2) { nstep = 2; if (nmin & 1) nmin++; }
                        if (nmin > nmax) continue;
                        ll dm = d * m;
                        ll Bv = dk2 * nmin * nmin, dB = dk2 * (2 * nmin * nstep + nstep * nstep), ddB = 2 * dk2 * nstep * nstep;
                        for (ll n = nmin; n <= nmax; n += nstep) {
                            th.st.s1_iter++;
                            ll c = (Av + Bv) >> 1, u = (Bv - Av) >> 1;
                            push_elem(th, c, u, dm * n);
                            Bv += dB; dB += ddB;
                        }
                    }
                }
            }
            if (wi * 64 > dmax) break;
        }
    }
    CHECK(th.ents.size() < (size_t)0x7FFFFFF0, "side-1 element count passes 2^31");
    for (int32_t idx : th.multi) {
        th.chain.clear();
        for (int32_t h = th.headI[idx]; h != -1; h = th.ents[h].next) th.chain.push_back({(ll)th.ents[h].u, (ll)th.ents[h].x});
        size_t L0 = th.chain.size();
        if (arm == "red_tight") L0--;
        ll c = clo + idx;
        for (size_t i = 0; i < L0; i++)
            for (size_t z = i + 1; z < L0; z++) {
                ll x = th.chain[i].first, y = th.chain[z].first;
                if ((x - y) & 1) continue;
                ll x1, x2;
                if (x > y) { x1 = th.chain[i].second; x2 = th.chain[z].second; } else { x1 = th.chain[z].second; x2 = th.chain[i].second; }
                ll w = (ll)gcdu((ull)x1, (ull)x2), t = x2 / w;
                if (t <= Tg && (L)K * w * w >= (L)K0) { th.st.s1_dedup++; continue; }
                if (x > y) emit(th, c, x, y, 1); else emit(th, c, y, x, 1);
            }
    }
}

// units of K: [kb[i], kb[i+1])
static vector<ll> kb;
static vector<double> kw;
static atomic<ll> next_unit1(0);
static double s1_wtot = 0, s1_wdone = 0; static ll s1_udone = 0; static int s1_lastpct = -1;
static double s2_wtot = 0, s2_wdone = 0; static ll s2_udone = 0; static int s2_lastpct = -1;
static double phase_t0 = 0;

static void progress(int side, double w, ull dpairs, ull dhits, ll nunits) {
    g_pairs += dpairs; g_hits += dhits;
    lock_guard<mutex> lk(prog_mtx);
    double& wdone = side == 1 ? s1_wdone : s2_wdone;
    double wtot = side == 1 ? s1_wtot : s2_wtot;
    ll& udone = side == 1 ? s1_udone : s2_udone;
    int& lastpct = side == 1 ? s1_lastpct : s2_lastpct;
    wdone += w; udone++;
    int pct = (int)(100.0 * wdone / wtot + 1e-9);
    if (pct > 100) pct = 100;
    if (pct != lastpct) {
        lastpct = pct;
        double el = elapsed(), pel = el - phase_t0, f = wdone / wtot;
        double eta = f > 0 ? pel * (1 - f) / f : 0;
        lock_guard<mutex> lk2(out_mtx);
        printf("PROGRESS side%d %d%% units %lld/%lld pairs=%llu hits=%llu rate=%.4g pairs/s phase_elapsed=%.1fs eta=%.1fs elapsed=%.1fs\n",
               side, pct, udone, nunits, (ull)g_pairs, (ull)g_hits, pel > 0 ? (double)g_pairs / el : 0.0, pel, eta, el);
        fflush(stdout);
    }
}

static void side1_worker(Thr& th) {
    th.gen.assign(W, 0); th.headI.assign(W, -1);
    ll nunits = (ll)kb.size() - 1;
    const ll USZ = 1 << 14;
    vector<ll> rem(USZ); vector<char> sqf(USZ); vector<ll> pl(USZ * 16); vector<int> pc(USZ);
    for (;;) {
        ll ui = next_unit1.fetch_add(1);
        if (ui >= nunits) break;
        ull p0 = th.st.e1, h0 = th.st.hits;
        if (!(arm == "red_drop" && ui == 1)) {
            ll A = kb[ui], B = kb[ui + 1], len = B - A;
            CHECK(len >= 1 && len <= USZ, "unit length");
            for (ll i = 0; i < len; i++) { rem[i] = A + i; sqf[i] = 1; pc[i] = 0; }
            for (ll p : primes) {
                if (p * p > B - 1) break;
                ll st0 = ((A + p - 1) / p) * p;
                for (ll x = st0; x < B; x += p) { ll i = x - A; if (pc[i] < 15) pl[i * 16 + pc[i]++] = p; else sqf[i] = 0; rem[i] /= p; }
                ll pp = p * p, st1 = ((A + pp - 1) / pp) * pp;
                for (ll x = st1; x < B; x += pp) sqf[x - A] = 0;
            }
            for (ll i = 0; i < len; i++) {
                if (!sqf[i]) continue;
                ll K = A + i;
                int k = pc[i];
                if (rem[i] > 1) { CHECK(k < 16, "prime slots"); pl[i * 16 + k++] = rem[i]; }
                side1_K(th, K, &pl[i * 16], k);
            }
        }
        progress(1, kw[ui], th.st.e1 - p0, th.st.hits - h0, nunits);
    }
    vector<uint32_t>().swap(th.gen); vector<int32_t>().swap(th.headI); vector<Ent>().swap(th.ents);
}

// ---------------- side 2 ----------------
struct V2 { ll m, n; };
static inline L crossL(V2 a, V2 b) { return MC(a.m, b.n) - MC(a.n, b.m); }

static inline void krange(V2 vd, V2 vi, const L* vm, const L* vn, const L* vden, int nv, L& klo, L& khi) {
    L D = crossL(vd, vi);
    for (int r = 0; r < nv; r++) {
        L num = SC(MC(vd.m, vn[r]), MC(vd.n, vm[r]));
        L den = MC(vden[r], D);
        L f = floordivL(num, den), cc = ceildivL(num, den);
        if (r == 0) { klo = f; khi = cc; } else { if (f < klo) klo = f; if (cc > khi) khi = cc; }
    }
}

static void enumerate_class(Thr& th, ll a, ll a2, ll b, ll b2, ll e) {
    th.st.s2_classes++;
    ll t = th.t, j = th.j, s = th.s;
    L Qd = th.Qd, P = th.P, D0Q = th.D0Q;
    L R = floordivL(SC(MC(MC(MC(MC(2, chi), e), t), t), 1), MC(MC(a, b2), j));
    L npmaxL = isqrtL(R);
    if (th.useL) {
        // h cut: F'' <= 2 e chi and under L* F'' >= n'^2 a (s^2 Rd^2 - t^2 Rn^2) / (b Rd^2),
        // so n'^2 * a B5 <= 2 e chi b Rd^2 = H0 e b. Exact: largest n <= npmax with n^2 (a B5) <= H0 e b.
        Big X = th.H0; big_mul64(X, (ull)e); big_mul64(X, (ull)b);
        Big Y = big_from(th.B5); big_mul64(Y, (ull)a);
        L before = npmaxL;
        L npk = cap_sq(npmaxL, X, Y);
        if (npk < npmaxL) { npmaxL = npk; th.st.s2_hcut++; }
        if (fdump && dump_lines < 400000) { dump_lines++; fprintf(fdump, "H %lld %lld %lld %lld %lld %s %s\n", t, s, a, b, e, Lstr(before).c_str(), Lstr(npmaxL).c_str()); }
    }
    if (npmaxL < 1) return;
    if (MC(npmaxL, D0Q) < MC(MC(b, e), Qd)) return;
    CHECK(npmaxL < ((L)1 << 62), "npmax fits 64 bits");
    ll npmax = (ll)npmaxL;
    ll kappa = 0;
    if (e > 1) {
        ll r0 = e, r1 = b % e, x0 = 0, x1 = 1;
        while (r1) { ll qq = r0 / r1, tmp = r0 - qq * r1; r0 = r1; r1 = tmp; tmp = x0 - qq * x1; x0 = x1; x1 = tmp; }
        ll inv = ((x0 % e) + e) % e;
        kappa = (ll)(((L)(a % e) * inv) % e);
    }
    V2 v1 = {kappa, 1}, v2 = {e, 0};
    for (int it = 0; it < 1000; it++) {
        L n1 = (L)v1.m * v1.m + (L)v1.n * v1.n, n2 = (L)v2.m * v2.m + (L)v2.n * v2.n;
        if (n1 > n2) { swap(v1, v2); swap(n1, n2); }
        L dd = (L)v1.m * v2.m + (L)v1.n * v2.n;
        L mu = floordivL(2 * dd + n1, 2 * n1);
        if (mu == 0) break;
        v2.m -= (ll)mu * v1.m; v2.n -= (ll)mu * v1.n;
    }
    L tQ = MC(t, Qd);
    L vm[4], vn[4], vden[4];
    int nv = 3, nc = 4;
    vm[0] = MC(MC(tQ - P, a), e); vn[0] = MC(MC(tQ, b), e); vden[0] = MC(t, D0Q);
    vm[1] = MC(MC(tQ - P, a), npmax); vn[1] = MC(MC(tQ, b), npmax); vden[1] = MC(tQ, b);
    vm[2] = SC(MC(b2, npmax), e); vn[2] = MC(a2, npmax); vden[2] = a2;
    L Cm[5] = {-MC(tQ, b), (L)a2, 0, -1, 0};
    L Cn[5] = {MC(tQ - P, a), -(L)b2, 1, 0, 0};
    L Rh[5] = {0, -(L)e, npmax, -1, 0};
    if (th.useL) {
        L s2 = (L)s * s, t2 = (L)t * t;
        L nxden = SC(MC(s2, th.Rd), MC(t2, th.Rn));
        L nxnum = MC(MC(e, th.Rd), b);
        if (nxnum < MC(npmaxL, nxden)) {
            vm[2] = MC(MC(th.Rn, a), e); vn[2] = MC(MC(e, th.Rd), b); vden[2] = nxden;
            vm[3] = MC(MC(th.Rn, a), npmax); vn[3] = MC(MC(th.Rd, b), npmax); vden[3] = MC(th.Rd, b);
            nv = 4;
            Cm[4] = MC(b, th.Rd); Cn[4] = -MC(a, th.Rn); Rh[4] = 0;
            nc = 5;
        }
    }
    {   // adapted reduction (floating point picks the basis only)
        long double V[3][2];
        int idx[3] = {0, 1, nv - 1};
        for (int r = 0; r < 3; r++) { V[r][0] = (long double)vm[idx[r]] / (long double)vden[idx[r]]; V[r][1] = (long double)vn[idx[r]] / (long double)vden[idx[r]]; }
        long double E1m = V[1][0] - V[0][0], E1n = V[1][1] - V[0][1], E2m = V[2][0] - V[0][0], E2n = V[2][1] - V[0][1];
        for (int it = 0; it < 200; it++) {
            long double a1 = v1.m * E1n - v1.n * E1m, a2_ = v1.m * E2n - v1.n * E2m;
            long double b1 = v2.m * E1n - v2.n * E1m, b2_ = v2.m * E2n - v2.n * E2m;
            long double q1 = a1 * a1 + a2_ * a2_, q2 = b1 * b1 + b2_ * b2_;
            if (q1 > q2) { swap(v1, v2); swap(q1, q2); swap(a1, b1); swap(a2_, b2_); }
            if (!(q1 > 0)) break;
            long double mu = roundl((a1 * b1 + a2_ * b2_) / q1);
            if (mu == 0 || !(fabsl(mu) < 1e12L)) break;
            ll mui = (ll)mu;
            CHECK(absL((L)mui * v1.m) < ((L)1 << 62) && absL((L)mui * v1.n) < ((L)1 << 62), "basis step fits 64 bits");
            v2.m -= mui * v1.m; v2.n -= mui * v1.n;
        }
        CHECK(absL(crossL(v1, v2)) == e, "basis covolume");
    }
    L klo1 = 0, khi1 = 0, klo2 = 0, khi2 = 0;
    krange(v1, v2, vm, vn, vden, nv, klo1, khi1);
    krange(v2, v1, vm, vn, vden, nv, klo2, khi2);
    V2 vd, vi; L klo, khi;
    if (khi1 - klo1 <= khi2 - klo2) { vd = v1; vi = v2; klo = klo1; khi = khi1; } else { vd = v2; vi = v1; klo = klo2; khi = khi2; }
    L alpha[5], gam[5];
    for (int r = 0; r < nc; r++) { alpha[r] = AC(MC(Cm[r], vd.m), MC(Cn[r], vd.n)); gam[r] = AC(MC(Cm[r], vi.m), MC(Cn[r], vi.n)); }
    const ll twoechi = 2 * e * chi;
    const L ab2 = (L)a * b2, a2b = (L)a2 * b, aa2x2 = (L)2 * a * a2;
    for (L k = klo; k <= khi; k++) {
        th.st.s2_rows++;
        bool have_lo = false, have_hi = false, empty = false;
        L ilo = 0, ihi = 0;
        for (int r = 0; r < nc; r++) {
            L beta = SC(Rh[r], MC(k, gam[r]));
            if (alpha[r] > 0) { L x = floordivL(beta, alpha[r]); if (!have_hi || x < ihi) { ihi = x; have_hi = true; } }
            else if (alpha[r] < 0) { L x = ceildivL(beta, alpha[r]); if (!have_lo || x > ilo) { ilo = x; have_lo = true; } }
            else if (beta < 0) { empty = true; break; }
        }
        if (empty || ilo > ihi) continue;
        CHECK(have_lo && have_hi, "row interval bounded");
        L mpL = AC(MC(ilo, vd.m), MC(k, vi.m)), npL = AC(MC(ilo, vd.n), MC(k, vi.n));
        L mpH = AC(MC(ihi, vd.m), MC(k, vi.m)), npH = AC(MC(ihi, vd.n), MC(k, vi.n));
        const L LIM = (L)1 << 62;
        CHECK(absL(mpL) < LIM && absL(npL) < LIM && absL(mpH) < LIM && absL(npH) < LIM, "row end points fit 64 bits");
        ll mp = (ll)mpL, np = (ll)npL;
        for (L i = ilo; i <= ihi; i++, mp += vd.m, np += vd.n) {
            th.st.s2_cands++;
            ll m = b * mp, n = a * np;
            if (((m | n) & 1) == 0) continue;
            if (m % 3 == 0 && n % 3 == 0) continue;
            L Fpp = ab2 * np * np - a2b * mp * mp;
            if (Fpp > (L)twoechi) continue;
            L Qpp = ab2 * np * np - aa2x2 * mp * np + a2b * mp * mp;
            if (Qpp > 0) continue;
            if (gcdu((ull)m, (ull)n) != 1) continue;
            if (gcdu((ull)a2, (ull)np) != 1) continue;
            if (gcdu((ull)b2, (ull)mp) != 1) continue;
            if ((ll)gcdu((ull)j, (ull)(n - m)) != e) continue;
            ll Epp = b2 * np - a2 * mp;
            CHECK(Fpp > 0 && Epp > 0, "F'' > 0 and E'' > 0 in the triangle");
            ll F64 = (ll)Fpp;
            ll hpp = (ll)gcdu((ull)F64, (ull)(2 * Epp));
            ll c0 = F64 / hpp;
            if (c0 > chi) continue;
            ll G = 2 * Epp / hpp;
            th.st.s2_prim++;
            ll lmin = (clo + c0 - 1) / c0; if (lmin < 1) lmin = 1;
            ll lmax = chi / c0;
            {
                L p0 = (L)G * m;
                L k1p = p0 * (2 * (L)c0 - p0) / ((L)s * s);
                L need = ceildivL((L)K0, k1p);
                L lk = ceilsqrtL(need);
                if (lk > lmin) lmin = (ll)lk;
            }
            for (ll lam = lmin; lam <= lmax; lam++) {
                th.st.s2_points++;
                ll c = lam * c0, p = lam * G * m, q = lam * G * n;
                ll u = c - p, v = c - q;
                if ((u - v) & 1) continue;
                L lhs = (L)t * t * ((L)c * c - (L)u * u), rhs = (L)s * s * ((L)c * c - (L)v * v);
                CHECK(lhs == rhs && 0 <= v && v < u, "side2 point on conic");
                L kp = (L)p * (2 * (L)c - p) / ((L)s * s);
                if (kp < K0) { th.st.s2_kfiltered++; continue; }
                emit(th, c, u, v, 2);
            }
        }
    }
}

static void side2_t(Thr& th, ll t) {
    ll pt[16], ps_[16], pj[16]; int et[16], es_[16], ej[16];
    int kt = factor_into(t, pt, et, 0);
    divisors_of(pt, et, kt, 2, th.Dt2);
    for (ll s = 1; s < t; s++) {
        if (gcdu((ull)s, (ull)t) != 1) continue;
        th.st.s2_conics++;
        int ks = factor_into(s, ps_, es_, 0);
        divisors_of(ps_, es_, ks, 2, th.Ds2);
        ll j = t * t - s * s;
        int kj = factor_into(t - s, pj, ej, 0);
        kj = factor_into(t + s, pj, ej, kj);
        divisors_of(pj, ej, kj, 1, th.Dj);
        sort(th.Dj.begin(), th.Dj.end());
        th.s = s; th.t = t; th.j = j;
        th.Qd = 4 * t;
        th.P = (ll)isqrtL(MC(j, (L)th.Qd * th.Qd)) + 1;
        th.D0Q = SC(MC(t, th.P), MC(j, th.Qd));
        CHECK(th.D0Q > 0, "D0Q > 0");
        L s2 = (L)s * s, t2 = (L)t * t;
        th.useL = false;
        {
            L A1 = isqrtL((L)chi * chi - s2 * K0);
            L B1 = isqrtL((L)chi * chi - t2 * K0) + 1;
            th.Rn = (L)chi - A1; th.Rd = (L)chi - B1;
            if (th.Rd > 0 && MC(th.Rn, t2) < MC(s2, th.Rd)) {
                th.useL = true;
                if (MC(MC(t, th.Qd) - th.P, th.Rd) > MC(MC(th.Rn, t), th.Qd)) continue;
                th.B5 = SC(MC(MC(s2, th.Rd), th.Rd), MC(MC(t2, th.Rn), th.Rn));
                CHECK(th.B5 > 0, "B5 = s^2 Rd^2 - t^2 Rn^2 > 0 under L*");
                th.H0 = big_from(MC(2, chi)); big_mulpos(th.H0, th.Rd); big_mulpos(th.H0, th.Rd);
            }
        }
        // P4 (rule c), exact: e * (a b s^2 j Qd^2) < 2 chi t^2 D0Q^2. Width without Big: D0Q <= 5 T^3, so
        // X <= 50 chi T^8 (passes 2^127 from about T = 6,100 at chi = 10^6, hence the exact Big arithmetic).
        Big X4 = big_from(MC(2, chi)); big_mul64(X4, (ull)t); big_mul64(X4, (ull)t); big_mulpos(X4, th.D0Q); big_mulpos(X4, th.D0Q);
        Big Y4b = big_from(s2); big_mul64(Y4b, (ull)j); big_mul64(Y4b, (ull)th.Qd); big_mul64(Y4b, (ull)th.Qd);
        // P5 (exact): e * (a b Qd^2 B5) <= 2 chi D0Q^2 Rd^2
        Big X5, Y5b;
        if (th.useL) {
            X5 = big_from(MC(2, chi)); big_mulpos(X5, th.D0Q); big_mulpos(X5, th.D0Q); big_mulpos(X5, th.Rd); big_mulpos(X5, th.Rd);
            Y5b = big_from(th.B5); big_mul64(Y5b, (ull)th.Qd); big_mul64(Y5b, (ull)th.Qd);
        }
        for (ll a : th.Dt2) {
            ll a2 = t * t / a;
            for (ll b : th.Ds2) {
                ll b2 = s * s / b;
                th.st.s2_ab++;
                L ehi0 = floordivL(MC(MC(MC(2, a), b), chi) - 1, s2);
                L ehi = ehi0;
                if (arm == "red_f1") {
                    // the old unguarded products, now overflow-checked: must fire in the overflow region
                    L c2D = MC(MC(MC(MC(2, chi), t2), th.D0Q), th.D0Q) - 1;
                    L div = MC(MC(MC(MC(a, b), s2), j), (L)th.Qd * th.Qd);
                    L e4 = floordivL(c2D, div);
                    if (e4 < ehi) ehi = e4;
                } else {
                    Big Y4 = Y4b; big_mul64(Y4, (ull)a); big_mul64(Y4, (ull)b);
                    ehi = cap_lin(ehi, X4, Y4, true);
                }
                L ehi4 = ehi;
                if (th.useL) {
                    Big Y5 = Y5b; big_mul64(Y5, (ull)a); big_mul64(Y5, (ull)b);
                    L e5 = cap_lin(ehi, X5, Y5, false);
                    if (e5 < ehi) { ehi = e5; th.st.s2_p5cut++; }
                }
                if (fdump && dump_lines < 400000) { dump_lines++; fprintf(fdump, "P %lld %lld %lld %lld %s %s %s %d\n", t, s, a, b, Lstr(ehi0).c_str(), Lstr(ehi4).c_str(), Lstr(ehi).c_str(), th.useL ? 1 : 0); }
                if (ehi < 1) continue;
                L elo1 = floordivL(MC(MC(s2, j), a), MC(MC(MC(2, b), t2), chi)) + 1;
                L elo2 = floordivL(MC(MC(j, t2), b), MC(MC(MC(2, a), s2), chi)) + 1;
                L elo = elo1 > elo2 ? elo1 : elo2;
                if (elo > ehi) continue;
                ll elo64 = elo > (L)j ? j + 1 : (ll)elo;
                if (arm == "red_e") elo64 += 1;
                auto itb = lower_bound(th.Dj.begin(), th.Dj.end(), elo64);
                for (; itb != th.Dj.end() && (L)*itb <= ehi; ++itb) enumerate_class(th, a, a2, b, b2, *itb);
            }
        }
    }
}

static atomic<ll> next_t(0);
static ll g_tlo = 2, g_thi = 0;
static void side2_worker(Thr& th) {
    ll nunits = g_thi - g_tlo + 1;
    for (;;) {
        ll ui = next_t.fetch_add(1);
        if (ui >= nunits) break;
        ll t = g_thi - ui;  // largest t first
        ull p0 = th.st.e2, h0 = th.st.hits;
        side2_t(th, t);
        progress(2, (double)t, th.st.e2 - p0, th.st.hits - h0, nunits);
    }
}

static long vm_hwm_kb() {
    FILE* f = fopen("/proc/self/status", "r"); if (!f) return -1;
    char line[256]; long v = -1;
    while (fgets(line, sizeof line, f)) if (!strncmp(line, "VmHWM:", 6)) { v = atol(line + 6); break; }
    fclose(f); return v;
}

int main(int argc, char** argv) {
    if (argc < 12) { fprintf(stderr, "usage: clo chi K0 threads mode out_prefix listmax sides tlo thi arm\n"); return 2; }
    char* endp;
    auto num = [&](const char* s) { ll v = strtoll(s, &endp, 10); if (*endp != 0) { fprintf(stderr, "bad integer %s\n", s); exit(2); } return v; };
    clo = num(argv[1]); chi = num(argv[2]); K0 = num(argv[3]); nthreads = (int)num(argv[4]);
    string mode = argv[5]; out_prefix = argv[6]; ll listmax = num(argv[7]); string sides = argv[8];
    ll tlo = num(argv[9]), thi = num(argv[10]); arm = argv[11];
    CHECK(mode == "gate" || mode == "count", "mode");
    CHECK(sides == "12" || sides == "1" || sides == "2", "sides");
    CHECK(arm == "none" || arm == "red_tight" || arm == "red_e" || arm == "red_drop" || arm == "red_f1" || arm == "red_pack21" || arm == "dump_bounds", "arm");
    gate_mode = mode == "gate";
    CHECK(clo >= 1 && chi >= clo && chi < (1LL << 31), "window: 1 <= clo <= chi < 2^31");
    CHECK(K0 >= 1 && K0 < (1LL << 62), "K0");
    CHECK(nthreads >= 1 && nthreads <= 256, "threads");
    small_hash = chi < (1LL << 21);
    W = chi - clo + 1;
    Tg = (ll)isqrtL(((L)chi * chi) / K0);
    CHECK(Tg < (1LL << 20), "T < 2^20");
    CHECK((L)2 * Tg * Tg * chi < ((L)1 << 62), "2 T^2 chi < 2^62 (F'' fits 64 bits)");
    g_tlo = max(2LL, tlo); g_thi = (thi == 0) ? Tg : min(thi, Tg);
    for (int i = 0; i < 64; i++) qr64[(i * i) & 63] = true;
    // primes up to PM, spf up to 2T + 2
    ll SM = 2 * Tg + 2;
    ll PM = max(SM, (ll)isqrtL(K0) + 2); PM = max(PM, (ll)isqrtL(chi) + 2);
    {
        vector<char> comp(PM + 1, 0);
        for (ll i = 2; i <= PM; i++) { if (comp[i]) continue; primes.push_back(i); for (ll q = i * i; q <= PM; q += i) comp[q] = 1; }
        spf.assign(SM + 1, 0);
        for (ll p : primes) { if (p > SM) break; for (ll q = p; q <= SM; q += p) if (!spf[q]) spf[q] = (int)p; }
    }
    // squarefree bitset up to chi
    sqbits.assign(chi / 64 + 2, ~0ULL);
    sqbits[0] &= ~1ULL;  // 0 is not used
    for (ll p : primes) {
        ll pp = p * p; if (pp > chi) break;
        for (ll q = pp; q <= chi; q += pp) sqbits[q >> 6] &= ~(1ULL << (q & 63));
    }
    for (ll q = chi + 1; q < (ll)sqbits.size() * 64; q++) sqbits[q >> 6] &= ~(1ULL << (q & 63));
    // side-1 units of K in [1, K0 - 1]: boundaries 1 + floor((K0-1)(i/U)^2), pieces of at most 2^14
    if (K0 > 1 && sides != "2") {
        ll Kmax = K0 - 1; const int U = 4096;
        vector<ll> bb;
        for (int i = 0; i <= U; i++) bb.push_back(1 + (ll)floorl((long double)Kmax * ((long double)i / U) * ((long double)i / U)));
        bb.back() = Kmax + 1;
        sort(bb.begin(), bb.end()); bb.erase(unique(bb.begin(), bb.end()), bb.end());
        kb.push_back(bb[0]);
        for (size_t i = 1; i < bb.size(); i++) { ll a = kb.back(); while (bb[i] - a > (1 << 14)) { a += (1 << 14); kb.push_back(a); } kb.push_back(bb[i]); }
        for (size_t i = 0; i + 1 < kb.size(); i++) { double w = 2.0 * (sqrt((double)kb[i + 1]) - sqrt((double)kb[i])); kw.push_back(w); s1_wtot += w; }
    }
    for (ll t = g_tlo; t <= g_thi; t++) s2_wtot += (double)t;
    if (arm == "dump_bounds") {
        CHECK(nthreads == 1, "dump_bounds needs threads 1");
        fdump = fopen((out_prefix + "_bounds.txt").c_str(), "w"); CHECK(fdump, "open bounds dump");
        fprintf(fdump, "# chi %lld K0 %lld\n", chi, K0);
    }
    printf("CONFIG subqbuild clo=%lld chi=%lld K0=%lld T=%lld threads=%d mode=%s sides=%s tlo=%lld thi=%lld arm=%s side1_units=%zu\n",
           clo, chi, K0, Tg, nthreads, mode.c_str(), sides.c_str(), g_tlo, g_thi, arm.c_str(), kb.empty() ? (size_t)0 : kb.size() - 1);
    fflush(stdout);
    vector<Thr> th(nthreads);
    for (int i = 0; i < nthreads; i++) { th[i].id = i; if (gate_mode) th[i].store.assign(W, vector<ull>()); }
    double t0 = elapsed(), t1 = t0, t2 = t0;
    if (sides != "2" && !kb.empty()) {
        phase_t0 = elapsed();
        vector<thread> pool;
        for (int i = 0; i < nthreads; i++) pool.emplace_back(side1_worker, ref(th[i]));
        for (auto& x : pool) x.join();
    }
    t1 = elapsed();
    if (sides != "1" && g_thi >= g_tlo) {
        phase_t0 = elapsed();
        vector<thread> pool;
        for (int i = 0; i < nthreads; i++) pool.emplace_back(side2_worker, ref(th[i]));
        for (auto& x : pool) x.join();
    }
    t2 = elapsed();
    if (fdump) fclose(fdump);
    Stats S; for (auto& x : th) S.add(x.st);
    ull distinct = 0, dup = 0, hsum_gate = 0;
    if (gate_mode) {
        FILE* fs = fopen((out_prefix + "_summary.txt").c_str(), "w");
        FILE* fl = fopen((out_prefix + "_list.txt").c_str(), "w");
        CHECK(fs && fl, "open outputs");
        vector<ull> Pv;
        for (ll c = clo; c <= chi; c++) {
            Pv.clear();
            for (auto& x : th) { auto& v = x.store[c - clo]; Pv.insert(Pv.end(), v.begin(), v.end()); vector<ull>().swap(v); }
            sort(Pv.begin(), Pv.end());
            size_t before = Pv.size();
            Pv.erase(unique(Pv.begin(), Pv.end()), Pv.end());
            dup += before - Pv.size(); distinct += Pv.size();
            ull h = 0;
            for (ull x : Pv) {
                ull u = x >> 31, v = x & ((1ULL << 31) - 1);
                h += pairhash(c, (ll)u, (ll)v);
                if (c <= listmax) fprintf(fl, "%lld %llu %llu\n", c, u, v);
            }
            hsum_gate += h;
            fprintf(fs, "%lld %zu %llu\n", c, Pv.size(), h);
        }
        fclose(fs); fclose(fl);
    }
    printf("STATS side1_K=%llu side1_draw=%llu side1_tuples=%llu side1_rows=%llu side1_iter=%llu side1_reps=%llu side1_pairs=%llu side1_dedup=%llu "
           "side2_conics=%llu side2_ab=%llu side2_classes=%llu side2_rows=%llu side2_cands=%llu side2_prim=%llu "
           "side2_points=%llu side2_kfiltered=%llu side2_p5cut=%llu side2_hcut=%llu side2_pairs=%llu duplicates=%llu "
           "time_side1=%.2f time_side2=%.2f time_total=%.2f vmhwm_kB=%ld\n",
           S.s1_K, S.s1_draw, S.s1_tuples, S.s1_rows, S.s1_iter, S.s1_reps, S.e1, S.s1_dedup, S.s2_conics, S.s2_ab, S.s2_classes,
           S.s2_rows, S.s2_cands, S.s2_prim, S.s2_points, S.s2_kfiltered, S.s2_p5cut, S.s2_hcut, S.e2, dup, t1 - t0, t2 - t1, elapsed(), vm_hwm_kb());
    string dist = gate_mode ? to_string(distinct) : string("na");
    printf("DONE subqbuild clo=%lld chi=%lld K0=%lld T=%lld sides=%s tlo=%lld thi=%lld threads=%d arm=%s pairs_side1=%llu pairs_side2=%llu "
           "emitted=%llu distinct=%s hits=%llu pairhash=%llu elapsed=%.1f\n",
           clo, chi, K0, Tg, sides.c_str(), g_tlo, g_thi, nthreads, arm.c_str(), S.e1, S.e2, S.e1 + S.e2, dist.c_str(), S.hits,
           S.hashsum, elapsed());
    fflush(stdout);
    return 0;
}
