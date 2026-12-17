// brute_pairs.cpp -- independent brute-force lister of same-kernel same-parity pairs (the gate of subq_engine.cpp), c < 2^31: u, v packed in 31 bits, hash splitmix64((c<<42)|(u<<21)|v) when chi < 2^21, else splitmix64(splitmix64(c) ^ ((u<<32)|v)) (2026-12-14).
//
// For every c in [clo, chi] and every u in [0, c-1] it computes the squarefree kernel of
// c^2 - u^2 = (c-u)(c+u) as sqf(c-u) sqf(c+u) / gcd(sqf(c-u), sqf(c+u))^2 from a squarefree-part table,
// groups the u by kernel and lists every pair (u, v), v < u, u = v mod 2, in one group.
// It shares no code and no idea with subq_engine.cpp beyond the definition of the kernel.
//
// Usage: brute_pairs clo chi out_prefix listmax
// Writes <out>_summary.txt (c count hash) for every c and <out>_list.txt (c u v) for c <= listmax.
// Verification discipline: definition-level brute force, exact integers only.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
using namespace std;
typedef long long ll;
typedef unsigned long long ull;

static ull splitmix64(ull x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}
static ll gcdll(ll a, ll b) { while (b) { ll t = a % b; a = b; b = t; } return a; }

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: clo chi out_prefix listmax\n"); return 2; }
    ll clo = atoll(argv[1]), chi = atoll(argv[2]);
    string out = argv[3];
    ll listmax = atoll(argv[4]);
    if (!(clo >= 1 && chi >= clo && chi < (1LL << 31))) { fprintf(stderr, "bad window\n"); return 2; }
    auto t0 = chrono::steady_clock::now();
    ll M = 2 * chi;
    // squarefree part table by trial division with the primes up to sqrt(M), done multiplicatively
    vector<ll> sqf(M + 1, 1), rest(M + 1);
    for (ll i = 0; i <= M; i++) rest[i] = i;
    vector<char> comp(M + 1, 0);
    for (ll p = 2; p <= M; p++) {
        if (comp[p]) continue;
        for (ll q = p * p; q <= M; q += p) comp[q] = 1;
        for (ll x = p; x <= M; x += p) {
            int e = 0;
            while (rest[x] % p == 0) { rest[x] /= p; e++; }
            if (e & 1) sqf[x] *= p;
        }
    }
    FILE* fs = fopen((out + "_summary.txt").c_str(), "w");
    FILE* fl = fopen((out + "_list.txt").c_str(), "w");
    if (!fs || !fl) { fprintf(stderr, "cannot open outputs\n"); return 2; }
    ull total = 0;
    long double work_all = 0, work_done = 0;
    for (ll c = clo; c <= chi; c++) work_all += (long double)c;
    int lastpct = -1;
    vector<pair<ll, ll>> ku;
    vector<ull> P;
    for (ll c = clo; c <= chi; c++) {
        ku.clear();
        for (ll u = 0; u < c; u++) {
            ll A = c - u, B = c + u;
            ll ka = sqf[A], kb = sqf[B], g = gcdll(ka, kb);
            ku.push_back({(ka / g) * (kb / g), u});
        }
        sort(ku.begin(), ku.end());
        P.clear();
        size_t i = 0;
        while (i < ku.size()) {
            size_t k = i;
            while (k < ku.size() && ku[k].first == ku[i].first) k++;
            for (size_t x = i; x < k; x++)
                for (size_t y = x + 1; y < k; y++) {
                    ll u1 = ku[x].second, u2 = ku[y].second;
                    if (((u1 ^ u2) & 1) != 0) continue;
                    ll u = max(u1, u2), v = min(u1, u2);
                    P.push_back(((ull)u << 31) | (ull)v);
                }
            i = k;
        }
        sort(P.begin(), P.end());
        ull h = 0;
        for (ull x : P) {
            ull u = x >> 31, v = x & ((1ULL << 31) - 1);
            h += (chi < (1LL << 21)) ? splitmix64(((ull)c << 42) | (u << 21) | v) : splitmix64(splitmix64((ull)c) ^ ((u << 32) | v));
            if (c <= listmax) fprintf(fl, "%lld %llu %llu\n", c, u, v);
        }
        fprintf(fs, "%lld %zu %llu\n", c, P.size(), h);
        total += P.size();
        work_done += (long double)c;
        int pct = (int)(100 * work_done / work_all);
        if (pct != lastpct) {
            lastpct = pct;
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            printf("PROGRESS brute %d%% c=%lld pairs=%llu elapsed=%.1fs\n", pct, c, total, el);
            fflush(stdout);
        }
    }
    fclose(fs); fclose(fl);
    double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    printf("STATS brute_pairs=%llu time_total=%.2f\nDONE\n", total, el);
    return 0;
}
