/* Markov chain on valid no-go room assignments (unlabeled rooms of 4, swap moves).
 * Forbidden pairs are drawn exactly as in ../gruce/gruce.c (same seed -> same pairs).
 * 1) every chain looks for a valid start by annealing on E = number of forbidden pairs in rooms;
 * 2) uniform Metropolis chain on valid states: propose a random swap, accept iff still valid
 *    (symmetric proposal -> uniform stationary distribution on each connected cluster);
 * 3) records overlap with the start q0(t) (fraction of co-room pairs shared) at log-spaced times,
 *    and prints the final state of every chain for overlap/cluster analysis.
 * Usage: mcmc n k seed chains sweeps
 * Output:  H n k seed chains found acc_rate
 *          T t q0_mean          (one line per recorded time, t in sweeps)
 *          S chain g_0 ... g_{n-1}   (final room labels)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline double ur(void) { return (xr() >> 11) * (1.0 / 9007199254740992.0); }

int n, R, forb[64][64];
static int conf_in(const int *g, int s, int room, int except) { int c = 0;
    for (int j = 0; j < n; j++) if (j != s && j != except && g[j] == room && forb[s][j]) c++; return c; }
static int energy(const int *g) { int e = 0; for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) if (g[a] == g[b] && forb[a][b]) e++; return e; }
static double overlap(const int *g, const int *h) { int same = 0, tot = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) if (g[a] == g[b]) { tot++; if (h[a] == h[b]) same++; }
    return (double)same / tot; }

int main(int argc, char **argv) {
    n = atoi(argv[1]); int k = atoi(argv[2]); unsigned seed = atoi(argv[3]);
    int chains = atoi(argv[4]); long sweeps = atol(argv[5]); R = n / 4;
    int npairs = n * (n - 1) / 2, *pa = malloc(sizeof(int) * npairs * 2), t = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) { pa[2 * t] = a; pa[2 * t + 1] = b; t++; }
    srand(seed);                                   /* identical draw to gruce.c */
    for (int i = 0; i < k; i++) { int j = i + rand() % (npairs - i); int a = pa[2 * j], b = pa[2 * j + 1];
        pa[2 * j] = pa[2 * i]; pa[2 * j + 1] = pa[2 * i + 1]; pa[2 * i] = a; pa[2 * i + 1] = b; forb[a][b] = forb[b][a] = 1; }
    rs ^= (uint64_t)seed * 0x9E3779B97F4A7C15ULL + (uint64_t)k * 1315423911ULL; for (int i = 0; i < 20; i++) xr();

    int **g = malloc(sizeof(int*) * chains), **g0 = malloc(sizeof(int*) * chains), *ok = calloc(chains, sizeof(int));
    int found = 0;
    for (int c = 0; c < chains; c++) {
        g[c] = malloc(sizeof(int) * n); g0[c] = malloc(sizeof(int) * n);
        int *p = g[c]; for (int i = 0; i < n; i++) p[i] = i / 4;
        for (int i = n - 1; i > 0; i--) { int j = xr() % (i + 1); int tmp = p[i]; p[i] = p[j]; p[j] = tmp; }
        int E = energy(p);
        for (int restart = 0; restart < 6 && E > 0; restart++) {
            for (long it = 0; it < 60000L * n && E > 0; it++) {
                double beta = 0.3 + 6.0 * it / (60000.0 * n);
                int a = xr() % n, b = xr() % n; if (p[a] == p[b]) continue;
                int d = conf_in(p, a, p[b], b) + conf_in(p, b, p[a], a) - conf_in(p, a, p[a], -1) - conf_in(p, b, p[b], -1);
                if (d <= 0 || ur() < exp(-beta * d)) { int tmp = p[a]; p[a] = p[b]; p[b] = tmp; E += d; }
            }
            if (E > 0) { for (int i = n - 1; i > 0; i--) { int j = xr() % (i + 1); int tmp = p[i]; p[i] = p[j]; p[j] = tmp; } E = energy(p); }
        }
        ok[c] = (E == 0); found += ok[c]; memcpy(g0[c], p, sizeof(int) * n);
    }
    /* uniform chain on valid states */
    long acc = 0, prop = 0;
    long nextT = 1; double *qs = calloc(64, sizeof(double)); long *ts = calloc(64, sizeof(long)); int nt = 0;
    for (long s = 1; s <= sweeps; s++) {
        for (int c = 0; c < chains; c++) if (ok[c]) {
            int *p = g[c];
            for (int st = 0; st < n; st++) {
                int a = xr() % n, b = xr() % n; if (p[a] == p[b]) continue;
                prop++;
                if (conf_in(p, a, p[b], b) == 0 && conf_in(p, b, p[a], a) == 0) { int tmp = p[a]; p[a] = p[b]; p[b] = tmp; acc++; }
            }
        }
        if (s == nextT) { double q = 0; int m = 0;
            for (int c = 0; c < chains; c++) if (ok[c]) { q += overlap(g[c], g0[c]); m++; }
            ts[nt] = s; qs[nt++] = m ? q / m : -1; nextT = (long)ceil(nextT * 1.5); }
    }
    printf("H %d %d %u %d %d %.5f\n", n, k, seed, chains, found, prop ? (double)acc / prop : 0.0);
    for (int i = 0; i < nt; i++) printf("T %ld %.5f\n", ts[i], qs[i]);
    for (int c = 0; c < chains; c++) if (ok[c]) { printf("S %d", c); for (int i = 0; i < n; i++) printf(" %d", g[c][i]); printf("\n"); }
    return 0;
}
