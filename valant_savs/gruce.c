/* Solution-space clusters of no-go room assignments.
 * n students (n = 4R), unlabeled rooms of 4. Vertices: valid partitions (no forbidden pair
 * in one room). Edge: swap two students in different rooms. Union-find gives components.
 * Usage: gruce n k seed   -> prints: n k seed M components largest isolated
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int n, R, P;               /* P = number of partitions */
static uint64_t *codes;           /* canonical codes, sorted by enumeration order */
static int cnt = 0;
static uint64_t *ht_key; static int32_t *ht_val; static uint64_t ht_mask;

static uint64_t canon(const int *g) {     /* relabel groups by first appearance, 2 bits/student (R<=4) or 3 bits */
    int map[8]; for (int i = 0; i < 8; i++) map[i] = -1; int nxt = 0; uint64_t c = 0;
    for (int i = 0; i < n; i++) { int x = g[i]; if (map[x] < 0) map[x] = nxt++; c |= (uint64_t)map[x] << (3 * i); }
    return c;
}
static void ht_put(uint64_t k, int v) { uint64_t h = (k * 0x9E3779B97F4A7C15ULL) & ht_mask;
    while (ht_key[h] != UINT64_MAX) h = (h + 1) & ht_mask; ht_key[h] = k; ht_val[h] = v; }
static int ht_get(uint64_t k) { uint64_t h = (k * 0x9E3779B97F4A7C15ULL) & ht_mask;
    while (ht_key[h] != UINT64_MAX) { if (ht_key[h] == k) return ht_val[h]; h = (h + 1) & ht_mask; } return -1; }

static int g[32], sz[8];
static void enumerate(int i, int used) {     /* assign student i to an existing group or open the next one */
    if (i == n) { codes[cnt++] = canon(g); return; }
    for (int x = 0; x < used; x++) if (sz[x] < 4) { g[i] = x; sz[x]++; enumerate(i + 1, used); sz[x]--; }
    if (used < R) { g[i] = used; sz[used]++; enumerate(i + 1, used + 1); sz[used]--; }
}
static int32_t *par;
static int find(int x) { while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; } return x; }

int main(int argc, char **argv) {
    n = atoi(argv[1]); int k = atoi(argv[2]); unsigned seed = atoi(argv[3]); R = n / 4;
    /* number of partitions */
    double p = 1; for (int i = 0; i < R; i++) { /* C(n-4i-1,3) */ int m = n - 4 * i - 1; p *= (double)m * (m - 1) * (m - 2) / 6; }
    P = (int)(p + 0.5);
    codes = malloc(sizeof(uint64_t) * P); enumerate(0, 0);
    uint64_t hs = 1; while (hs < (uint64_t)P * 2) hs <<= 1; ht_mask = hs - 1;
    ht_key = malloc(8 * hs); ht_val = malloc(4 * hs); memset(ht_key, 0xff, 8 * hs);
    for (int i = 0; i < P; i++) ht_put(codes[i], i);
    /* random forbidden pairs */
    int npairs = n * (n - 1) / 2, *pa = malloc(sizeof(int) * npairs * 2), forb[32][32]; memset(forb, 0, sizeof forb);
    int t = 0; for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) { pa[2 * t] = a; pa[2 * t + 1] = b; t++; }
    srand(seed);
    for (int i = 0; i < k; i++) { int j = i + rand() % (npairs - i); int a = pa[2 * j], b = pa[2 * j + 1];
        pa[2 * j] = pa[2 * i]; pa[2 * j + 1] = pa[2 * i + 1]; pa[2 * i] = a; pa[2 * i + 1] = b; forb[a][b] = forb[b][a] = 1; }
    char *valid = malloc(P); par = malloc(sizeof(int32_t) * P); int M = 0;
    int gg[32];
    for (int i = 0; i < P; i++) { uint64_t c = codes[i]; for (int s = 0; s < n; s++) gg[s] = (c >> (3 * s)) & 7;
        int ok = 1; for (int a = 0; a < n && ok; a++) for (int b = a + 1; b < n; b++) if (gg[a] == gg[b] && forb[a][b]) { ok = 0; break; }
        valid[i] = ok; par[i] = i; M += ok; }
    for (int i = 0; i < P; i++) if (valid[i]) {
        uint64_t c = codes[i]; for (int s = 0; s < n; s++) gg[s] = (c >> (3 * s)) & 7;
        for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) if (gg[a] != gg[b]) {
            int ta = gg[a]; gg[a] = gg[b]; gg[b] = ta;
            int j = ht_get(canon(gg));
            gg[b] = gg[a]; gg[a] = ta;
            if (j > i && valid[j]) { int x = find(i), y = find(j); if (x != y) par[x] = y; }
        }
    }
    int *csz = calloc(P, sizeof(int)), comps = 0, largest = 0, isolated = 0;
    for (int i = 0; i < P; i++) if (valid[i]) { int r = find(i); if (csz[r]++ == 0) comps++; }
    for (int i = 0; i < P; i++) if (csz[i]) { if (csz[i] > largest) largest = csz[i]; if (csz[i] == 1) isolated++; }
    printf("%d %d %u %d %d %d %d %d\n", n, k, seed, P, M, comps, largest, isolated);
    return 0;
}
