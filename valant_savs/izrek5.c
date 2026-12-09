/* Šavs, Theorem 5 (KlemenS1, p. 5): DFS over prefixes; a clause is checked at its last variable.
 * For random 3-CNF with n variables and m = alpha*n clauses we measure:
 *   I(H)  number of independent sets of the clause hypergraph (bound on prefix counts, order-free)
 *   W_o   actual work (surviving prefixes summed over levels) for three variable orders:
 *         0 = natural (random labels), 1 = by degree (descending), 2 = greedy small cut
 *   Z     number of solutions
 * Usage: izrek5 n alpha seed  -> n alpha seed m log2I log2W0 log2W1 log2W2 Z
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define MAXN 64
#define MAXM 512
static int n, m, cv[MAXM][3], cs[MAXM][3];
static int ord[MAXN], posi[MAXN];
static int lastAt[MAXM];
static int byLast[MAXN][MAXM], nByLast[MAXN];
static uint64_t edgeMask[MAXN][MAXM]; static int nEdge[MAXN];   /* for I(H): edges keyed by max position */
static unsigned long long work, Z, I;
static int x[MAXN];

static void dfs(int i) {           /* positions in order ord */
    if (i == n) { Z++; return; }
    int v = ord[i];
    for (int b = 0; b < 2; b++) {
        x[v] = b; int ok = 1;
        for (int t = 0; t < nByLast[i] && ok; t++) { int c = byLast[i][t]; int sat = 0;
            for (int j = 0; j < 3; j++) if (x[cv[c][j]] == cs[c][j]) { sat = 1; break; }
            if (!sat) ok = 0; }
        if (ok) { work++; dfs(i + 1); }
    }
}
static void ind(int i, uint64_t S) {
    if (i == n) { I++; return; }
    ind(i + 1, S);
    for (int t = 0; t < nEdge[i]; t++) if ((S & edgeMask[i][t]) == edgeMask[i][t]) return;
    ind(i + 1, S | (1ULL << i));
}
static void setup_order(void) {
    for (int i = 0; i < n; i++) posi[ord[i]] = i;
    memset(nByLast, 0, sizeof nByLast); memset(nEdge, 0, sizeof nEdge);
    for (int c = 0; c < m; c++) { int L = -1; uint64_t mask = 0;
        for (int j = 0; j < 3; j++) { int p = posi[cv[c][j]]; if (p > L) L = p; }
        for (int j = 0; j < 3; j++) { int p = posi[cv[c][j]]; if (p != L) mask |= 1ULL << p; }
        byLast[L][nByLast[L]++] = c; edgeMask[L][nEdge[L]++] = mask; }
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); double alpha = atof(argv[2]); unsigned seed = atoi(argv[3]); srand(seed);
    m = (int)lround(alpha * n);
    for (int c = 0; c < m; c++) { int a, b, d; a = rand() % n; do b = rand() % n; while (b == a); do d = rand() % n; while (d == a || d == b);
        cv[c][0] = a; cv[c][1] = b; cv[c][2] = d; for (int j = 0; j < 3; j++) cs[c][j] = rand() & 1; }
    double lw[3]; int deg[MAXN] = {0};
    for (int c = 0; c < m; c++) for (int j = 0; j < 3; j++) deg[cv[c][j]]++;
    for (int o = 0; o < 3; o++) {
        if (o == 0) for (int i = 0; i < n; i++) ord[i] = i;
        if (o == 1) { for (int i = 0; i < n; i++) ord[i] = i;
            for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (deg[ord[j]] > deg[ord[i]]) { int t = ord[i]; ord[i] = ord[j]; ord[j] = t; } }
        if (o == 2) { int placed[MAXN] = {0}, cnt[MAXM] = {0};
            for (int i = 0; i < n; i++) { int best = -1; double bs = -1e9;
                for (int v = 0; v < n; v++) if (!placed[v]) { int close = 0, open = 0;
                    for (int c = 0; c < m; c++) { int has = 0; for (int j = 0; j < 3; j++) if (cv[c][j] == v) has = 1;
                        if (!has) continue; if (cnt[c] == 2) close++; if (cnt[c] == 0) open++; }
                    double s = 3.0 * close - open; if (s > bs) { bs = s; best = v; } }
                placed[best] = 1; ord[i] = best;
                for (int c = 0; c < m; c++) for (int j = 0; j < 3; j++) if (cv[c][j] == best) cnt[c]++; } }
        setup_order(); work = 0; Z = 0; dfs(0); lw[o] = log2((double)work + 1);
        if (o == 0 && argc < 5) { I = 0; ind(0, 0); }
    }
    printf("%d %.2f %u %d %.3f %.3f %.3f %.3f %llu\n", n, alpha, seed, m, argc < 5 ? log2((double)I) : -1.0, lw[0], lw[1], lw[2], Z);
    return 0;
}
