/* No-go room assignment as a CNF formula (direct encoding, variables x[s][r]):
 *   at least one room per student   (clause of width R)
 *   at most one room per student    (binary clauses)
 *   at most 4 students per room     (clauses of width 5 over each 5-subset of a room column)
 *   conflict (a,b) in room r        (binary clause  !x[a][r] | !x[b][r])
 * Šavs' Theorem 4 bounds the number of solutions Z by I(H), the number of independent sets
 * of the clause hypergraph. Here an independent set is exactly a PARTIAL assignment:
 * every student is unplaced or in one room, rooms hold <= 4, no conflict pair shares a room.
 * Usage: nogo_IH n k seed -> n k seed Z I
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n, R, forb[32][32], room[32], occ[8];
static unsigned long long Z, I;
static void rec(int s) {
    if (s == n) { I++; int full = 1; for (int r = 0; r < R; r++) if (occ[r] != 4) full = 0; if (full) Z++; return; }
    room[s] = -1; rec(s + 1);
    for (int r = 0; r < R; r++) if (occ[r] < 4) { int ok = 1;
        for (int t = 0; t < s; t++) if (room[t] == r && forb[s][t]) { ok = 0; break; }
        if (!ok) continue; room[s] = r; occ[r]++; rec(s + 1); occ[r]--; room[s] = -1; }
}
int main(int argc, char **argv) {
    n = atoi(argv[1]); int k = atoi(argv[2]); unsigned seed = atoi(argv[3]); R = n / 4; srand(seed);
    int np = n * (n - 1) / 2, pa[600][2], t = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) { pa[t][0] = a; pa[t][1] = b; t++; }
    for (int i = 0; i < k; i++) { int j = i + rand() % (np - i); int a = pa[j][0], b = pa[j][1];
        pa[j][0] = pa[i][0]; pa[j][1] = pa[i][1]; pa[i][0] = a; pa[i][1] = b; forb[a][b] = forb[b][a] = 1; }
    rec(0);
    printf("%d %d %u %llu %llu\n", n, k, seed, Z, I);
    return 0;
}
