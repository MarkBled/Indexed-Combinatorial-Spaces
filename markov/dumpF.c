/* prints the forbidden pairs drawn by gruce.c / mcmc.c for (n, k, seed) */
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
    int n = atoi(argv[1]), k = atoi(argv[2]); unsigned seed = atoi(argv[3]);
    int np = n * (n - 1) / 2, *pa = malloc(sizeof(int) * np * 2), t = 0;
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) { pa[2 * t] = a; pa[2 * t + 1] = b; t++; }
    srand(seed);
    for (int i = 0; i < k; i++) { int j = i + rand() % (np - i); int a = pa[2 * j], b = pa[2 * j + 1];
        pa[2 * j] = pa[2 * i]; pa[2 * j + 1] = pa[2 * i + 1]; pa[2 * i] = a; pa[2 * i + 1] = b; printf("%d %d\n", a, b); }
    return 0;
}
