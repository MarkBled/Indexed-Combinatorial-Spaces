#!/usr/bin/env python3
"""Adiabatic quantum version of the no-go cluster experiment.

State space: all partitions of n students into unlabeled rooms of 4 (n = 8: 35, n = 12: 5,775).
  H(s) = (1 - s) * L/d + s * E,   s = t/T in [0, 1]
  L/d  = normalized Laplacian of the swap graph on ALL partitions (regular graph, degree d);
         its ground state is the uniform superposition over all partitions (the index space).
  E    = diagonal: number of forbidden pairs that share a room (0 exactly on valid assignments).
Forbidden pairs are drawn exactly as in gruce.c / mcmc.c (helper dumpF, same seeds).

Measured per instance:
  * T90  : smallest T in {1,2,4,...,4096} with success probability >= 0.9 (landing on E = 0)
  * cost : min_T T / P(T)  (expected time with restarts)
  * gap  : min_s (E_M(s) - E_0(s)): levels do not cross, so the M lowest states are the ones that
           end on valid assignments; excitations out of the ground state are harmful only to level M
           or higher (computed when M <= 40; recomputed on a finer grid by gap_post.py)
  * classical simulated annealing on the same energy with swap moves: cost in sweeps
  * references: random guessing N/M and Grover (pi/4) sqrt(N/M) on the index space
Usage: python3 adiabatno.py ../markov/dumpF_binary out.json
"""
import itertools, json, math, subprocess, sys, time
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply, eigsh

DUMP, OUT = sys.argv[1], sys.argv[2]

def forb(n, k, s):
    v = list(map(int, subprocess.run([DUMP, str(n), str(k), str(s)], capture_output=True, text=True).stdout.split()))
    return [(v[i], v[i + 1]) for i in range(0, len(v), 2)]

def all_partitions(n):
    res = []
    def rec(rest, groups):
        if not rest: res.append(tuple(groups)); return
        a = rest[0]
        for trio in itertools.combinations(rest[1:], 3):
            g = (a,) + trio; rec([x for x in rest if x not in g], groups + [g])
    rec(list(range(n)), []); return res

def swap_laplacian(parts, n):
    idx = {tuple(sorted(p)): i for i, p in enumerate(parts)}; rows, cols = [], []
    for i, p in enumerate(parts):
        room = {x: gi for gi, g in enumerate(p) for x in g}
        for a in range(n):
            for b in range(a + 1, n):
                if room[a] == room[b]: continue
                q = [list(g) for g in p]; q[room[a]][q[room[a]].index(a)] = b; q[room[b]][q[room[b]].index(b)] = a
                j = idx[tuple(sorted(tuple(sorted(g)) for g in q))]; rows.append(i); cols.append(j)
    N = len(parts); A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))
    d = int(A.sum(1).max()); return (sp.identity(N) - A / d).tocsr(), d

def energies(parts, F):
    Fs = set(F) | {(b, a) for a, b in F}
    return np.array([sum((x, y) in Fs for g in p for x, y in itertools.combinations(g, 2)) for p in parts], float)

def anneal_success(Ld, Ediag, T, steps=None):
    N = Ld.shape[0]; steps = steps or int(2 * T) + 60
    psi = np.full(N, 1 / math.sqrt(N), complex); E = sp.diags(Ediag)
    for j in range(steps):
        s = (j + 0.5) / steps
        psi = expm_multiply(-1j * (T / steps) * ((1 - s) * Ld + s * E), psi)
    return float(np.sum(np.abs(psi[Ediag == 0]) ** 2))

def band_gap(Ld, Ediag, M, grid=41):
    E = sp.diags(Ediag); best = (np.inf, None)
    for s in np.linspace(0.0, 1.0, grid):
        H = (1 - s) * Ld + s * E
        ev = np.sort(eigsh(H, k=M + 1, which="SA", return_eigenvectors=False, tol=1e-8))
        g = ev[M] - ev[0]
        if g < best[0]: best = (float(g), float(s))
    return best

def classical_sa(parts, Ediag, n, rng, runs=200):
    """Simulated annealing with swap moves; returns min_S S/P(S) in sweeps."""
    N = len(parts); idx = {tuple(sorted(p)): i for i, p in enumerate(parts)}
    best = np.inf
    for S in (1, 2, 4, 8, 16, 32, 64, 128, 256):
        ok = 0
        for _ in range(runs):
            cur = rng.integers(N)
            for step in range(S * n):
                if Ediag[cur] == 0: break
                beta = 0.2 + 5.0 * step / (S * n)
                p = parts[cur]; room = {x: gi for gi, g in enumerate(p) for x in g}
                a, b = rng.integers(n, size=2)
                if room[a] == room[b]: continue
                q = [list(g) for g in p]; q[room[a]][q[room[a]].index(a)] = b; q[room[b]][q[room[b]].index(b)] = a
                j = idx[tuple(sorted(tuple(sorted(g)) for g in q))]
                dE = Ediag[j] - Ediag[cur]
                if dE <= 0 or rng.random() < math.exp(-beta * dE): cur = j
            ok += Ediag[cur] == 0
        P = ok / runs
        if P > 0: best = min(best, S / P)
    return best

def main():
    rng = np.random.default_rng(7); out = []
    plan = {8: ([1, 2, 3, 4, 5, 6], range(1, 7)), 12: ([4, 8, 12, 14, 16, 18, 20], range(1, 5))}
    for n, (ks, seeds) in plan.items():
        parts = [tuple(sorted(p)) for p in all_partitions(n)]; N = len(parts)
        Ld, d = swap_laplacian(parts, n)
        for k in ks:
            for s in seeds:
                t0 = time.time()
                Ed = energies(parts, forb(n, k, s)); M = int((Ed == 0).sum())
                if M == 0: continue
                row = dict(n=n, k=k, seed=s, N=N, M=M, degree=d,
                           guess=N / M, grover=math.pi / 4 * math.sqrt(N / M))
                Ts, Ps = [], []
                T = 1
                while T <= 4096:
                    P = anneal_success(Ld, Ed, T); Ts.append(T); Ps.append(P)
                    if P >= 0.9 and len(Ts) > 2: break
                    T *= 2
                row["T_grid"] = Ts; row["P_grid"] = [round(p, 4) for p in Ps]
                row["T90"] = next((t for t, p in zip(Ts, Ps) if p >= 0.9), None)
                row["cost_q"] = min(t / p for t, p in zip(Ts, Ps) if p > 0)
                if M <= 40:
                    g, sg = band_gap(Ld, Ed, M); row["gap_min"] = g; row["s_at_gap"] = sg
                row["cost_sa_sweeps"] = classical_sa(parts, Ed, n, rng, runs=120 if n == 12 else 300)
                row["sec"] = round(time.time() - t0, 1)
                out.append(row); print({k2: v for k2, v in row.items() if k2 not in ("T_grid", "P_grid")}, flush=True)
    json.dump(out, open(OUT, "w"), indent=1)

if __name__ == "__main__":
    main()
