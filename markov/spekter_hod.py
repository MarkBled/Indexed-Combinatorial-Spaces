#!/usr/bin/env python3
"""Exact analysis of the swap graph of valid no-go assignments (n = 12, 16):
  * components, spectral gap of the Laplacian on the largest cluster and the relaxation time
    of the uniform Metropolis chain used in mcmc.c (in sweeps);
  * search for one marked assignment: classical continuous-time random walk vs continuous-time
    quantum walk (Childs-Goldstone, H = gamma*L - |w><w|), both with L/d_max (hopping rate <= 1 per unit time).
    Cost = min_t (t+1)/P(t): expected time when the walk is restarted until it succeeds.
Usage: python3 spekter_hod.py DUMPF_BINARY OUT.json
"""
import itertools, json, math, subprocess, sys, time
import numpy as np, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import expm_multiply, eigsh

DUMP = sys.argv[1]; OUT = sys.argv[2]

def forb(n, k, s):
    out = subprocess.run([DUMP, str(n), str(k), str(s)], capture_output=True, text=True).stdout.split()
    F = set()
    for i in range(0, len(out), 2):
        a, b = int(out[i]), int(out[i + 1]); F.add((a, b)); F.add((b, a))
    return F

def valid_partitions(n, F, cap=8000):
    res = []
    def rec(rest, groups):
        if len(res) > cap: return
        if not rest: res.append(tuple(sorted(groups))); return
        a = rest[0]
        for trio in itertools.combinations(rest[1:], 3):
            g = (a,) + trio
            if any((x, y) in F for x, y in itertools.combinations(g, 2)): continue
            rem = [x for x in rest if x not in g]
            rec(rem, groups + [g])
    rec(list(range(n)), [])
    return res

def swap_graph(parts, n):
    idx = {p: i for i, p in enumerate(parts)}; rows, cols = [], []
    for i, p in enumerate(parts):
        room = {}
        for gi, g in enumerate(p):
            for x in g: room[x] = gi
        for a in range(n):
            for b in range(a + 1, n):
                ga, gb = room[a], room[b]
                if ga == gb: continue
                q = list(map(list, p)); q[ga][q[ga].index(a)] = b; q[gb][q[gb].index(b)] = a
                key = tuple(sorted(tuple(sorted(g)) for g in q))
                j = idx.get(key)
                if j is not None and j > i: rows += [i, j]; cols += [j, i]
    M = len(parts)
    return sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(M, M))

def search_costs(A, rng, targets=3):
    M = A.shape[0]; deg = np.asarray(A.sum(1)).ravel(); dmax = max(deg.max(), 1)
    L = (sp.diags(deg) - A) / dmax
    Tmax = 12 * math.sqrt(M) + 10; ts = np.linspace(0, Tmax, 241)
    # spectral scale for gamma (sum of inverse non-zero eigenvalues)
    ev = np.linalg.eigvalsh(L.toarray()) if M <= 2500 else None
    nz = ev[ev > 1e-9] if ev is not None else None
    g0 = float(np.mean(1 / nz)) if nz is not None and len(nz) else 1.0
    cq, cc = [], []
    for _ in range(targets):
        w = rng.integers(M)
        # classical: absorbing walk from uniform start
        keep = np.ones(M, bool); keep[w] = False
        Lr = L[keep][:, keep]
        p0 = np.full(keep.sum(), 1.0 / M)
        pt = expm_multiply(-Lr, p0, start=0, stop=Tmax * 40, num=401, endpoint=True)
        tcl = np.linspace(0, Tmax * 40, 401); Pc = 1 - pt.sum(1)
        cc.append(float(np.min((tcl + 1) / np.maximum(Pc, 1e-15))))
        # quantum: H = -gamma L - |w><w|, start uniform superposition
        best = np.inf
        for f in np.logspace(-1, 1, 9):
            H = ((f * g0) * L).tolil(); H[w, w] -= 1.0; H = H.tocsr()   # Childs-Goldstone: H = -gamma (A - D) - |w><w|
            psi = expm_multiply(-1j * H, np.full(M, 1 / math.sqrt(M), complex), start=0, stop=Tmax, num=241, endpoint=True)
            Pq = np.abs(psi[:, w]) ** 2
            best = min(best, float(np.min((ts + 1) / np.maximum(Pq, 1e-15))))
        cq.append(best)
    return float(np.mean(cc)), float(np.mean(cq))

def main():
    rng = np.random.default_rng(3); out = []
    jobs = [(12, k, s) for k in range(8, 29, 2) for s in range(1, 9)] + \
           [(16, k, s) for k in (24, 28, 32, 36, 40, 44, 48, 52, 56) for s in range(1, 5)]
    for n, k, s in jobs:
        t0 = time.time()
        parts = valid_partitions(n, forb(n, k, s))
        M = len(parts)
        if M == 0 or M > 8000: continue
        A = swap_graph(parts, n)
        nc, lab = connected_components(A, directed=False)
        sizes = np.bincount(lab); big = np.argmax(sizes)
        row = dict(n=n, k=k, seed=s, M=M, clusters=int(nc), giant=int(sizes[big]))
        if sizes[big] >= 3:
            sub = A[lab == big][:, lab == big]; deg = np.asarray(sub.sum(1)).ravel()
            Lg = (sp.diags(deg) - sub).toarray() if sub.shape[0] <= 3000 else None
            if Lg is not None:
                e = np.linalg.eigvalsh(Lg); lam1 = float(e[1])
                row.update(lambda1=lam1, dmax=float(deg.max()), t_relax_sweeps=n / (2 * lam1))
        if 2 <= M <= 2500:
            row["cost_classical"], row["cost_quantum"] = search_costs(A, rng)
            row["cost_guess"] = M; row["grover"] = math.pi / 4 * math.sqrt(M)
        row["sec"] = round(time.time() - t0, 1)
        out.append(row); print(row, flush=True)
    json.dump(out, open(OUT, "w"), indent=1)

if __name__ == "__main__":
    main()
