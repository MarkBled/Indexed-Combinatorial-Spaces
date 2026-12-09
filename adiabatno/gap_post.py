#!/usr/bin/env python3
"""Recompute the relevant adiabatic gap min_s (E_M - E_0) on a fine grid for instances with M <= 40,
and store full gap curves for plotting. Usage: python3 gap_post.py DUMPF adiabatno.json out.json"""
import json, sys, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
sys.argv, args = sys.argv[:1] + [sys.argv[1], "/dev/null"], sys.argv[1:]
src = open(__file__.replace("gap_post.py", "adiabatno.py")).read().split("def main")[0]
exec(src)
rows = json.load(open(args[1])); out = []
cache = {}
for r in rows:
    n, k, s, M = r["n"], r["k"], r["seed"], r["M"]
    if M > 40: out.append(r); continue
    if n not in cache:
        parts = [tuple(sorted(p)) for p in all_partitions(n)]; cache[n] = (parts, swap_laplacian(parts, n)[0])
    parts, Ld = cache[n]; Ed = energies(parts, forb(n, k, s)); E = sp.diags(Ed)
    def low(x):   # M+1 lowest eigenvalues; exact at s = 1 (diagonal), dense for small spaces
        if x >= 1: return np.sort(Ed)[:M + 1]
        H = (1 - x) * Ld + x * E
        if H.shape[0] <= 400: return np.linalg.eigvalsh(H.toarray())[:M + 1]
        return np.sort(eigsh(H, k=M + 1, which="SA", return_eigenvectors=False, tol=1e-10))
    S = np.linspace(0, 1, 101); curve = []
    for x in S:
        ev = low(x); curve.append(float(ev[M] - ev[0]))
    i = int(np.argmin(curve)); lo, hi = S[max(i - 1, 0)], S[min(i + 1, 100)]
    for x in np.linspace(lo, hi, 21):
        ev = low(x); g = float(ev[M] - ev[0])
        if g < curve[i]: curve[i] = g; S[i] = x
    r = dict(r); r["gap_min"] = float(min(curve)); r["s_at_gap"] = float(S[int(np.argmin(curve))]); r["gap_curve"] = [round(c, 5) for c in curve]
    out.append(r); print(n, k, s, M, round(r["gap_min"], 4), round(r["s_at_gap"], 3), r["T90"], flush=True)
json.dump(out, open(args[2], "w"), indent=1)
