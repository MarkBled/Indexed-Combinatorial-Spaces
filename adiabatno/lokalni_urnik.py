#!/usr/bin/env python3
"""Locally adapted schedule (Roland-Cerf idea): spend time where the gap is small,
dt/ds proportional to 1/gap(s)^2, using the gap curves from gap_post.py.
For every instance with a gap curve: T90 for the adapted schedule (doubling search) vs linear.
Usage: python3 lokalni_urnik.py DUMPF adiabatno_gap.json out.json"""
import json, math, sys, numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
sys.argv, args = sys.argv[:1] + [sys.argv[1], "/dev/null"], sys.argv[1:]
exec(open(__file__.replace("lokalni_urnik.py", "adiabatno.py")).read().split("def main")[0])

def run_schedule(Ld, Ed, T, sgrid, gap):
    w = 1 / np.maximum(np.array(gap), 1e-6) ** 2
    cum = np.concatenate([[0], np.cumsum((w[1:] + w[:-1]) / 2 * np.diff(sgrid))]); cum /= cum[-1]
    steps = int(2 * T) + 200; N = Ld.shape[0]; E = sp.diags(Ed)
    tt = (np.arange(steps) + 0.5) / steps                     # fraction of total time
    ss = np.interp(tt, cum, sgrid)                            # s(t): slow where the gap is small
    psi = np.full(N, 1 / math.sqrt(N), complex)
    for s in ss:
        psi = expm_multiply(-1j * (T / steps) * ((1 - s) * Ld + s * E), psi)
    return float(np.sum(np.abs(psi[Ed == 0]) ** 2))

rows = json.load(open(args[1])); out = []; cache = {}
for r in rows:
    if "gap_curve" not in r: continue
    n, k, s = r["n"], r["k"], r["seed"]
    if n not in cache:
        parts = [tuple(sorted(p)) for p in all_partitions(n)]; cache[n] = (parts, swap_laplacian(parts, n)[0])
    parts, Ld = cache[n]; Ed = energies(parts, forb(n, k, s)); sgrid = np.linspace(0, 1, len(r["gap_curve"]))
    T, Ts, Ps = 1, [], []
    while T <= 4096:
        P = run_schedule(Ld, Ed, T, sgrid, r["gap_curve"]); Ts.append(T); Ps.append(P)
        if P >= 0.9: break
        T *= 2
    o = dict(n=n, k=k, seed=s, M=r["M"], N=r["N"], gap_min=r["gap_min"], T90_linear=r["T90"],
             T90_local=next((t for t, p in zip(Ts, Ps) if p >= 0.9), None),
             cost_local=min(t / p for t, p in zip(Ts, Ps) if p > 0), cost_linear=r["cost_q"])
    out.append(o); print(o, flush=True)
json.dump(out, open(args[2], "w"), indent=1)
