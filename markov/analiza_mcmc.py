#!/usr/bin/env python3
"""Summarize mcmc.c outputs m_<n>_<k>_<seed>.out -> mcmc_povzetek.json"""
import glob, json, os, re, statistics as st, sys, itertools
D = sys.argv[1] if len(sys.argv) > 1 else "."
def overlap(g, h):
    n = len(g); same = tot = 0
    for a in range(n):
        for b in range(a + 1, n):
            if g[a] == g[b]:
                tot += 1; same += (h[a] == h[b])
    return same / tot
rows = {}
for f in glob.glob(os.path.join(D, "m_*.out")):
    n, k, s = map(int, re.findall(r"m_(\d+)_(\d+)_(\d+)\.out", f)[0])
    H = None; T = []; S = []
    for l in open(f):
        p = l.split()
        if p[0] == "H": H = dict(chains=int(p[4]), found=int(p[5]), acc=float(p[6]))
        elif p[0] == "T": T.append((int(p[1]), float(p[2])))
        elif p[0] == "S": S.append(list(map(int, p[2:])))
    if not H: continue
    r = dict(n=n, k=k, seed=s, f=k / (n * (n - 1) / 2), **H)
    if H["found"] >= 2 and T:
        qi = [overlap(a, b) for a, b in itertools.combinations(S, 2)]
        qinter = st.mean(qi); qplat = st.mean(q for t, q in T[-3:])
        thr = qinter + 0.1 * (1 - qinter)
        tdec = next((t for t, q in T if q <= thr), None)
        r.update(q_plateau=qplat, q_inter=qinter, gap=qplat - qinter, q_inter_sd=st.pstdev(qi), t_decor=tdec)
    rows.setdefault((n, k), []).append(r)
summ = []
for (n, k), v in sorted(rows.items()):
    ok = [x for x in v if "gap" in x]
    summ.append(dict(n=n, k=k, f=round(v[0]["f"], 3), runs=len(v),
        found=round(st.mean(x["found"] / x["chains"] for x in v), 3),
        acc=round(st.mean(x["acc"] for x in ok), 4) if ok else None,
        q_inter=round(st.mean(x["q_inter"] for x in ok), 3) if ok else None,
        gap=round(st.mean(x["gap"] for x in ok), 3) if ok else None,
        q_sd=round(st.mean(x["q_inter_sd"] for x in ok), 3) if ok else None,
        t_decor=(round(st.mean(x["t_decor"] for x in ok if x["t_decor"]), 1) if any(x["t_decor"] for x in ok) else None) if ok else None,
        stuck=sum(1 for x in ok if not x["t_decor"])))
json.dump(summ, open(os.path.join(D, "mcmc_povzetek.json"), "w"), indent=1)
for x in summ: print(x)
