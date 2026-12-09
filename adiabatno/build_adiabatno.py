#!/usr/bin/env python3
"""Build adiabatno_ohlajanje.html (SL/EN) from adiabatno_gap.json and lokalni.json."""
import base64, collections, io, json, math, os, statistics as st, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = sys.argv[1] if len(sys.argv) > 1 else "."
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
def b64(fig):
    b = io.BytesIO(); fig.savefig(b, format="png", dpi=160, bbox_inches="tight"); plt.close(fig)
    return base64.b64encode(b.getvalue()).decode()
R = json.load(open(os.path.join(D, "adiabatno_gap.json")))
L = {(x["n"], x["k"], x["seed"]): x for x in json.load(open(os.path.join(D, "lokalni.json")))}

# Fig 1: gap curves
fig, ax = plt.subplots(figsize=(6.4, 3.4))
cols = {14: "#2a7fb8", 16: "#0f6e74", 18: "#b4470f", 20: "#7a1f1f"}
for r in R:
    if r["n"] == 12 and "gap_curve" in r:
        s = np.linspace(0, 1, len(r["gap_curve"]))
        ax.plot(s, r["gap_curve"], c=cols[r["k"]], lw=1.3, alpha=.85, label=f"k = {r['k']}, M = {r['M']}")
ax.set_yscale("log"); ax.set_xlabel("s"); ax.set_ylabel("E_M(s) − E_0(s)"); ax.grid(alpha=.3, which="both")
h, l = ax.get_legend_handles_labels(); ax.legend(h, l, fontsize=7, ncol=2)
FIG1 = b64(fig)

# Fig 2: T90 vs 1/gap^2
fig, ax = plt.subplots(figsize=(6.4, 3.4))
for n, mk in ((8, "o"), (12, "s")):
    p = [r for r in R if r["n"] == n and "gap_curve" in r]
    ax.loglog([1 / r["gap_min"] ** 2 for r in p], [r["T90"] for r in p], mk, c="#b4470f", label=f"n = {n}: linearni urnik / linear")
    q = [(r, L[(r["n"], r["k"], r["seed"])]) for r in p if (r["n"], r["k"], r["seed"]) in L]
    ax.loglog([1 / r["gap_min"] ** 2 for r, _ in q], [x["T90_local"] for _, x in q], mk, mfc="none", c="#0f6e74", label=f"n = {n}: prilagojen / adapted")
x = np.array([1.5, 400]); ax.loglog(x, 7 * x, ":", c="#999", label="7 / Δ²")
ax.set_xlabel("1 / Δ²_min"); ax.set_ylabel("T90"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=7)
FIG2 = b64(fig)

# group summary
g = collections.defaultdict(list)
for r in R: g[(r["n"], r["k"])].append(r)
SUM = []
for (n, k), v in sorted(g.items()):
    loc = [L[(r["n"], r["k"], r["seed"])]["cost_local"] for r in v if (r["n"], r["k"], r["seed"]) in L]
    gp = [r["gap_min"] for r in v if "gap_curve" in r]
    SUM.append(dict(n=n, k=k, runs=len(v), M=round(st.mean(r["M"] for r in v), 1), NM=round(st.mean(r["guess"] for r in v), 1),
                    grover=round(st.mean(r["grover"] for r in v), 1), sa=round(st.mean(r["cost_sa_sweeps"] * r["n"] for r in v), 1),
                    lin=round(st.mean(r["cost_q"] for r in v), 1), T90=round(st.mean(r["T90"] for r in v)),
                    gap=round(st.mean(gp), 3) if gp else None, loc=round(st.mean(loc), 1) if loc else None))
json.dump(SUM, open(os.path.join(D, "adiabatno_povzetek.json"), "w"), indent=1)

# Fig 3: cost vs N/M
fig, ax = plt.subplots(figsize=(6.6, 3.6))
for key, lab, st_, c in (("NM", "ugibanje / guessing N/M", "--", "#aaa"), ("sa", "klasično ohlajanje / simulated annealing", "o-", "#555"),
                         ("lin", "kvantno, linearni urnik / quantum, linear", "s-", "#b4470f"), ("loc", "kvantno, prilagojen urnik / quantum, adapted", "D-", "#0f6e74"),
                         ("grover", "Grover (π/4)√(N/M)", ":", "#7a4fa0")):
    for n in (8, 12):
        p = [x for x in SUM if x["n"] == n and x[key] is not None]
        ax.loglog([x["NM"] for x in p], [x[key] for x in p], st_, c=c, ms=4, label=lab if n == 12 else None)
ax.set_xlabel("N / M"); ax.set_ylabel("cena / cost"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=7)
FIG3 = b64(fig)

def tab():
    f = lambda v: "–" if v is None else (f"{v:,}".replace(",", " ") if isinstance(v, (int, float)) else v)
    h = "".join(f"<tr><td>{x['n']}</td><td>{x['k']}</td><td>{x['runs']}</td><td>{f(x['M'])}</td><td>{f(x['NM'])}</td><td>{f(x['grover'])}</td><td>{f(x['sa'])}</td><td>{f(x['lin'])}</td><td>{f(x['T90'])}</td><td>{f(x['gap'])}</td><td>{f(x['loc'])}</td></tr>" for x in SUM)
    return ("<table><thead><tr><th>n</th><th>k</th><th><span data-sl>primerov</span><span data-en>instances</span></th><th>M</th><th>N/M</th><th>Grover</th>"
            "<th><span data-sl>klas. ohlajanje</span><span data-en>sim. annealing</span></th><th><span data-sl>kvant. linearno</span><span data-en>quantum linear</span></th>"
            "<th>T90</th><th>Δ<sub>min</sub></th><th><span data-sl>kvant. prilagojeno</span><span data-en>quantum adapted</span></th></tr></thead>"
            f"<tbody>{h}</tbody></table>")
tpl = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "adiabatno_template.html")).read()
open(os.path.join(D, "adiabatno_ohlajanje.html"), "w").write(tpl.replace("%%FIG1%%", FIG1).replace("%%FIG2%%", FIG2).replace("%%FIG3%%", FIG3).replace("%%TAB%%", tab()))
print("ok")
