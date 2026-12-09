#!/usr/bin/env python3
"""Build gruce_izrek5.html (bilingual SL/EN) from the raw result files:
   g12.txt, g16.txt (gruce), t5a.txt, t5b.txt (izrek5), nih.txt (nogo_IH)."""
import base64, collections, io, json, math, statistics as st, sys, os
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

D = sys.argv[1] if len(sys.argv) > 1 else "."
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
C = {"a": "#0f6e74", "b": "#b4470f", "c": "#7a4fa0", "d": "#555"}

def b64(fig):
    buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=160, bbox_inches="tight"); plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()

# ---------- A: clusters ----------
def load_g(fn):
    d = collections.defaultdict(list)
    for l in open(os.path.join(D, fn)):
        n, k, s, P, M, c, L, iso = map(int, l.split()); d[k].append((M, c, L, iso))
    rows = []
    for k in sorted(d):
        v = [x for x in d[k] if x[0] > 0]
        rows.append(dict(k=k, runs=len(d[k]), sat=len(v),
                         M=round(st.mean(x[0] for x in v)) if v else 0,
                         comps=round(st.mean(x[1] for x in v), 2) if v else None,
                         cmax=max(x[1] for x in v) if v else None,
                         giant=round(st.mean(x[2] / x[0] for x in v), 3) if v else None,
                         iso=round(st.mean(x[3] for x in v), 2) if v else None))
    return rows
A12, A16 = load_g("g12.txt"), load_g("g16.txt")
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
for rows, n, col in ((A12, 12, C["a"]), (A16, 16, C["b"])):
    r = [x for x in rows if x["sat"]]
    ax[0].semilogy([x["k"] for x in r], [x["M"] for x in r], "o-", c=col, label=f"n = {n}")
    ax[1].plot([x["k"] for x in r], [x["comps"] for x in r], "o-", c=col, label=f"n = {n}: gruč / clusters")
    ax[1].plot([x["k"] for x in r], [x["giant"] * 5 for x in r], "--", c=col, alpha=.5, label=f"n = {n}: delež največje ×5 / giant share ×5")
    ax[1].axvline(n / 2, c=col, ls=":", lw=1)
ax[0].set_xlabel("k"); ax[0].set_ylabel("M (veljavnih / valid)"); ax[0].grid(alpha=.3); ax[0].legend()
ax[1].set_xlabel("k  (pikčasto / dotted: k = n/2)"); ax[1].set_ylabel("povprečje / mean"); ax[1].grid(alpha=.3); ax[1].legend(fontsize=7)
FIG_A = b64(fig)

# ---------- B: Theorem 5 ----------
def load_t(fn):
    out = []
    if not os.path.exists(os.path.join(D, fn)): return out
    for l in open(os.path.join(D, fn)):
        p = l.split()
        if len(p) < 9: continue
        out.append(dict(n=int(p[0]), a=float(p[1]), seed=int(p[2]), I=float(p[4]), w=[float(p[5]), float(p[6]), float(p[7])], Z=int(p[8])))
    return out
T = list({(t["n"], t["a"], t["seed"]): t for t in load_t("t5a.txt") + load_t("t5b.txt") + load_t("t5c.txt")}.values())
grp = collections.defaultdict(list)
for t in T: grp[(t["a"], t["n"])].append(t)
B = []
for (a, n), v in sorted(grp.items()):
    Iv = [x["I"] for x in v if x["I"] > 0]
    B.append(dict(a=a, n=n, cnt=len(v), I=round(st.mean(Iv) / n, 3) if Iv else None,
                  w=[round(st.mean(x["w"][o] for x in v) / n, 3) for o in range(3)],
                  sat=sum(x["Z"] > 0 for x in v)))
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
for a, col in zip((3.5, 4.0, 4.26, 5.0), (C["a"], C["c"], C["b"], C["d"])):
    r = [x for x in B if x["a"] == a]
    ax[0].plot([x["n"] for x in r if x["I"]], [x["I"] for x in r if x["I"]], "o-", c=col, label=f"α = {a}")
    ax[1].plot([x["n"] for x in r], [x["w"][1] for x in r], "o-", c=col, label=f"α = {a}")
    ax[1].plot([x["n"] for x in r], [x["w"][0] for x in r], ":", c=col, alpha=.6)
ax[0].set_xlabel("n"); ax[0].set_ylabel("log₂ I(H) / n"); ax[0].grid(alpha=.3); ax[0].legend(); ax[0].set_ylim(0.6, 0.8)
ax[1].set_xlabel("n  (polno: po stopnji / solid: by degree;  pikčasto: naravni / dotted: natural)")
ax[1].set_ylabel("log₂(delo / work) / n"); ax[1].grid(alpha=.3); ax[1].legend(); ax[1].set_ylim(0.3, 0.7)
FIG_B = b64(fig)

# ---------- C: no-go as formula ----------
e = collections.defaultdict(list)
for l in open(os.path.join(D, "nih.txt")):
    n, k, s, Z, I = map(int, l.split()); e[(n, k)].append((Z, I))
Cr = []
for (n, k), v in sorted(e.items()):
    Zs = [x[0] for x in v]; Is = [x[1] for x in v]
    Cr.append(dict(n=n, k=k, Z=round(st.mean(Zs)), I=round(st.mean(Is)),
                   gap=round(st.mean(math.log2(x[1] / x[0]) for x in v if x[0]), 2) if any(Zs) else None))
fig, ax = plt.subplots(figsize=(6, 3.3))
for n, col in ((8, C["a"]), (12, C["b"])):
    r = [x for x in Cr if x["n"] == n]
    ax.semilogy([x["k"] for x in r], [x["I"] for x in r], "s--", c=col, label=f"n = {n}: I(H)")
    ax.semilogy([x["k"] for x in r if x["Z"]], [x["Z"] for x in r if x["Z"]], "o-", c=col, label=f"n = {n}: Z")
ax.set_xlabel("k"); ax.set_ylabel("število / count"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=8)
FIG_C = b64(fig)

json.dump(dict(A12=A12, A16=A16, B=B, C=Cr), open(os.path.join(D, "gruce_izrek5_rezultati.json"), "w"), indent=1)

def tA(rows, n):
    h = "".join(f"<tr><td>{x['k']}</td><td>{x['sat']}/{x['runs']}</td><td>{x['M']:,}</td><td>{x['comps'] if x['comps'] is not None else '–'}</td><td>{x['cmax'] if x['cmax'] is not None else '–'}</td><td>{x['giant'] if x['giant'] is not None else '–'}</td><td>{x['iso'] if x['iso'] is not None else '–'}</td></tr>".replace(",", " ") for x in rows)
    return f"<table><thead><tr><th>k</th><th><span data-sl>rešljivih</span><span data-en>satisfiable</span></th><th>M</th><th><span data-sl>gruč (povpr.)</span><span data-en>clusters (mean)</span></th><th>max</th><th><span data-sl>delež največje</span><span data-en>giant share</span></th><th><span data-sl>osamljenih</span><span data-en>isolated</span></th></tr></thead><tbody>{h}</tbody></table>"
def tB():
    h = "".join(f"<tr><td>{x['a']}</td><td>{x['n']}</td><td>{x['cnt']}</td><td>{x['I'] if x['I'] is not None else '–'}</td><td>{x['w'][0]}</td><td>{x['w'][1]}</td><td>{x['w'][2]}</td><td>{x['sat']}/{x['cnt']}</td></tr>" for x in B)
    return f"<table><thead><tr><th>α</th><th>n</th><th><span data-sl>formul</span><span data-en>formulas</span></th><th>log₂I(H)/n</th><th><span data-sl>delo: naravni</span><span data-en>work: natural</span></th><th><span data-sl>po stopnji</span><span data-en>by degree</span></th><th><span data-sl>majhen rez</span><span data-en>small cut</span></th><th><span data-sl>rešljivih</span><span data-en>satisfiable</span></th></tr></thead><tbody>{h}</tbody></table>"
def tC():
    h = "".join(f"<tr><td>{x['n']}</td><td>{x['k']}</td><td>{x['Z']:,}</td><td>{x['I']:,}</td><td>{x['gap'] if x['gap'] is not None else '–'}</td></tr>".replace(",", " ") for x in Cr)
    return f"<table><thead><tr><th>n</th><th>k</th><th>Z</th><th>I(H)</th><th>log₂(I/Z)</th></tr></thead><tbody>{h}</tbody></table>"

tpl = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "report_template.html")).read()
html = (tpl.replace("%%FIG_A%%", FIG_A).replace("%%FIG_B%%", FIG_B).replace("%%FIG_C%%", FIG_C)
        .replace("%%TAB_A12%%", tA(A12, 12)).replace("%%TAB_A16%%", tA(A16, 16))
        .replace("%%TAB_B%%", tB()).replace("%%TAB_C%%", tC()))
open(os.path.join(D, "gruce_izrek5.html"), "w").write(html)
print("ok", len(html))
