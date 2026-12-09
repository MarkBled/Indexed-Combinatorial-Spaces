#!/usr/bin/env python3
"""Build markov_kvantni_sprehod.html (SL/EN) from mcmc_povzetek.json and spekter.json."""
import base64, collections, io, json, math, os, statistics as st, sys
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = sys.argv[1] if len(sys.argv) > 1 else "."
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
COL = {12: "#7a4fa0", 16: "#b4470f", 20: "#0f6e74", 24: "#2a7fb8", 32: "#444"}
def b64(fig):
    b = io.BytesIO(); fig.savefig(b, format="png", dpi=160, bbox_inches="tight"); plt.close(fig)
    return base64.b64encode(b.getvalue()).decode()

MC = json.load(open(os.path.join(D, "mcmc_povzetek.json")))
SP = json.load(open(os.path.join(D, "spekter.json")))

# ---- Fig 1: MCMC decorrelation and non-ergodicity vs k / pairs
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
for n in (16, 20, 24, 32):
    r = [x for x in MC if x["n"] == n and x["t_decor"] is not None]
    ax[0].semilogy([x["f"] for x in r], [x["t_decor"] for x in r], "o-", c=COL[n], label=f"n = {n}")
    r = [x for x in MC if x["n"] == n and x["gap"] is not None]
    ax[1].plot([x["f"] for x in r], [x["gap"] for x in r], "o-", c=COL[n], label=f"n = {n}")
ax[0].set_xlabel("k / (n(n−1)/2)"); ax[0].set_ylabel("t_decor [sweeps]"); ax[0].grid(alpha=.3, which="both"); ax[0].legend()
ax[1].axhline(0, c="#999", lw=.8); ax[1].set_xlabel("k / (n(n−1)/2)"); ax[1].set_ylabel("q_plateau − q_inter"); ax[1].grid(alpha=.3); ax[1].legend()
FIG1 = b64(fig)

# ---- exact summary
g = collections.defaultdict(list)
for r in SP: g[(r["n"], r["k"])].append(r)
EX = []
for (n, k), v in sorted(g.items()):
    t = [r["t_relax_sweeps"] for r in v if "t_relax_sweeps" in r]
    s = [r for r in v if "cost_quantum" in r and r["M"] >= 2]
    EX.append(dict(n=n, k=k, runs=len(v), M=round(st.mean(r["M"] for r in v)), clusters=round(st.mean(r["clusters"] for r in v), 2),
                   t_relax=round(st.mean(t), 1) if t else None,
                   C=round(st.mean(r["cost_classical"] for r in s), 1) if s else None,
                   Q=round(st.mean(r["cost_quantum"] for r in s), 1) if s else None,
                   Qn=round(st.mean(r["cost_quantum"] / math.sqrt(r["M"]) for r in s), 2) if s else None,
                   ratio=round(st.mean(r["cost_classical"] / r["cost_quantum"] for r in s), 2) if s else None))
json.dump(EX, open(os.path.join(D, "spekter_povzetek.json"), "w"), indent=1)

# ---- Fig 2: exact relaxation vs k, with MCMC t_decor for n=16
fig, ax = plt.subplots(figsize=(6.2, 3.4))
for n in (12, 16):
    r = [x for x in EX if x["n"] == n and x["t_relax"]]
    ax.semilogy([x["k"] for x in r], [x["t_relax"] for x in r], "s-", c=COL[n], label=f"n = {n}: natančno / exact  n/(2λ₁)")
r = [x for x in MC if x["n"] == 16 and x["t_decor"]]
ax.semilogy([x["k"] for x in r], [x["t_decor"] for x in r], "o:", c=COL[16], alpha=.6, label="n = 16: MCMC t_decor")
ax.set_xlabel("k"); ax.set_ylabel("sweeps"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=7.5)
FIG2 = b64(fig)

# ---- Fig 3: search cost vs M
fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
pts = [r for r in SP if "cost_quantum" in r and r["M"] >= 3]
for n, mk in ((12, "o"), (16, "s")):
    p = [r for r in pts if r["n"] == n]
    ax[0].loglog([r["M"] for r in p], [r["cost_classical"] for r in p], mk, c="#888", ms=4, label=f"n = {n}: klasični / classical")
    ax[0].loglog([r["M"] for r in p], [r["cost_quantum"] for r in p], mk, c=COL[n], ms=4, label=f"n = {n}: kvantni / quantum")
xs = [2, 3000]
ax[0].loglog(xs, xs, "--", c="#bbb", lw=1, label="M")
ax[0].loglog(xs, [math.pi / 4 * math.sqrt(x) for x in xs], ":", c="#bbb", lw=1, label="(π/4)√M")
ax[0].set_xlabel("M (veljavnih / valid)"); ax[0].set_ylabel("cena iskanja / search cost"); ax[0].grid(alpha=.3, which="both"); ax[0].legend(fontsize=7)
for n in (12, 16):
    r = [x for x in EX if x["n"] == n and x["ratio"]]
    ax[1].plot([x["k"] for x in r], [x["ratio"] for x in r], "o-", c=COL[n], label=f"n = {n}")
ax[1].axhline(1, c="#999", lw=.8); ax[1].set_xlabel("k"); ax[1].set_ylabel("klasični / kvantni   (classical / quantum)")
ax[1].grid(alpha=.3); ax[1].legend()
FIG3 = b64(fig)

def tab_mc():
    h = "".join(f"<tr><td>{x['n']}</td><td>{x['k']}</td><td>{x['f']}</td><td>{x['found']}</td><td>{x['acc'] if x['acc'] is not None else '–'}</td><td>{x['t_decor'] if x['t_decor'] is not None else '&gt; 3000'}</td><td>{x['stuck']}/{x['runs']}</td><td>{x['q_inter'] if x['q_inter'] is not None else '–'}</td><td>{x['gap'] if x['gap'] is not None else '–'}</td></tr>" for x in MC)
    return ("<table><thead><tr><th>n</th><th>k</th><th>k/pairs</th><th><span data-sl>začetek najden</span><span data-en>start found</span></th>"
            "<th><span data-sl>sprejem</span><span data-en>acceptance</span></th><th>t_decor</th><th><span data-sl>ujetih</span><span data-en>stuck</span></th>"
            f"<th>q_inter</th><th><span data-sl>vrzel q</span><span data-en>q gap</span></th></tr></thead><tbody>{h}</tbody></table>")
def tab_ex():
    h = "".join(f"<tr><td>{x['n']}</td><td>{x['k']}</td><td>{x['runs']}</td><td>{x['M']:,}</td><td>{x['clusters']}</td><td>{x['t_relax'] if x['t_relax'] else '–'}</td><td>{x['C'] if x['C'] else '–'}</td><td>{x['Q'] if x['Q'] else '–'}</td><td>{x['Qn'] if x['Qn'] else '–'}</td><td>{x['ratio'] if x['ratio'] else '–'}</td></tr>".replace(",", " ") for x in EX)
    return ("<table><thead><tr><th>n</th><th>k</th><th><span data-sl>primerov</span><span data-en>instances</span></th><th>M</th><th><span data-sl>gruč</span><span data-en>clusters</span></th>"
            "<th>t_relax</th><th><span data-sl>klasični</span><span data-en>classical</span></th><th><span data-sl>kvantni</span><span data-en>quantum</span></th><th><span data-sl>kvantni/√M</span><span data-en>quantum/√M</span></th>"
            f"<th>C/Q</th></tr></thead><tbody>{h}</tbody></table>")

tpl = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "markov_template.html")).read()
out = tpl.replace("%%FIG1%%", FIG1).replace("%%FIG2%%", FIG2).replace("%%FIG3%%", FIG3).replace("%%TAB_MC%%", tab_mc()).replace("%%TAB_EX%%", tab_ex())
open(os.path.join(D, "markov_kvantni_sprehod.html"), "w").write(out)
print("ok")
for x in EX: print(x)
