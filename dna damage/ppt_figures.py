"""PPT figures for the DNA-damage comparison (light surface, 16:9 friendly)."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__))
RES = _os.path.join(HERE, '..', 'results')
FIG = _os.path.join(HERE, '..', 'figures')

import sys, json, numpy as np
from scipy.integrate import solve_ivp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

obs, g1par, out = sys.argv[1], sys.argv[2], sys.argv[3]
D = {"__name__": "dm"}; sys.argv = ['x', obs, '/tmp', 'B0']
exec(open(_os.path.join(HERE, 'damage_models.py')).read().split('rng = np.random')[0], D)
S = {"__name__": "s2"}; sys.argv = ['x', obs, g1par, '/dev/null']
exec(open(_os.path.join(HERE, 'step2.py')).read().split('results = {}')[0], S)
R = {}
for f in ["damage_B0_U1.json", "damage_U2.json", "damage_S1.json", "damage_C1.json"]:
    R.update(json.load(open(_os.path.join(RES, f))))
F = json.load(open(_os.path.join(RES, 'step2_results.json')))["P-free"]

BLUE, ORANGE, GRAY, INK, INK2, GRID = "C0", "C1", "C7", "k", "k", "0.85"
plt.rcParams.update({"font.size": 12})
P = D["P"]; byp = {c["panel"]: c for c in P}; byp2 = {c["panel"]: c for c in S["P"]}
def pv(m): return np.array(list(R[m]["params"].values()))
def curve9(p, tt): return S["simulate"](byp2[p], F["kp"], F["Kmax"], F["Khalf"], F["n"], F["kBF"], F["theta"][p], 1, tt)

# ---------- Fig 1: model comparison ----------
rows = [("No damage, one θ (B0)", 2.327, 5, "base"),
        ("Linear irreversible damage", 2.321, 6, "dmg"),
        ("Space-occupying arrested cells", 1.949, 8, "dmg"),
        ("Damage-reduced carrying capacity", 1.643, 8, "dmg"),
        ("Threshold irreversible damage", 1.348, 8, "best"),
        ("Group 1 structure, 9 free θ", 0.501, 14, "ref")]
aicc = lambda s, q, m=175: m*np.log(s/m) + 2*q + 2*q*(q+1)/(m-q-1)
col = {"base": "C7", "dmg": "C1", "best": "C1", "ref": "C0"}
fig, ax = plt.subplots(figsize=(10, 5))
y = np.arange(len(rows))[::-1]
for yi, (lab, s, q, k) in zip(y, rows):
    ax.barh(yi, s, height=0.6, color=col[k])
    d = aicc(s, q) - aicc(2.327, 5)
    ax.text(s + 0.03, yi, f"{s:.2f} (q={q}, ΔAICc={d:+.0f})", va="center", fontsize=11)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows])
ax.set_xlabel("SSE (175 points)")
ax.set_xlim(0, 3.6)
ax.set_title("Model comparison (ΔAICc vs. no-damage, one θ)")
fig.tight_layout(); fig.savefig(f"{out}/fig1_model_comparison.png", dpi=300); plt.close(fig)

# ---------- Fig 2: key panels ----------
fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
for ax, p in zip(axes.flat, "dfgh"):
    c = byp[p]; tt = np.linspace(c["t"][1], c["t"][-1], 300)
    ax.axvspan(0, c["wash"], color="0.9", zorder=0, lw=0)
    ax.axhline(3.81e4, color="k", lw=0.8, ls="--")
    ax.plot(tt, D["simulate"]("B0", pv("B0"), c, tt), color=GRAY, lw=1.5, ls="--", label="B0 (one θ, no damage)")
    ax.plot(tt, curve9(p, tt), color=BLUE, lw=2, label="9 free θ")
    ax.plot(tt, D["simulate"]("U2", pv("U2"), c, tt), color=ORANGE, lw=2, label="U2 (one θ + threshold damage)")
    ax.plot(c["t"], c["y"], "ko", ms=4, label="Data", zorder=5)
    ax.set_title(f"({p}) {c['dose']:g} nM, {c['wash']:g} h")
    ax.set_ylim(0, 4.2e4)
for ax in axes[1]: ax.set_xlabel("Time since dosing (h)")
for ax in axes[:, 0]: ax.set_ylabel("Cell count")
axes[0, 0].legend(fontsize=9, loc="lower right")
fig.tight_layout(); fig.savefig(f"{out}/fig2_key_panels.png", dpi=300); plt.close(fig)

# ---------- Fig 3: plateau vs exposure ----------
fig, ax = plt.subplots(figsize=(9, 5.5))
pts = []
for c in P:
    auc = c["dose"] * c["wash"]; plat = np.mean(c["y"][-3:]); reached = c["panel"] in "abcdefg"
    pts.append((c["panel"], auc, plat, reached))
for p, a, v, r in pts:
    ax.plot(a, v, "o", color="C0", mfc="C0" if r else "white", ms=8)
    ax.annotate(p, (a, v), xytext=(6, 5), textcoords="offset points", fontsize=12)
ax.axhline(3.81e4, color="k", lw=0.8, ls="--", label="Control θ = 3.81e4")
ax.set_xscale("log"); ax.set_xlabel("Drug exposure, dose × duration (nM·h, log scale)")
ax.set_ylabel("Final cell count (mean of last 3 points)"); ax.set_ylim(0, 4.2e4)
ax.plot([], [], "o", color="C0", ms=8, label="Plateau reached")
ax.plot([], [], "o", color="C0", mfc="white", ms=8, label="Not plateaued (h, i)")
ax.legend(loc="lower left", fontsize=10)
ax.set_title("Final plateau vs. drug exposure")
fig.tight_layout(); fig.savefig(f"{out}/fig3_plateau_vs_exposure.png", dpi=300); plt.close(fig)

# ---------- Fig 4: per-panel SSE ----------
fig, ax = plt.subplots(figsize=(11, 5))
pan = list("abcdefghi"); x = np.arange(9); w = 0.26
series = [("B0 (one θ, no damage)", R["B0"]["per_panel"], GRAY),
          ("U2 (one θ + threshold damage)", R["U2"]["per_panel"], ORANGE),
          ("9 free θ", F["per_panel"], BLUE)]
for i, (lab, per, cc) in enumerate(series):
    ax.bar(x + (i-1)*w, [per[p] for p in pan], width=w, color=cc, label=lab)
ax.set_xticks(x); ax.set_xticklabels([f"{p}\n{round(byp[p]['dose'],1):g} nM\n{byp[p]['wash']:g} h" for p in pan], fontsize=11)
ax.set_ylabel("SSE per panel"); ax.legend(fontsize=10, loc="upper left")
ax.set_title("SSE by panel")
fig.tight_layout(); fig.savefig(f"{out}/fig4_panel_sse.png", dpi=300); plt.close(fig)

# ---------- Fig 5: threshold mechanism ----------
v = R["U2"]["params"]; kbf = v["kBF"]
def U_final(c):
    def rhs(t, z):
        CE = c["dose"] if t < c["wash"] else 0
        return [D["IN"]*CE - (D["KFE"]+D["KFB"])*z[0] + kbf*z[1], D["KFB"]*z[0] - kbf*z[1], D["KFB"]*z[0]]
    a = solve_ivp(rhs, [0, c["wash"]], [0, 0, 0], method="LSODA", rtol=1e-9)
    b = solve_ivp(rhs, [c["wash"], c["t"][-1]], a.y[:, -1], method="LSODA", rtol=1e-9)
    return b.y[2, -1]
Uf = {c["panel"]: U_final(c) for c in P}
uu = np.logspace(-0.5, 3, 400)
kill = v["Gmax"] * uu**v["m"] / (v["KU"]**v["m"] + uu**v["m"])
fig, ax = plt.subplots(figsize=(9, 5))
ax.plot(uu, kill * 1e3, color="C1", lw=2)
for p, u in Uf.items():
    k = v["Gmax"] * u**v["m"] / (v["KU"]**v["m"] + u**v["m"]) * 1e3
    ax.plot(u, k, "ko", ms=5, zorder=5)
    ax.annotate(p, (u, k), xytext=(-4, 7 if p not in "c" else 0) if p != "c" else (8, -4), textcoords="offset points", fontsize=11)
ax.axvline(v["KU"], color="k", ls="--", lw=0.8, label=f"K_U = {v['KU']:.1f} nM")
ax.legend(loc="center right", fontsize=10)
ax.set_ylim(-0.5, 12); ax.set_xscale("log"); ax.set_xlabel("Cumulative bound drug U (nM, log scale)")
ax.set_ylabel("Persistent death rate (×10⁻³ h⁻¹)")
plat = 1 - v["Gmax"]/v["kp"]
ax.set_title("U2: fitted persistent death rate vs. cumulative bound drug")
fig.tight_layout(); fig.savefig(f"{out}/fig5_threshold_mechanism.png", dpi=300); plt.close(fig)
print({p: round(u, 2) for p, u in Uf.items()})
