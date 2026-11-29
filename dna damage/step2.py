"""Step 2: test whether group 1's residual misfit comes from (i) the post-dosing lag / t=0 initialisation
and (ii) the nine free carrying capacities, using the paper's own conventions.

Model (group 1, dynamic reversible PK + free Hill), PK constants fixed as in group 1:
  CF' = kEF*(VE/VI)*CE - (kFE+kFB)*CF + kBF*CB
  CB' = kFB*CF - kBF*CB
  N'  = kp*N*(1-N/theta) - Kmax*CB^n/(Khalf^n+CB^n)*N
Variants
  G1    : group 1 as published (N starts at t=0 observation, 9 free theta)  [re-fitted here]
  P-free: paper initialisation (N starts at first post-treatment observation, ~24 h), 9 free theta
  P-box : as P-free but theta in [0.7, 1.3] x control theta 3.81e4 (paper's Supplement bounds)
  P-one : as P-free, one shared theta for all nine panels
All variants scored on the same 175 points (t>0 observations), residual/max(obs) per panel.
"""
import sys, json, numpy as np, pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

data = pd.read_csv(sys.argv[1]); g1 = pd.read_csv(sys.argv[2]); out = sys.argv[3]
dp = g1[g1.model == "dynamic_hill"].set_index("parameter").estimate
IN = 3.5e-6 * 250 / 0.004629; KFE, KFB = 1.25, 0.21
METHOD = "LSODA"
PAN = "abcdefghi"; TH_CTRL = 3.81e4
P = []
for p, f in data.groupby("panel"):
    f = f.sort_values("time_h")
    P.append(dict(panel=p, dose=f.dose_nM.iloc[0], wash=f.wash_h.iloc[0],
                  t=f.time_h.values, y=f.cells.values, scale=f.cells.max()))

def simulate(c, kp, Kmax, Kh, n, kbf, theta, start_idx, t_out):
    """Return N at t_out (all >= t_start). PK runs from dosing (t=0); N reset to obs at t_start."""
    t0 = c["t"][start_idx]; N0 = c["y"][start_idx]
    def rhs(t, z):
        CF, CB, lN = z
        CE = c["dose"] if t < c["wash"] else 0.0
        kill = Kmax * CB**n / (Kh**n + CB**n) if CB > 0 else 0.0
        return [IN*CE - (KFE+KFB)*CF + kbf*CB, KFB*CF - kbf*CB, kp*(1-np.exp(lN)/theta) - kill]
    z = np.array([0.0, 0.0, np.log(N0)]); t = 0.0
    breaks = sorted(set([c["wash"], t0, t_out[-1]]))
    res = {t0: N0}
    for b in breaks:
        if b <= t: continue
        want = t_out[(t_out > t) & (t_out <= b)] if t >= t0 else np.array([])
        sol = solve_ivp(rhs, [t, b], z, t_eval=np.unique(np.r_[want, b]), method=METHOD,
                        rtol=1e-8, atol=1e-10)
        if len(want):
            for tt, v in zip(sol.t, sol.y[2]): res[tt] = np.exp(v)
        z = sol.y[:, -1].copy(); t = b
        if abs(t - t0) < 1e-12: z[2] = np.log(N0); res[t0] = N0
    return np.array([res[tt] for tt in t_out])

SCORE = [c["t"] > 0 for c in P]

def resid(x, mode, start):
    v = np.exp(x); kp, Km, Kh, n, kbf = v[:5]
    th = np.full(9, v[5]) if mode == "one" else (np.array([v[5+i%3] for i in range(9)]) if mode == "col" else v[5:])
    r = []
    for c, theta, m in zip(P, th, SCORE):
        s = start(c)
        tt = c["t"][s:]
        N = simulate(c, kp, Km, Kh, n, kbf, theta, s, tt)
        full = np.full(len(c["t"]), np.nan); full[s:] = N
        r.append((full[m] - c["y"][m]) / c["scale"])
    return np.concatenate(r)

first_obs = lambda c: 0
post_treat = lambda c: 1          # paper: "initialized with the cell count at the timepoint following treatment"

base = np.array([dp.kp, dp.Kmax, dp.Khalf, dp.n, dp.kBF])
th9 = np.array([dp[f"theta_{p}"] for p in PAN])
lo5 = np.array([1e-4, 1e-6, 1e-3, 0.2, 1e-7]); hi5 = np.array([0.12, 1.0, 1e7, 8.0, 10.0])
variants_all = {
  "G1":     (first_obs,  "nine", np.r_[base, th9],                 np.r_[lo5, [100]*9], np.r_[hi5, [1e8]*9]),
  "P-free": (post_treat, "nine", np.r_[base, th9],                 np.r_[lo5, [100]*9], np.r_[hi5, [1e8]*9]),
  "P-box":  (post_treat, "nine", np.r_[base, np.clip(th9, .7*TH_CTRL*1.001, 1.3*TH_CTRL*.999)],
                                 np.r_[lo5, [.7*TH_CTRL]*9], np.r_[hi5, [1.3*TH_CTRL]*9]),
  "P-col":  (post_treat, "col",  np.r_[base, [3.4e4, 3.3e4, 3.0e4]], np.r_[lo5, [100]*3], np.r_[hi5, [1e8]*3]),
  "P-one":  (post_treat, "one",  np.r_[base, TH_CTRL],             np.r_[lo5, [100]],   np.r_[hi5, [1e8]]),
}
variants = {k: variants_all[k] for k in sys.argv[4].split(",")} if len(sys.argv) > 4 else variants_all
results = {}
for name, (start, mode, x0, lo, hi) in variants.items():
    starts = [x0, x0 * np.r_[1, 1.3, 1.5, 0.8, 0.7, np.ones(len(x0)-5)],
              x0 * np.r_[1, 0.8, 0.6, 1.3, 1.5, np.ones(len(x0)-5)]]
    best = None
    for s0 in starts:
        s0 = np.clip(s0, lo*1.0001, hi*0.9999)
        r = least_squares(resid, np.log(s0), args=(mode, start), bounds=(np.log(lo), np.log(hi)),
                          diff_step=1e-4, max_nfev=300, xtol=1e-9, ftol=1e-10)
        if best is None or r.cost < best.cost: best = r
    v = np.exp(best.x); rr = best.fun
    per, k = {}, 0
    for c, m in zip(P, SCORE):
        nn = m.sum(); per[c["panel"]] = float(np.sum(rr[k:k+nn]**2)); k += nn
    th = [v[5]]*9 if mode == "one" else ([v[5+i%3] for i in range(9)] if mode == "col" else list(v[5:]))
    at_bound = [nm for nm, a, l_, h_ in zip(["kp","Kmax","Khalf","n","kBF"], v[:5], lo5, hi5)
                if abs(np.log(a/l_)) < 0.01 or abs(np.log(h_/a)) < 0.01]
    early = float(np.mean([rr_ for rr_ in []])) if False else None
    results[name] = dict(SSE=float(2*best.cost), n_points=int(len(rr)), per_panel=per,
                         kp=v[0], Kmax=v[1], Khalf=v[2], n=v[3], kBF=v[4],
                         theta=dict(zip(PAN, map(float, th))), params_at_bound=at_bound,
                         n_free=int(len(v)))
    print(f"{name:7s} SSE={2*best.cost:.4f} pts={len(rr)} free={len(v)} kp={v[0]:.4f} Kmax={v[1]:.4f} "
          f"Khalf={v[2]:.2f} n={v[3]:.2f} kBF={v[4]:.5f} bound={at_bound}", flush=True)
    print("        theta:", " ".join(f"{p}:{t/1e3:.1f}k" for p, t in zip(PAN, th)), flush=True)
    print("        panel SSE:", " ".join(f"{p}:{per[p]:.3f}" for p in PAN), flush=True)
json.dump(results, open(out, "w"), indent=1, default=float)
