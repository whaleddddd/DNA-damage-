"""Damage models on the agreed baseline (group 1 + group 2, 2026-11-28):
  * PK and killing run from dosing (t = 0); cell number reset to the observed count at the
    first post-dose image (~24 h) and fitted from there on (175 scored points).
  * one carrying capacity theta = 3.81e4 (untreated control, McKenna 2017), shared by all panels.
  * kp fitted jointly in every model.
Models
  B0  baseline, no damage:            kill = Hill(CB)
  U1  + irreversible damage, linear:  kill = Hill(CB) + g*U,               U' = kFB*CF  (cumulative bound drug)
  U2  + irreversible damage, Hill:    kill = Hill(CB) + Gmax*U^m/(KU^m+U^m)
  C1  damage lowers capacity:  theta_eff = theta*(1 - phi*U^m/(KU^m+U^m)), kill = Hill(CB)
  S1  senescent/arrested cells that occupy space:
        P' = kp*P*(1-(P+w*S)/theta) - Hill(CB)*P - s*Hill(CB)*P,   S' = s*Hill(CB)*P - d*S,   N = P+S
References: G1-9theta (group 1 structure, 9 free theta, same start) SSE 0.5014 with 14 parameters.
"""
import sys, json, numpy as np, pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

data = pd.read_csv(sys.argv[1]); outdir = sys.argv[2]
IN = 3.5e-6 * 250 / 0.004629; KFE, KFB = 1.25, 0.21; THETA = 3.81e4
PAN = "abcdefghi"
P = []
for p, f in data.groupby("panel"):
    f = f.sort_values("time_h")
    P.append(dict(panel=p, dose=f.dose_nM.iloc[0], wash=f.wash_h.iloc[0],
                  t=f.time_h.values, y=f.cells.values, scale=f.cells.max()))

SPECS = {  # name: (param names, lower, upper, initial)
 "B0": (["kp","Kmax","Khalf","n","kBF"], [1e-4,1e-6,1e-2,0.3,1e-5], [0.12,1,1e5,8,1], [0.04,0.045,32,1.0,0.0041]),
 "U1": (["kp","Kmax","Khalf","n","kBF","g"], [1e-4,1e-6,1e-2,0.3,1e-5,1e-12], [0.12,1,1e5,8,1,1],
        [0.04,0.045,32,1.0,0.0041,1e-5]),
 "U2": (["kp","Kmax","Khalf","n","kBF","Gmax","KU","m"], [1e-4,1e-6,1e-2,0.3,1e-5,1e-6,1e-2,0.3],
        [0.12,1,1e5,8,1,0.2,1e6,10], [0.04,0.045,32,1.0,0.0041,0.01,50,2]),
 "C1": (["kp","Kmax","Khalf","n","kBF","phi","KU","m"], [1e-4,1e-6,1e-2,0.3,1e-5,1e-3,1e-2,0.3],
        [0.12,1,1e5,8,1,0.99,1e6,10], [0.04,0.045,32,1.0,0.0041,0.35,15,3]),
 "S1": (["kp","Kmax","Khalf","n","kBF","s","w","d"], [1e-4,1e-6,1e-2,0.3,1e-5,1e-4,0.05,1e-6],
        [0.12,1,1e5,8,1,100,20,1], [0.04,0.03,32,1.0,0.0041,1.0,2.0,1e-3]),
}

def make_rhs(model, v, c):
    global THETA
    if model.endswith("x"):
        THETA = v[-3:][[6, 12, 24].index(int(c["wash"]))]; model = model[:-1]; v = v[:-3]
    elif model.endswith("t"):
        THETA = v[-1]; model = model[:-1]; v = v[:-1]
    else:
        THETA = 3.81e4
    kp, Km, Kh, n, kbf = v[:5]
    def hill(CB): return Km * CB**n / (Kh**n + CB**n) if CB > 0 else 0.0
    def rhs(t, z):
        CE = c["dose"] if t < c["wash"] else 0.0
        CF, CB, U = z[0], z[1], z[2]
        dpk = [IN*CE - (KFE+KFB)*CF + kbf*CB, KFB*CF - kbf*CB, KFB*CF]
        h = hill(CB)
        if model == "S1":
            s, w, d = v[5:]
            Pc, S = max(z[3], 0.0), max(z[4], 0.0)
            return dpk + [kp*Pc*(1-(Pc+w*S)/THETA) - h*Pc - s*h*Pc, s*h*Pc - d*S]
        N = np.exp(z[3])
        extra = 0.0
        if model == "U1": extra = v[5]*U
        if model == "C1":
            hu = U**v[7]/(v[6]**v[7] + U**v[7]) if U > 0 else 0.0
            return dpk + [kp*(1-N/(THETA*(1-v[5]*hu))) - h]
        if model == "U2": extra = v[5]*U**v[7]/(v[6]**v[7] + U**v[7]) if U > 0 else 0.0
        return dpk + [kp*(1-N/THETA) - h - extra]
    return rhs

def simulate(model, v, c, t_out, start=1):
    rhs = make_rhs(model, v, c)
    model = model[:-1] if model[-1] in "tx" else model
    t0, N0 = c["t"][start], c["y"][start]
    y0 = c["y"][0]
    z = np.array([0, 0, 0, y0, 0.0]) if model == "S1" else np.array([0, 0, 0, np.log(y0)])
    t, res = 0.0, {}
    for b in sorted(set([c["wash"], t0, t_out[-1]])):
        if b <= t: continue
        want = t_out[(t_out > t) & (t_out <= b)] if t >= t0 else np.array([])
        sol = solve_ivp(rhs, [t, b], z, t_eval=np.unique(np.r_[want, b]), method="LSODA",
                        rtol=1e-8, atol=1e-10)
        for tt, col in zip(sol.t, sol.y.T):
            if tt in want: res[tt] = col[3] + col[4] if model == "S1" else np.exp(col[3])
        z = sol.y[:, -1].copy(); t = b
        if abs(t - t0) < 1e-12:      # reset total cell number to observation, keep composition
            if model == "S1":
                tot = z[3] + z[4]; z[3] *= N0/tot; z[4] *= N0/tot
            else:
                z[3] = np.log(N0)
            res[t0] = N0
    return np.array([res[tt] for tt in t_out])

def resid(x, model):
    v = np.exp(x); r = []
    for c in P:
        tt = c["t"][1:]
        r.append((simulate(model, v, c, tt) - c["y"][1:]) / c["scale"])
    return np.concatenate(r)

def aicc(sse, q, m=175): return m*np.log(sse/m) + 2*q + 2*q*(q+1)/(m-q-1)

for k in list(SPECS):
    nm, lo_, hi_, x0_ = SPECS[k]
    SPECS[k + "t"] = (nm + ["theta"], lo_ + [5e3], hi_ + [2e5], x0_ + [3.3e4])
    SPECS[k + "x"] = (nm + ["theta6", "theta12", "theta24"], lo_ + [5e3]*3, hi_ + [2e5]*3, x0_ + [3.4e4, 3.3e4, 3.0e4])
rng = np.random.default_rng(7)
results = {}
for model in sys.argv[3].split(","):
    names, lo, hi, x0 = map(lambda a: np.array(a) if not isinstance(a[0], str) else a, SPECS[model])
    lo, hi, x0 = np.log(lo), np.log(hi), np.log(x0)
    best = None
    for k in range(int(sys.argv[4]) if len(sys.argv) > 4 else 5):
        s0 = x0 if k == 0 else x0 + rng.normal(0, 0.7, len(x0))
        s0 = np.clip(s0, lo + 1e-3, hi - 1e-3)
        try:
            r = least_squares(resid, s0, args=(model,), bounds=(lo, hi), diff_step=1e-4, max_nfev=250)
        except Exception as e:
            print(model, "start", k, "failed:", e, flush=True); continue
        if best is None or r.cost < best.cost: best = r
        print(f"  {model} start {k}: SSE={2*r.cost:.4f}", flush=True)
    v = np.exp(best.x); rr = best.fun; sse = float(np.sum(rr**2))
    per, k = {}, 0
    for c in P:
        nn = len(c["t"]) - 1; per[c["panel"]] = float(np.sum(rr[k:k+nn]**2)); k += nn
    atb = [nm for nm, a, l, h in zip(names, best.x, lo, hi) if a - l < 0.01 or h - a < 0.01]
    results[model] = dict(SSE=sse, q=len(v), AICc=aicc(sse, len(v)), dAICc_vs_G1_9theta=aicc(sse, len(v)) - aicc(0.5014, 14),
                          params=dict(zip(names, map(float, v))), at_bound=atb, per_panel=per)
    print(f"{model}: SSE={sse:.4f} q={len(v)} dAICc(vs 9-theta)={results[model]['dAICc_vs_G1_9theta']:+.1f} bound={atb}")
    print("   ", " ".join(f"{n}={x:.4g}" for n, x in zip(names, v)))
    print("    panel:", " ".join(f"{p}:{s:.3f}" for p, s in per.items()), flush=True)
    json.dump(results, open(f"{outdir}/damage_{sys.argv[3].replace(',','_')}.json", "w"), indent=1)
