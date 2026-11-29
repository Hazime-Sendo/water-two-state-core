"""Multi-start bounded local optimisation for Model B / C (same objective & bounds as fit_abc.py).
Starts: B-solution of the earlier stable-region fit (clipped into bounds) with J in a small set (C) ; earlier joint-fit solutions (SR); each polished by two rounds of bounded Powell.
usage: fit_abc2.py <ws> <baseline_frozen> <B|C> <S|SR> <out>"""
import sys, json, time, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, sys.argv[1] + "/code"); sys.path.insert(0, sys.argv[2] + "/validation")
import fit_consistent_stable as fb, fit_consistent_joint as fj
from model_c import ModelC, NAMES
fb.Model = ModelC; fj.Model = ModelC
W, which, cfg, outp = sys.argv[1], sys.argv[3], sys.argv[4], sys.argv[5]
from scipy.optimize import minimize
BOUNDS = [b if i != 2 else (-50.0, 400.0) for i, b in enumerate(fj.BOUNDS)] + ([(-2800.0, 2900.0)] if which == "C" else [])
full = lambda u: list(u) + ([] if which == "C" else [0.0])
Jobj = lambda u: (fj.J(full(u)) if cfg == "SR" else fb.Jf(full(u)))
sc = np.array([max(abs(b[0]), abs(b[1])) for b in BOUNDS]); lo = np.array([b[0] for b in BOUNDS]) / sc; hi = np.array([b[1] for b in BOUNDS]) / sc
starts = []
fitB = json.load(open(W + "/results/consistent_fits_stable.json"))[0]["theta"]; base = [fitB[n] for n in NAMES[:9]]
fitJ = json.load(open(W + "/results/consistent_fits_joint.json")) if cfg == "SR" else []
for Jv in ([0.0] if which == "B" else [-1500.0, 0.0, 800.0, 1800.0, 2600.0]): starts.append(("fitB+J=%g" % Jv, base + ([Jv] if which == "C" else [])))
for e in fitJ[:2]: starts.append(("joint_seed%d" % e["seed"], [e["theta"][n] for n in NAMES[:9]] + ([0.0] if which == "C" else [])))
if cfg == "SR":
    import os
    fs = W + "/results/abc_%s_S.json" % which
    if os.path.exists(fs):
        bs = min(json.load(open(fs)), key=lambda e: e["J"]); starts = [("S-best", [bs["theta"][n] for n in NAMES[:9]] + ([bs["theta"]["J"]] if which == "C" else []))] + [t for t in starts if t[0].startswith("joint")] + ([t for t in starts if t[0] in ("fitB+J=2600",)] if which == "C" else [])
out = []; t0 = time.time()
for name, th in starts:
    u = np.clip(np.array(th, float) / sc, lo, hi); best = [Jobj(u * sc), u.copy()]
    def track(v):
        v = np.clip(v, lo, hi); f = Jobj(v * sc)
        if f < best[0]: best[0], best[1] = f, v.copy()
        return f
    for rnd in range(3):
        u0 = best[1].copy(); sim = [u0] + [np.clip(u0 + np.eye(len(u0))[i] * 0.03 * max(abs(u0[i]), 0.05) * (1 if rnd % 2 == 0 else -1), lo, hi) for i in range(len(u0))]
        minimize(track, u0, method="Nelder-Mead", options=dict(maxfev=2500, xatol=1e-10, fatol=1e-12, adaptive=True, initial_simplex=np.array(sim)))
    u = best[1]
    x = u * sc
    out.append(dict(model=which, config=cfg, start=name, theta=dict(zip(NAMES, map(float, full(x)))), J=float(Jobj(x)), seed=len(out)))
    print(which, cfg, name, "J=%.2f J_param=%.1f (%.0fs)" % (out[-1]["J"], out[-1]["theta"]["J"], time.time() - t0), flush=True)
    json.dump(out, open(outp, "w"), indent=1)
