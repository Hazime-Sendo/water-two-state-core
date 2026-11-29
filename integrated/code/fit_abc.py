"""Fit Model B (ideal, 9 params) and Model C (+J, 10 params) under the SAME data/objective/bounds.
config S : IAPWS-95 stable-region data (255-300 K; rho,Cp,kT,w) + TMD line   (reference temps, 4 anomaly lines = OUT-OF-SAMPLE)
config SR: config S + Widom reference temperatures 229/227/223 K (0.1/13/50 MPa), sigma 0.3 K   (reference temps IN-SAMPLE)
Bounded: differential evolution + bounded Powell. usage: fit_abc.py <ws> <baseline_frozen> <B|C> <S|SR> <nseed> <maxiter> <out>"""
import sys, json, time, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, sys.argv[1] + "/code"); sys.path.insert(0, sys.argv[2] + "/validation")
sys.argv_save = list(sys.argv)
import fit_consistent_stable as fb, fit_consistent_joint as fj
from model_c import ModelC, NAMES
fb.Model = ModelC; fj.Model = ModelC
which, cfg, nseed, maxiter, outp = sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
from scipy.optimize import differential_evolution, minimize
BOUNDS = list(fj.BOUNDS) + ([(-2800.0, 2900.0)] if which == "C" else [])
def full(u): return list(u) + ([] if which == "C" else [0.0])
def Jobj(u):
    th = full(u); return fj.J(th) if cfg == "SR" else fb.Jf(th)
if __name__ == "__main__":
    out = []; t0 = time.time(); sc = np.array([max(abs(b[0]), abs(b[1])) for b in BOUNDS]); lo = np.array([b[0] for b in BOUNDS]) / sc; hi = np.array([b[1] for b in BOUNDS]) / sc
    for s in range(nseed):
        seed = 500 + s
        r = differential_evolution(Jobj, BOUNDS, seed=seed, popsize=8, maxiter=maxiter, tol=1e-10, polish=False, init="sobol")
        r2 = minimize(lambda v: Jobj(v * sc), np.clip(r.x / sc, lo, hi), method="Powell", bounds=list(zip(lo, hi)), options=dict(maxiter=20000, xtol=1e-10, ftol=1e-12))
        u = r2.x * sc if r2.fun < r.fun else r.x
        out.append(dict(model=which, config=cfg, seed=seed, theta=dict(zip(NAMES, map(float, full(u)))), J=float(Jobj(u))))
        print(which, cfg, "seed", seed, "J=%.2f" % out[-1]["J"], "J_param=%.1f" % out[-1]["theta"]["J"], "(%.0fs)" % (time.time() - t0), flush=True)
        json.dump(out, open(outp, "w"), indent=1)
