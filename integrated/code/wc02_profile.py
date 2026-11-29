"""(1) J-only sweeps at fixed other parameters (from the Model C optimum and from the Model B optimum); (2) limited profile: for each J re-optimise the other 9 parameters
(bounded Nelder-Mead with best-point tracking, starts from both optima). usage: wc02_profile.py <pkg> <out.json>"""
import sys, json, numpy as np, warnings; warnings.filterwarnings("ignore")
pkg = sys.argv[1]; sys.path.insert(0, pkg + "/tste"); sys.path.insert(0, pkg + "/code")
import fast_objective as fo
from tste import NAMES, TSTE
from multiprocessing import Pool
obj = fo.build(pkg)
thC = min(json.load(open(pkg + "/results/abc_C_S.json")), key=lambda e: e["J"])["theta"]; thB = min(json.load(open(pkg + "/results/abc_B_S.json")), key=lambda e: e["J"])["theta"]
BOUNDS = [(-2e4, 0), (-80, 0), (-50, 400), (-3e-3, 3e-3), (-3e-3, 3e-3), (-1e-3, 3e-3), (-1e-5, 1e-5), (-1e-3, 3e-3), (-1e-5, 1e-5)]
sc = np.array([max(abs(b[0]), abs(b[1])) for b in BOUNDS]); lo = np.array([b[0] for b in BOUNDS]) / sc; hi = np.array([b[1] for b in BOUNDS]) / sc
def th_of(u, J): d = dict(zip(NAMES[:9], u * sc)); d["J"] = J; return d
def metrics(th):
    m = TSTE(th); L = {k: float(m.find_lines(0.1, k)) for k in ("rho", "kappa_T", "Cp", "c", "widom")}
    W = [float(m.find_lines(P, "widom") - t) for P, t in ((0.1, 229.0), (13.0, 227.0), (50.0, 223.0))]
    return dict(lines_0p1=L, widom_diff=W, n_lines_found_0p1=int(sum(np.isfinite(v) for k, v in L.items() if k != "rho")))
def refit(args):
    from scipy.optimize import minimize
    J, start = args; u0 = np.clip(np.array([start[n] for n in NAMES[:9]]) / sc, lo, hi); best = [obj(th_of(u0, J)), u0.copy()]
    def track(v):
        v = np.clip(v, lo, hi); f = obj(th_of(v, J))
        if f < best[0]: best[0], best[1] = f, v.copy()
        return f
    for rnd in range(3):
        u = best[1].copy(); sim = [u] + [np.clip(u + np.eye(9)[i] * 0.03 * max(abs(u[i]), 0.05) * (1 if rnd % 2 == 0 else -1), lo, hi) for i in range(9)]
        minimize(track, u, method="Nelder-Mead", options=dict(maxfev=2500, xatol=1e-10, fatol=1e-12, adaptive=True, initial_simplex=np.array(sim)))
    return J, best[0], th_of(best[1], J)
if __name__ == "__main__":
    out = {}; Js = [-1500, -500, 0, 500, 1000, 1500, 2000, 2500, 2845, 2900]
    out["J_only_sweep_from_C"] = [dict(J=J, objective=obj({**thC, "J": J}), **metrics({**thC, "J": J})) for J in range(-1500, 2901, 250)]
    out["J_only_sweep_from_B"] = [dict(J=J, objective=obj({**thB, "J": J}), **metrics({**thB, "J": J})) for J in range(-1500, 2901, 250)]
    out["C_opt_with_J0"] = dict(objective=obj({**thC, "J": 0.0}), **metrics({**thC, "J": 0.0}))
    jobs = [(J, s) for J in Js for s in (thC, thB)]
    with Pool(2) as p: res = p.map(refit, jobs)
    prof = {}
    for J, f, th in res:
        if J not in prof or f < prof[J][0]: prof[J] = (f, th)
    out["profile"] = [dict(J=J, objective=prof[J][0], theta=prof[J][1], **metrics(prof[J][1])) for J in Js]
    json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)
    for e in out["profile"]: print("J=%6.0f obj=%9.2f lines0.1 %s widom %s" % (e["J"], e["objective"], {k: round(v, 1) for k, v in e["lines_0p1"].items()}, np.round(e["widom_diff"], 1)))
