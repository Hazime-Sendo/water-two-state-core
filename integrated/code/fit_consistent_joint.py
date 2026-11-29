"""Fit C: consistent model fitted to TMD + IAPWS-95 stable-region data (as fit B) + the three literature reference temperatures
(Widom-type maximum of |dx/dT| at 229 K/0.1 MPa, 227 K/13 MPa, 223 K/50 MPa; sigma 0.3 K). The reference temperatures are therefore
IN-SAMPLE here (as in the historical baseline). Bounded optimisation (DE with bounds + bounded Powell polish); dCp0 >= 0."""
import sys, json, time, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, sys.argv[1] + "/code"); sys.path.insert(0, sys.argv[2] + "/validation")
from consistent_model import Model, NAMES, M
import fit_consistent_stable as fb
from fit_consistent import tmd_vec, T_REF
from scipy.optimize import differential_evolution, minimize
BOUNDS = [(-2e4, 0), (-80, 0), (0, 400), (-3e-3, 3e-3), (-3e-3, 3e-3), (-1e-3, 3e-3), (-1e-5, 1e-5), (-1e-3, 3e-3), (-1e-5, 1e-5)]
REF = [(0.1, 229.0), (13.0, 227.0), (50.0, 223.0)]; TW = np.arange(190.0, 320.0001, 0.05)
def widom_vec(m):
    out = []
    for P, _ in REF:
        f = np.abs((m.x(TW + 0.01, P) - m.x(TW - 0.01, P)) / 0.02); i = int(np.argmax(f))
        if i in (0, len(TW) - 1): return None
        d = 0.5 * (f[i-1] - f[i+1]) / (f[i-1] - 2*f[i] + f[i+1]); out.append(TW[i] + 0.05 * d)
    return np.array(out)
def J(th):
    j, pen = fb.parts(th)
    if j >= 1e9: return 1e9
    w = widom_vec(Model(th))
    if w is None: return 1e9
    return j + pen + float(np.sum(((w - np.array([t for _, t in REF])) / 0.3) ** 2))
if __name__ == "__main__":
    out = []; t0 = time.time()
    for s in range(int(sys.argv[3])):
        r = differential_evolution(J, BOUNDS, seed=300 + s, popsize=12, maxiter=int(sys.argv[4]), tol=1e-10, polish=False, init="sobol")
        sc = np.array([max(abs(b[0]), abs(b[1])) for b in BOUNDS]); lo = np.array([b[0] for b in BOUNDS]) / sc; hi = np.array([b[1] for b in BOUNDS]) / sc
        r2 = minimize(lambda u: J(u * sc), np.clip(r.x / sc, lo, hi), method="Powell", bounds=list(zip(lo, hi)), options=dict(maxiter=20000, xtol=1e-10, ftol=1e-12))
        th = r2.x * sc if r2.fun < r.fun else r.x
        out.append(dict(seed=300 + s, theta=dict(zip(NAMES, map(float, th))), J=float(J(th))))
        print("seed %d: J=%.1f  (%.0fs)" % (300 + s, out[-1]["J"], time.time() - t0), flush=True)
    json.dump(out, open(sys.argv[5], "w"), indent=1)
