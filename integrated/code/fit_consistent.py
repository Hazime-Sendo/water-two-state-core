"""Fit of the consistent model to the IAPWS-95 TMD line ONLY (11 pressures). Literature reference temperatures are NOT used.
Penalty keeps kappa_T, Cp, kappa_S > 0 on a 17x11 grid. Differential evolution (several seeds) + Nelder-Mead polish."""
import sys, json, time, numpy as np
sys.path.insert(0, sys.argv[1] + "/code"); sys.path.insert(0, sys.argv[2] + "/validation")
from consistent_model import Model, NAMES
from scipy.optimize import differential_evolution, minimize
from common import iapws_tmd, PRESSURES_TMD
P_T = np.array(PRESSURES_TMD, float); T_REF = np.array([iapws_tmd(p) for p in P_T])
BOUNDS = [(-2e4, 0), (-80, 0), (0, 300), (-5e-4, 1e-3), (0, 6e-4), (1e-4, 2e-3), (0, 5e-6), (-5e-4, 1e-3), (0, 1e-6)]
TG = np.linspace(220, 300, 17); PG = np.linspace(0, 100, 11); TT, PP = np.meshgrid(TG, PG, indexing="ij")
TS = np.arange(225.0, 300.0001, 0.1)

def tmd_vec(m):
    rho = m.rho(TS[None, :], P_T[:, None]); i = np.argmax(rho, axis=1)
    if np.any(i == 0) or np.any(i == len(TS) - 1): return None
    r0, r1, r2 = rho[np.arange(len(P_T)), i - 1], rho[np.arange(len(P_T)), i], rho[np.arange(len(P_T)), i + 1]
    d = 0.5 * (r0 - r2) / (r0 - 2 * r1 + r2)
    return TS[i] + 0.1 * d

def parts(th):
    try:
        m = Model(th); t = tmd_vec(m)
        if t is None or not np.all(np.isfinite(t)): return 1e9, 0.0
        sse = float(np.sum((t - T_REF) ** 2))
        kt, cp, ks = m.kT(TT, PP), m.Cp(TT, PP), m.kS(TT, PP)
        if not (np.all(np.isfinite(kt)) and np.all(np.isfinite(cp)) and np.all(np.isfinite(ks))): return 1e9, 0.0
        pen = 1e3 * float(np.sum(np.minimum(kt, 0) ** 2) * 1e8 + np.sum(np.minimum(ks, 0) ** 2) * 1e8 + np.sum(np.minimum(cp, 0) ** 2))
        return sse, pen
    except Exception:
        return 1e9, 0.0
J = lambda th: sum(parts(th))

if __name__ == "__main__":
    out = []; nseed = int(sys.argv[3]); t0 = time.time()
    for s in range(nseed):
        r = differential_evolution(J, BOUNDS, seed=100 + s, popsize=12, maxiter=int(sys.argv[4]), tol=1e-10, polish=False, init="sobol")
        sc = np.array([max(abs(b[0]), abs(b[1])) for b in BOUNDS])
        r2 = minimize(lambda u: J(u * sc), r.x / sc, method="Nelder-Mead", options=dict(maxiter=6000, maxfev=6000, xatol=1e-10, fatol=1e-12, adaptive=True))
        th = r2.x * sc; sse, pen = parts(th)
        out.append(dict(seed=100 + s, theta=dict(zip(NAMES, map(float, th))), tmd_rms=float(np.sqrt(sse / len(P_T))), penalty=pen, J=sse + pen))
        print("seed %d: TMD RMS %.4f K  penalty %.3g  (%.0fs)" % (100 + s, out[-1]["tmd_rms"], pen, time.time() - t0), flush=True)
    json.dump(out, open(sys.argv[5], "w"), indent=1)
