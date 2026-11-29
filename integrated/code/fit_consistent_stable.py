"""Fit B: consistent model fitted to IAPWS-95 data in the *stable/mildly metastable* region only
(T = 255-300 K, P = 0.1, 25, 50, 75, 100 MPa: rho, Cp, kappa_T, speed of sound) plus the 11-point TMD line.
Anything below 255 K (kappa_T / Cp / c extrema, Widom maxima, literature reference temperatures) is OUT-OF-SAMPLE.
J = sum ((model-ref)/sigma)^2 with sigma: rho 0.1 %, Cp 1 %, kappa_T 1 %, w 1 %, TMD 0.1 K; plus stability penalty."""
import sys, json, time, numpy as np, warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, sys.argv[1] + "/code"); sys.path.insert(0, sys.argv[2] + "/validation")
from consistent_model import Model, NAMES, M
from fit_consistent import BOUNDS, tmd_vec, P_T, T_REF, TT, PP
from scipy.optimize import differential_evolution, minimize
from iapws import IAPWS95
Tf = np.arange(255.0, 300.1, 5.0); Pf = np.array([0.1, 25, 50, 75, 100.0]); TF, PF = np.meshgrid(Tf, Pf, indexing="ij")
ref = {k: np.zeros(TF.shape) for k in ("rho", "cp", "kT", "w")}
for i in range(TF.shape[0]):
    for j in range(TF.shape[1]):
        s = IAPWS95(T=TF[i, j], P=PF[i, j]); ref["rho"][i, j] = s.rho; ref["cp"][i, j] = s.cp; ref["kT"][i, j] = s.kappa; ref["w"][i, j] = s.w
def parts(th):
    try:
        m = Model(th); t = tmd_vec(m)
        if t is None or not np.all(np.isfinite(t)): return 1e9, 0.0
        rho = m.rho(TF, PF) * 1e3; cp = m.Cp(TF, PF) / M; kT = m.kT(TF, PF); w = m.sound_speed_ms(TF, PF)
        if not np.all(np.isfinite(w)): return 1e9, 0.0
        e = lambda a, b, s: np.sum(((a - b) / b / s) ** 2)
        J = e(rho, ref["rho"], 1e-3) + e(cp, ref["cp"], 1e-2) + e(kT, ref["kT"], 1e-2) + e(w, ref["w"], 1e-2) + np.sum(((t - T_REF) / 0.1) ** 2)
        kt, cpg, ks = m.kT(TT, PP), m.Cp(TT, PP), m.kS(TT, PP)
        if not (np.all(np.isfinite(kt)) and np.all(np.isfinite(ks))): return 1e9, 0.0
        pen = 1e3 * float(np.sum(np.minimum(kt, 0) ** 2) * 1e8 + np.sum(np.minimum(ks, 0) ** 2) * 1e8 + np.sum(np.minimum(cpg, 0) ** 2))
        return float(J), pen
    except Exception:
        return 1e9, 0.0
Jf = lambda th: sum(parts(th))
if __name__ == "__main__":
    out = []; t0 = time.time()
    for s in range(int(sys.argv[3])):
        r = differential_evolution(Jf, BOUNDS, seed=200 + s, popsize=12, maxiter=int(sys.argv[4]), tol=1e-10, polish=False, init="sobol")
        sc = np.array([max(abs(b[0]), abs(b[1])) for b in BOUNDS])
        r2 = minimize(lambda u: Jf(u * sc), r.x / sc, method="Nelder-Mead", options=dict(maxiter=8000, maxfev=8000, xatol=1e-10, fatol=1e-12, adaptive=True))
        th = r2.x * sc; J, pen = parts(th); m = Model(th); t = tmd_vec(m)
        out.append(dict(seed=200 + s, theta=dict(zip(NAMES, map(float, th))), J=J, penalty=pen, tmd_rms=float(np.sqrt(np.mean((t - T_REF) ** 2)))))
        print("seed %d: J=%.1f pen %.2g TMD RMS %.3f K (%.0fs)" % (200 + s, J, pen, out[-1]["tmd_rms"], time.time() - t0), flush=True)
    json.dump(out, open(sys.argv[5], "w"), indent=1)
