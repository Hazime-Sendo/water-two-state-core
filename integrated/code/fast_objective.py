"""Fast re-implementation (TSTE, NumPy only) of the stable-region fit objective used for Models B/C (configuration S):
sum of squared normalised residuals of rho, Cp, kappa_T, w on the 10x5 grid (sigma 0.1,1,1,1 %), TMD at 11 pressures (0.1 K), plus the positivity penalty on a 17x11 grid."""
import sys, json, numpy as np
from tste import TSTE, M, NAMES
sys.path.insert(0, sys.argv[1] if False else ".")
def build(pkg):
    sys.path.insert(0, pkg + "/baseline_frozen/validation"); import common; from iapws import IAPWS95
    Tf = np.arange(255.0, 300.1, 5.0); Pf = np.array([0.1, 25, 50, 75, 100.0]); TF, PF = np.meshgrid(Tf, Pf, indexing="ij")
    ref = {k: np.zeros(TF.shape) for k in ("rho", "cp", "kT", "w")}
    for i in range(TF.shape[0]):
        for j in range(TF.shape[1]):
            s = IAPWS95(T=TF[i, j], P=PF[i, j]); ref["rho"][i, j] = s.rho; ref["cp"][i, j] = s.cp; ref["kT"][i, j] = s.kappa; ref["w"][i, j] = s.w
    Pt = np.array(common.PRESSURES_TMD); Tr = np.array([common.iapws_tmd(p) for p in Pt]); TS = np.arange(225.0, 300.0001, 0.1)
    TG, PG = np.meshgrid(np.linspace(220, 300, 17), np.linspace(0, 100, 11), indexing="ij")
    def objective(th):
        m = TSTE(th); r = m.evaluate(TF, PF)
        if not np.all(np.isfinite(r["sound_speed"])): return 1e9
        rho = m.evaluate(TS[None, :], Pt[:, None])["rho"]; i = np.argmax(rho, axis=1)
        if np.any(i == 0) or np.any(i == len(TS) - 1): return 1e9
        a, b, c = rho[np.arange(len(Pt)), i - 1], rho[np.arange(len(Pt)), i], rho[np.arange(len(Pt)), i + 1]; t = TS[i] + 0.1 * 0.5 * (a - c) / (a - 2 * b + c)
        e = lambda x, y, s: np.sum(((x - y) / y / s) ** 2)
        J = e(r["rho"] * 1e3, ref["rho"], 1e-3) + e(r["Cp"] / M, ref["cp"], 1e-2) + e(r["kappa_T"], ref["kT"], 1e-2) + e(r["sound_speed"], ref["w"], 1e-2) + np.sum(((t - Tr) / 0.1) ** 2)
        g = m.evaluate(TG, PG)
        if not (np.all(np.isfinite(g["kappa_T"])) and np.all(np.isfinite(g["kappa_S"]))): return 1e9
        pen = 1e3 * float(np.sum(np.minimum(g["kappa_T"], 0) ** 2) * 1e8 + np.sum(np.minimum(g["kappa_S"], 0) ** 2) * 1e8 + np.sum(np.minimum(g["Cp"], 0) ** 2))
        return float(J + pen)
    return objective
