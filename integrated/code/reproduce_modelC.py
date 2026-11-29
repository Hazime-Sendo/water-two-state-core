"""reproduction of the Model C (S) headline numbers from FIXED parameters, using only tste/tste.py (hand-derived analytic formulas, NumPy only)
and IAPWS-95 (iapws package). No SymPy, no optimisation. usage: python reproduce_modelC.py <pkg_dir> <out.json>"""
import sys, json, platform, numpy as np
pkg = sys.argv[1]; sys.path.insert(0, pkg + "/tste"); sys.path.insert(0, pkg + "/baseline_frozen/validation")
import importlib.util
from tste import TSTE, M, NAMES
import common; from iapws import IAPWS95
th = min(json.load(open(pkg + "/results/abc_C_S.json")), key=lambda e: e["J"])["theta"]; m = TSTE(th)
Tf = np.arange(255.0, 300.1, 5.0); Pf = np.array([0.1, 25, 50, 75, 100.0]); TF, PF = np.meshgrid(Tf, Pf, indexing="ij")
ref = {k: np.zeros(TF.shape) for k in ("rho", "cp", "kT", "w")}
for i in range(TF.shape[0]):
    for j in range(TF.shape[1]):
        s = IAPWS95(T=TF[i, j], P=PF[i, j]); ref["rho"][i, j] = s.rho; ref["cp"][i, j] = s.cp; ref["kT"][i, j] = s.kappa; ref["w"][i, j] = s.w
r = m.evaluate(TF, PF); rel = lambda a, b: float(100 * np.sqrt(np.mean(((a - b) / b) ** 2)))
out = dict(python=platform.python_version(), numpy=np.__version__, J=th["J"])
out["rms_pct"] = dict(rho=rel(r["rho"] * 1e3, ref["rho"]), cp=rel(r["Cp"] / M, ref["cp"]), kT=rel(r["kappa_T"], ref["kT"]), w=rel(r["sound_speed"], ref["w"]))
Pt = np.array(common.PRESSURES_TMD); Tref_ = np.array([common.iapws_tmd(p) for p in Pt]); tmd = np.array([m.find_lines(p, "rho", 225, 300, 7501) for p in Pt])
out["tmd_rms_K"] = float(np.sqrt(np.mean((tmd - Tref_) ** 2)))
sig = lambda a, b, s: float(np.sum(((a - b) / b / s) ** 2))
out["objective_without_penalty"] = sig(r["rho"] * 1e3, ref["rho"], 1e-3) + sig(r["Cp"] / M, ref["cp"], 1e-2) + sig(r["kappa_T"], ref["kT"], 1e-2) + sig(r["sound_speed"], ref["w"], 1e-2) + float(np.sum(((tmd - Tref_) / 0.1) ** 2))
out["lines"] = {str(P): {k: float(m.find_lines(P, k)) for k in ("rho", "kappa_T", "Cp", "c", "widom")} for P in (0.1, 25, 50, 75, 100)}
out["widom_diff_K"] = [float(m.find_lines(P, "widom") - t) for P, t in ((0.1, 229.0), (13.0, 227.0), (50.0, 223.0))]
Tg, Pg = np.meshgrid(np.linspace(200, 320, 241), np.linspace(0, 100, 101), indexing="ij"); g = m.evaluate(Tg, Pg)
out["grid_points"] = int(Tg.size); out["nonpositive_kT_Cp_kS"] = [int(np.sum(g[k] <= 0)) for k in ("kappa_T", "Cp", "kappa_S")]
out["hessian_max_rel_err"] = float(np.max(np.abs(g["det_hessian"] - g["hessian_rhs"]) / np.abs(g["hessian_rhs"]))); out["min_Gxx"] = float(np.min(g["Gxx"]))
# Maxwell relation by finite differences of G_eq computed from the same formulas (dV/dT|_P vs -dS/dP|_T)
T0, P0, h = 250.0, 50.0, 1e-3; Vp = m.evaluate(T0 + h, P0)["V"]; Vm = m.evaluate(T0 - h, P0)["V"]; Sp = m.evaluate(T0, P0 + h)["S"]; Sm = m.evaluate(T0, P0 - h)["S"]
out["maxwell_dVdT_vs_minus_dSdP"] = [float((Vp - Vm) / (2 * h)), float(-(Sp - Sm) / (2 * h))]
# independent route for kappa_T and Cp: numerical derivatives of V and S (not of the analytic second derivatives)
Pp = m.evaluate(T0, P0 + 0.01)["V"]; Pm = m.evaluate(T0, P0 - 0.01)["V"]; V0 = m.evaluate(T0, P0)["V"]
Sb = m.evaluate(T0 + h, P0)["S"]; Sa = m.evaluate(T0 - h, P0)["S"]
out["kappa_T_analytic_vs_FD"] = [float(m.evaluate(T0, P0)["kappa_T"]), float(-(Pp - Pm) / 0.02 / V0)]; out["Cp_analytic_vs_FD"] = [float(m.evaluate(T0, P0)["Cp"]), float(T0 * (Sb - Sa) / (2 * h))]
json.dump(out, open(sys.argv[2], "w"), indent=1); print(json.dumps(out, indent=1))
