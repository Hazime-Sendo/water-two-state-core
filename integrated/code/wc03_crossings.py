"""geometry of Model C lines: crossing of the Cp-max and c-min lines (F(P)=T_Cp(P)-T_c(P)=0), approach of Cp-max and kappa_T-max lines, order changes,
pressure dependence, transversality (slope difference), and limited robustness (random parameter perturbations; J / parameter changes of the profile solutions).
Line temperatures are LOCAL window extrema (tste.WINDOWS), refined by parabolic interpolation on a 0.05 K grid and then by a golden-section search on the same function."""
import sys, json, numpy as np, warnings; warnings.filterwarnings("ignore")
pkg = sys.argv[1]; sys.path.insert(0, pkg + "/tste")
from tste import TSTE, NAMES
from scipy.optimize import brentq, minimize_scalar
def line(m, P, kind):
    lo, hi = TSTE.WINDOWS[kind]; T = np.linspace(lo, hi, int((hi - lo) / 0.05) + 1)
    if kind == "widom": f = lambda t: abs(float(m.equilibrium_x(t + 0.005, P) - m.equilibrium_x(t - 0.005, P))) / 0.01; sg = -1
    else:
        key = {"rho": "rho", "kappa_T": "kappa_T", "Cp": "Cp", "c": "sound_speed"}[kind]; f = lambda t: float(m.evaluate(t, P)[key]); sg = -1 if kind != "c" else 1
    r = m.evaluate(T, P) if kind != "widom" else None
    if kind == "widom": v = np.abs(m.equilibrium_x(T + 0.005, P) - m.equilibrium_x(T - 0.005, P))
    else: v = r[key]
    v = np.where(np.isfinite(v), v, -sg * np.inf) * (-sg); i = int(np.argmax(v))
    if i in (0, len(T) - 1): return np.nan
    res = minimize_scalar(lambda t: sg * f(t), bounds=(T[i - 1], T[i + 1]), method="bounded", options=dict(xatol=1e-7)); return float(res.x)
def analyse(th, tag):
    m = TSTE(th); d = {}
    Pg = np.arange(0.1, 100.01, 2.0); Pg[0] = 0.1; Tcp = np.array([line(m, P, "Cp") for P in Pg]); Tc = np.array([line(m, P, "c") for P in Pg]); Tk = np.array([line(m, P, "kappa_T") for P in Pg]); Tw = np.array([line(m, P, "widom") for P in Pg])
    d["P"] = Pg.tolist(); d["T_Cp"] = Tcp.tolist(); d["T_c"] = Tc.tolist(); d["T_kT"] = Tk.tolist(); d["T_widom"] = Tw.tolist()
    F = Tcp - Tc; idx = np.where(np.isfinite(F[:-1]) & np.isfinite(F[1:]) & (np.sign(F[:-1]) != np.sign(F[1:])))[0]
    d["crossings_Cp_c"] = []
    for i in idx:
        Pc = brentq(lambda P: line(m, P, "Cp") - line(m, P, "c"), Pg[i], Pg[i + 1], xtol=1e-6); Tcr = line(m, Pc, "Cp"); h = 0.25
        sCp = (line(m, Pc + h, "Cp") - line(m, Pc - h, "Cp")) / (2 * h); sc = (line(m, Pc + h, "c") - line(m, Pc - h, "c")) / (2 * h)
        d["crossings_Cp_c"].append(dict(P=float(Pc), T=float(Tcr), slope_Cp=float(sCp), slope_c=float(sc), slope_diff=float(sCp - sc), transversal=bool(abs(sCp - sc) > 0.05)))
    G = Tcp - Tk; ok = np.isfinite(G); j = int(np.nanargmin(np.where(ok, G, np.inf))); d["min_gap_Cp_kT"] = dict(P=float(Pg[j]), gap_K=float(G[j])); d["gap_Cp_kT_at_0.1_and_100"] = [float(G[0]), float(G[-1])] if ok[0] and ok[-1] else None
    d["order_at_0.1"] = [k for k, _ in sorted((("TMD", np.nan), ("Cp", Tcp[0]), ("c", Tc[0]), ("kT", Tk[0])), key=lambda x: -(x[1] if np.isfinite(x[1]) else 1e9))]
    d["order_at_100"] = [k for k, _ in sorted((("Cp", Tcp[-1]), ("c", Tc[-1]), ("kT", Tk[-1])), key=lambda x: -x[1])]
    d["slopes_K_per_MPa"] = {k: float((v[-1] - v[0]) / (Pg[-1] - Pg[0])) for k, v in (("Cp", Tcp), ("c", Tc), ("kT", Tk), ("widom", Tw))}
    return d
if __name__ == "__main__":
    thC = min(json.load(open(pkg + "/results/abc_C_S.json")), key=lambda e: e["J"])["theta"]; out = {"model_C_S": analyse(thC, "C_S")}
    for e in out["model_C_S"]["crossings_Cp_c"]: print("crossing Cp-c: P=%.3f MPa T=%.3f K slopes %.4f vs %.4f diff %.4f transversal=%s" % (e["P"], e["T"], e["slope_Cp"], e["slope_c"], e["slope_diff"], e["transversal"]))
    print("min gap Cp-kT:", out["model_C_S"]["min_gap_Cp_kT"], "gaps(0.1,100):", out["model_C_S"]["gap_Cp_kT_at_0.1_and_100"]); print(out["model_C_S"]["order_at_0.1"], out["model_C_S"]["order_at_100"], out["model_C_S"]["slopes_K_per_MPa"])
    rng = np.random.default_rng(20261129); rob = []
    for s in range(60):
        th = {k: v * (1 + 0.005 * rng.standard_normal()) for k, v in thC.items()}
        a = analyse(th, "pert") if False else None
        m = TSTE(th); Pg = np.array([0.1, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100.0]); F = np.array([line(m, P, "Cp") - line(m, P, "c") for P in Pg])
        cr = [float(brentq(lambda P: line(m, P, "Cp") - line(m, P, "c"), Pg[i], Pg[i + 1], xtol=1e-4)) for i in range(len(Pg) - 1) if np.isfinite(F[i]) and np.isfinite(F[i + 1]) and np.sign(F[i]) != np.sign(F[i + 1])]
        gap = float(line(m, 100.0, "Cp") - line(m, 100.0, "kappa_T")) if np.isfinite(line(m, 100.0, "Cp")) and np.isfinite(line(m, 100.0, "kappa_T")) else np.nan
        rob.append(dict(crossings=cr, gap_Cp_kT_100=gap))
    n1 = sum(1 for r in rob if len(r["crossings"]) == 1); Pcs = [r["crossings"][0] for r in rob if len(r["crossings"]) == 1]
    out["robustness_0p5pct_param_perturbation"] = dict(n=60, n_with_exactly_one_crossing=n1, crossing_P_mean=float(np.mean(Pcs)) if Pcs else None, crossing_P_sd=float(np.std(Pcs)) if Pcs else None, crossing_P_min=float(min(Pcs)) if Pcs else None, crossing_P_max=float(max(Pcs)) if Pcs else None,
        gap_Cp_kT_100_mean=float(np.nanmean([r["gap_Cp_kT_100"] for r in rob])), gap_Cp_kT_100_sd=float(np.nanstd([r["gap_Cp_kT_100"] for r in rob])), n_gap_positive=int(sum(1 for r in rob if r["gap_Cp_kT_100"] > 0)))
    print(out["robustness_0p5pct_param_perturbation"])
    json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)
