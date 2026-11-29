"""Common evaluation of Models A (baseline), B (ideal-mixing consistent) and C (+J) -- no refitting. usage: eval_abc.py <ws> <baseline_frozen> <out>"""
import sys, json, glob, numpy as np, warnings; warnings.filterwarnings("ignore")
W, BF, OUT = sys.argv[1:4]
sys.path.insert(0, W + "/code"); sys.path.insert(0, BF + "/validation"); sys.path.insert(0, BF + "/src")
import evaluate_models as ev, fit_consistent_stable as fb
from model_c import ModelC, NAMES, all_roots, _f
from consistent_model import M
R = 8.314
def stable_rms(m, base=False):
    if base:   # Model A: Cp in J/(g K) (= kJ/(kg K)); sound speed in (MPa cm^3/g)^(1/2) -> m/s factor sqrt(1e6/1e3)=31.6228
        rho = m.rho(fb.TF, fb.PF) * 1e3; cp = m.Cp(fb.TF, fb.PF); kT = m.kT(fb.TF, fb.PF); w = 31.6227766 * m.c_arb(fb.TF, fb.PF)
    else:
        rho = m.rho(fb.TF, fb.PF) * 1e3; cp = m.Cp(fb.TF, fb.PF) / M; kT = m.kT(fb.TF, fb.PF); w = m.sound_speed_ms(fb.TF, fb.PF)
    r = lambda a, b: float(100 * np.sqrt(np.nanmean(((a - b) / b) ** 2)))
    return dict(rho=r(rho, fb.ref["rho"]), cp=r(cp, fb.ref["cp"]), kT=r(kT, fb.ref["kT"]), w=r(w, fb.ref["w"]))
def convexity(th, m):
    """equilibrium-selection / non-convexity audit on T 180-320 K, P 0-100 MPa"""
    J = th[-1]; Tg = np.linspace(180, 320, 29); Pg = np.linspace(0, 100, 11); nroots = []; gxx_min = np.inf
    for T in Tg:
        for P in Pg:
            roots, xg, G, Gxx = all_roots(T, P, tuple(th), n=4001); nroots.append(len(roots)); gxx_min = min(gxx_min, min(Gxx) if Gxx else np.inf)
            if len(roots) == 1 and abs(xg - float(m.x(T, P))) > 2e-3: nroots.append(99)
    return dict(J=J, two_RT_min=2 * R * 180.0, J_below_2RT=bool(J < 2 * R * 180.0), max_stationary_points=int(max(nroots)), min_Gxx=float(gxx_min))
def hess(m):
    T = np.array([200., 230., 260., 290.]); P = np.array([0.1, 30., 60., 100.]); l, r = m.hessian_check(*np.meshgrid(T, P)); return float(np.max(np.abs(l - r) / np.abs(r)))
def metrics(m, th=None):
    d = dict(tmd_rms=ev.tmd_rms(m), widom_diff=[ev.widom(m, P) - T for P, T in ev.REF], lines={str(P): [float(v) for v in ev.lines(m, P)] for P in ev.PS})
    d["stable_rms_pct"] = stable_rms(m, base=(th is None))
    d["abs_rho_cp_pct"] = ev.abs_metrics(m, rho_scale=1000.0, cp_conv=(1.0 / M if th is not None else 1.0)); d["nonpos_kT_Cp_kS_N"] = ev.stability(m)
    return d
if __name__ == "__main__":
    res = {}; mb = ev.Base(); a = metrics(mb); res["A_baseline"] = a
    for f in sorted(glob.glob(W + "/results/abc_*_*.json")):
        for e in json.load(open(f)):
            th = [e["theta"][n] for n in NAMES]; m = ModelC(th); d = metrics(m, th); d.update(model=e["model"], config=e["config"], seed=e["seed"], J_obj=e["J"], theta=e["theta"], hessian_max_rel_err=hess(m), convexity=convexity(th, m))
            res.setdefault("%s_%s" % (e["model"], e["config"]), []).append(d)
            print(e["model"], e["config"], e["seed"], "Jobj %.1f TMD %.3f widom %s Jparam %.0f lines0.1 %s" % (e["J"], d["tmd_rms"], np.round(d["widom_diff"], 1), th[-1], np.round(d["lines"]["0.1"], 1)), flush=True)
    json.dump(res, open(OUT, "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
