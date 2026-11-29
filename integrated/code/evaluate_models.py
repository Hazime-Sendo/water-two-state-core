"""Evaluate Baseline and the consistent-model fits on common metrics (no refitting)."""
import sys, json, numpy as np
sys.path.insert(0, sys.argv[1] + "/code"); sys.path.insert(0, sys.argv[2] + "/validation"); sys.path.insert(0, sys.argv[2] + "/src")
from consistent_model import Model, NAMES, M
import common
from iapws import IAPWS95
import warnings; warnings.filterwarnings("ignore")
TS = np.arange(180.0, 320.0001, 0.05)
def refine(T, v, i):
    d = 0.5 * (v[i-1] - v[i+1]) / (v[i-1] - 2*v[i] + v[i+1]); return T[i] + (T[1]-T[0]) * d
def ext(f, P, lo, hi, mode):
    T = TS[(TS >= lo) & (TS <= hi)]; v = np.asarray(f(T, P), float); v = np.where(np.isfinite(v), v, -np.inf if mode == "max" else np.inf)
    i = int(np.argmax(v) if mode == "max" else np.argmin(v))
    return np.nan if i in (0, len(T)-1) else refine(T, v, i)
def lines(m, P):
    return (ext(m.rho, P, 230, 300, "max"), ext(m.kT, P, 185, 260, "max"), ext(m.Cp, P, 185, 260, "max"), ext(m.c_arb, P, 180, 260, "min"))
def widom(m, P):
    f = lambda T, P_: np.abs((m.x(T + 0.01, P_) - m.x(T - 0.01, P_)) / 0.02)
    return ext(f, P, 190, 320, "max")
def abs_metrics(m, rho_scale=1000.0, cp_conv=1.0):
    dr, dc = [], []
    for T in (260., 270., 280., 290.):
        for P in (0.1, 50., 100.):
            s = IAPWS95(T=T, P=P); dr.append(100 * (float(m.rho(T, P)) * rho_scale - s.rho) / s.rho)
            dc.append(100 * (float(m.Cp(T, P)) * cp_conv - s.cp) / s.cp)
    return float(np.sqrt(np.mean(np.square(dr)))), float(np.sqrt(np.mean(np.square(dc))))
def stability(m):
    T = np.linspace(200, 320, 241); P = np.linspace(0, 100, 101); TT, PP = np.meshgrid(T, P, indexing="ij")
    kt, cp, ks = m.kT(TT, PP), m.Cp(TT, PP), m.kS(TT, PP)
    return int(np.sum(kt <= 0)), int(np.sum(cp <= 0)), int(np.sum(ks <= 0)), int(kt.size)
PS = [0.1, 25, 50, 75, 100]; REF = [(0.1, 229.0), (13.0, 227.0), (50.0, 223.0)]
def tmd_rms(m):
    t = np.array([ext(m.rho, p, 230, 300, "max") for p in common.PRESSURES_TMD]); r = np.array([common.iapws_tmd(p) for p in common.PRESSURES_TMD])
    return float(np.sqrt(np.mean((t - r) ** 2)))

class Base:  # wrapper around frozen baseline module (vectorised via np.vectorize)
    def __init__(self):
        import model_final as b; self.b = b
        v = lambda f: np.vectorize(f, otypes=[float])
        self.rho, self.Cp, self.kT = v(b.rho), v(b.Cp), v(b.kappa_T); self.kS = v(b.kappa_S); self.x = v(b.x_fraction)
        self.c_arb = v(lambda T, P: b.sound_speed(T, P))
        self.Cp_scale = 1.0

if __name__ == "__main__":
    res = {}
    mb = Base(); b = {}
    b["tmd_rms"] = tmd_rms(mb); b["widom_diff"] = [widom(mb, P) - T for P, T in REF]
    b["rho_rms_pct"], b["cp_rms_pct"] = abs_metrics(mb); b["lines"] = {P: lines(mb, P) for P in PS}
    res["baseline"] = b
    fits = json.load(open(sys.argv[3])); res["fits"] = []
    for f in fits:
        m = Model([f["theta"][n] for n in NAMES]); e = dict(seed=f["seed"], theta=f["theta"])
        e["tmd_rms"] = tmd_rms(m); e["widom_T"] = [widom(m, P) for P, _ in REF]; e["widom_diff"] = [w - T for w, (_, T) in zip(e["widom_T"], REF)]
        # Cp: model Cp is J/(mol K); IAPWS cp is kJ/(kg K): convert model to kJ/(kg K) = Cp/M
        e["rho_rms_pct"], e["cp_rms_pct"] = abs_metrics(m, rho_scale=1000.0, cp_conv=1.0 / M)
        e["lines"] = {P: lines(m, P) for P in PS}; e["stab_nonpos(kT,Cp,kS,N)"] = stability(m)
        res["fits"].append(e)
        print("seed %d TMD %.4f | rho %.2f%% Cp %.1f%% | Widom diffs %s | lines@0.1: %s | non-pos %s" % (e["seed"], e["tmd_rms"], e["rho_rms_pct"], e["cp_rms_pct"], np.round(e["widom_diff"], 1), np.round(e["lines"][0.1], 1), e["stab_nonpos(kT,Cp,kS,N)"]), flush=True)
    print("BASE TMD %.3f rho %.2f%% Cp %.2f%% Widom %s lines@0.1 %s" % (b["tmd_rms"], b["rho_rms_pct"], b["cp_rms_pct"], np.round(b["widom_diff"], 2), np.round(b["lines"][0.1], 1)))
    json.dump(res, open(sys.argv[4], "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
