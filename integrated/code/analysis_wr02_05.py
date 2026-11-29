"""W-R02 (implicit-function slopes), W-R03 (kappa_S<0 diagnosis, baseline), W-R04 (sensitivity SVD), W-R05 (Fisher rank) -- baseline model.
Usage: python analysis_wr02_05.py <workspace> <outjson>"""
import sys, json, numpy as np, warnings; warnings.filterwarnings("ignore")
W = sys.argv[1]; sys.path.insert(0, W + "/code"); sys.path.insert(0, W + "/baseline_frozen/src")
import certify_baseline as cb
from flint import arb, ctx
import model_final as b
from scipy.optimize import minimize_scalar
out = {}
# ---------------- W-R02 ----------------
ctx.prec = 160
LN = {k: v for k, v in cb.LINES.items()}
def root(f, P, T0, h=1.0):
    Pa = arb(str(P)); lo, hi = T0 - h, T0 + h
    for _ in range(50):
        m = 0.5 * (lo + hi); g = cb.ser(f, None, Pa, arb(m))[1]
        if g > 0: lo = m
        else: hi = m
    return 0.5 * (lo + hi)
T0s = {"TMD": 275.9, "kT": 224.4, "Cp": 228.2, "c": 206.7}
rows = []
def c(f, P, T):
    return cb.ser(f, None, arb(repr(float(P))), arb(T))
for nm, (f, *_r) in LN.items():
    T = T0s[nm]; P_list = [0.1, 25, 50, 75, 100]; Tr = {}
    for P in P_list:
        T = root(f, P, T if P == 0.1 else T - 4.0, 8.0); Tr[P] = T
    for P in P_list:
        T = Tr[P]; s0 = c(f, P, T)
        F_T = 2 * float(s0[2].mid()); F_TT = 6 * float(s0[3].mid())      # F = df/dT ; F_T = second T-derivative ; F_TT = third
        h = 0.5; Pm, Pp = (P - h, P + h) if P - h >= 0.5 else (P, P + 2 * h)
        sm, sp_ = c(f, Pm, T), c(f, Pp, T); mid_ = c(f, 0.5 * (Pm + Pp), T)
        F1 = lambda q: float(q[1].mid()); F2 = lambda q: 2 * float(q[2].mid())
        dPP = Pp - Pm
        F_P = (F1(sp_) - F1(sm)) / dPP; F_TP = (F2(sp_) - F2(sm)) / dPP; F_PP = (F1(sp_) - 2 * F1(mid_) + F1(sm)) / (dPP / 2) ** 2
        slope = -F_P / F_T; curv = -(F_PP + 2 * F_TP * slope + F_TT * slope ** 2) / F_T
        d = 1.0; Tp = root(f, P + d, T, 3.0); Tm_ = root(f, P - d if P - d >= 0 else 0.0, T, 3.0); dd = d + (d if P - d >= 0 else P)
        tr = (Tp - Tm_) / dd; Tc = root(f, P, T, 3.0)
        curv_tr = (Tp - 2 * Tc + Tm_) / d ** 2 if P - d >= 0 else float("nan")
        rows.append(dict(line=nm, P=P, T=T, F_T=F_T, dTdP_implicit=slope, dTdP_tracked=tr, abs_diff=abs(slope - tr), d2TdP2_implicit=curv, d2TdP2_tracked=curv_tr, max_or_min_from_FT=("max" if F_T < 0 else "min")))
out["WR02"] = rows
for r in rows: print("WR02 %-3s P=%5.1f T=%8.3f dT/dP impl %9.5f trk %9.5f | d2T/dP2 impl %10.3e trk %10.3e | %s" % (r["line"], r["P"], r["T"], r["dTdP_implicit"], r["dTdP_tracked"], r["d2TdP2_implicit"], r["d2TdP2_tracked"], r["max_or_min_from_FT"]))
# ---------------- W-R03 ----------------
from iapws import IAPWS95
pts = []
vk = np.vectorize
for T in (270, 275, 278, 280, 285, 290, 300):
    P = 100.0; s = IAPWS95(T=T, P=P)
    kT, Cp_, al, rh = b.kappa_T(T, P), b.Cp(T, P), b.alpha(T, P), b.rho(T, P)
    kS = b.kappa_S(T, P)
    # IAPWS-95 in the same units: kappa_T 1/MPa, alpha 1/K, rho g/cm3, Cp J/(g K)
    kT_i = s.kappa; al_i = s.alfav; rho_i = s.rho / 1000; cp_i = s.cp
    kS_i = kT_i - T * al_i ** 2 / (rho_i * cp_i)
    kS_hyb = kT - T * al ** 2 / (rh * cp_i)      # baseline kT, alpha, rho with IAPWS Cp
    pts.append(dict(T=T, P=P, kT_base=kT, alpha_base=al, Cp_base=Cp_, kS_base=kS, kT_iapws=kT_i, alpha_iapws=al_i, Cp_iapws=cp_i, kS_iapws=kS_i, kS_baseCp_replaced=kS_hyb))
out["WR03_pointwise_P100"] = pts
for p in pts: print("WR03 T=%3d  kS_base %9.3e  kS_iapws %9.3e  kS(base kT,alpha + IAPWS Cp) %9.3e | Cp base %.3f vs %.3f ; alpha %.2e vs %.2e" % (p["T"], p["kS_base"], p["kS_iapws"], p["kS_baseCp_replaced"], p["Cp_base"], p["Cp_iapws"], p["alpha_base"], p["alpha_iapws"]))
# ---------------- W-R04 ----------------
NAMES = ["dH0", "dS0", "dCp0", "DV0", "aL", "aH", "kT_LDL", "kT2_LDL", "kT_HDL", "kT2_HDL", "A1", "A2", "P1", "P2"]
base = {n: getattr(b, n) for n in NAMES}
def lines_vec(par, which=("TMD", "kT", "Cp", "c")):
    for n, v in par.items(): setattr(b, n, v)
    P_list = [0.1, 25, 50, 75, 100]; res = []
    fn = dict(TMD=lambda T, P: -b.rho(T, P), kT=lambda T, P: -b.kappa_T(T, P), Cp=lambda T, P: -b.Cp(T, P), c=lambda T, P: b.sound_speed(T, P))
    br = dict(TMD=(230, 300), kT=(185, 260), Cp=(185, 260), c=(180, 260))
    c0 = {"TMD": [275.9, 271.6, 266.2, 259.8, 252.7], "kT": [224.4, 219.9, 215.4, 211.0, 206.4], "Cp": [228.2, 225.1, 222.1, 219.1, 216.2], "c": [206.7, 204.1, 201.5, 198.8, 196.0]}
    for nm in which:
        for i, P in enumerate(P_list):
            r = minimize_scalar(lambda T: fn[nm](T, P), bounds=(c0[nm][i] - 3, c0[nm][i] + 3), method="bounded", options=dict(xatol=1e-7)); res.append(r.x)
    for n, v in base.items(): setattr(b, n, v)
    return np.array(res)
y0 = lines_vec(base); Sm = np.zeros((20, len(NAMES)))
for j, n in enumerate(NAMES):
    h = 1e-3 * abs(base[n]); p = dict(base); p[n] = base[n] + h; q = dict(base); q[n] = base[n] - h
    Sm[:, j] = (lines_vec(p) - lines_vec(q)) / (2 * h) * abs(base[n])      # K per unit relative change
out["WR04_S_K_per_relchange"] = Sm.tolist(); out["WR04_names"] = NAMES; out["WR04_y0"] = y0.tolist()
def sv(rows, cols): u, s, vt = np.linalg.svd(Sm[np.ix_(rows, cols)], compute_uv=True); return s
free10 = list(range(10)); allr = list(range(20))
sets = {"TMD only (5 rows)": list(range(5)), "TMD+kT (10)": list(range(10)), "TMD+kT+Cp (15)": list(range(15)), "all four lines (20)": allr}
out["WR04_svd"] = {}
for k, rows_ in sets.items():
    s = sv(rows_, free10); out["WR04_svd"][k] = s.tolist(); print("WR04 SVD(10 fitted params) %-22s sv: %s  numerical rank(tol 1e-3*smax)=%d" % (k, np.array2string(s, precision=3), int(np.sum(s > 1e-3 * s[0]))))
s14 = sv(allr, list(range(14))); print("WR04 SVD incl inert A1,A2,P1,P2 (all 20 rows):", np.array2string(s14, precision=3))
inert = {NAMES[j]: float(np.linalg.norm(Sm[:, j])) for j in range(14)}; out["WR04_col_norm_K"] = inert
print("WR04 column norms (K per unit relative change):", {k: float('%.3g' % v) for k, v in inert.items()})
# ---------------- W-R05 ----------------
import sympy as sp
th = sp.symbols("t1:4"); xs = sp.Function("x")(*th)
g = sp.Matrix(3, 3, lambda i, j: sp.diff(xs, th[i]) * sp.diff(xs, th[j]) / (xs * (1 - xs)))
out["WR05_symbolic_det_3x3"] = str(sp.simplify(g.det())); out["WR05_symbolic_rank"] = int(g.rank(simplify=True))
print("WR05 symbolic rank of 3x3 Fisher metric:", out["WR05_symbolic_rank"], " det =", out["WR05_symbolic_det_3x3"])
for (T, P) in ((250., 0.1), (230., 50.), (260., 100.)):
    def xf(T_, P_): return b.x_fraction(T_, P_)
    h = 1e-3; xT = (xf(T + h, P) - xf(T - h, P)) / (2 * h); xP = (xf(T, P + h) - xf(T, P - h)) / (2 * h); x = xf(T, P)
    G = np.array([[xT * xT, xT * xP], [xT * xP, xP * xP]]) / (x * (1 - x)); out.setdefault("WR05_numeric", []).append(dict(T=T, P=P, det_over_trace2=float(np.linalg.det(G) / np.trace(G) ** 2), rank_sv=np.linalg.svd(G, compute_uv=False).tolist()))
    print("WR05 numeric (T,P)=(%g,%g): det/trace^2 = %.2e, sv = %s" % (T, P, out["WR05_numeric"][-1]["det_over_trace2"], out["WR05_numeric"][-1]["rank_sv"]))
json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)
