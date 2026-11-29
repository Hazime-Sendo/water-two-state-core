"""Two-State Thermodynamic Engine (TSTE) -- research-grade core for Model B / Model C. Pure NumPy (no SymPy/SciPy needed).
G(T,P,x) = G_H + x dG + J x(1-x) + R T [x ln x + (1-x) ln(1-x)];  x* = unique minimiser (J < 2RT);  all responses from G_eq (envelope theorem).
Units: molar. T K, P MPa, G/H J/mol, S,Cp J/(mol K), V cm^3/mol (1 cm^3 MPa = 1 J), kappa MPa^-1, alpha K^-1, density g/cm^3, sound speed m/s.
NOT a validated equation of state: computing a value is not a statement of practical accuracy (see `region()` and TSTE_SPEC.md)."""
import numpy as np
R = 8.314; M = 18.01528; T0 = Tref = 273.15; VL0 = M / 0.930; VH0 = M / 1.054; CPH0 = M * 4.0; CPH1 = M * 0.005
NAMES = ["dH0", "dS0", "dCp0", "aL", "aH", "kL1", "kL2", "kH1", "kH2", "J"]
# Region codes
VERIFIED, COMPUTABLE, EXTRAPOLATION, UNSTABLE, UNCOMPUTABLE = "verified", "computable", "extrapolation", "unstable", "uncomputable"
def melting_pressure_Ih(T):
    """IAPWS R14-08 melting-pressure curve of ice Ih (MPa), valid 251.165-273.16 K; NaN outside."""
    T = np.asarray(T, float); th = T / 273.16; a = (0.119539337e7, 0.808183159e5, 0.333826860e4); b = (0.300000e1, 0.257500e2, 0.103750e3)
    p = 1 + sum(ai * (1 - th ** bi) for ai, bi in zip(a, b)); return np.where((T >= 251.165) & (T <= 273.16), 0.000611657 * p, np.nan)
class TSTE:
    def __init__(self, params):
        self.p = dict(params) if isinstance(params, dict) else dict(zip(NAMES, params))
        for n in NAMES: self.p.setdefault(n, 0.0)
    # ---- building blocks (analytic) ----
    def _parts(self, T, P):
        p = self.p; T, P = np.broadcast_arrays(np.asarray(T, float), np.asarray(P, float)); lnT = np.log(T / Tref)
        qL = 1 - p["kL1"] * P + p["kL2"] * P ** 2; qH = 1 - p["kH1"] * P + p["kH2"] * P ** 2
        pL = P - p["kL1"] * P ** 2 / 2 + p["kL2"] * P ** 3 / 3; pH = P - p["kH1"] * P ** 2 / 2 + p["kH2"] * P ** 3 / 3
        fL = VL0 * (1 + p["aL"] * (T - T0)); fH = VH0 * (1 + p["aH"] * (T - T0)); CpH = CPH0 + CPH1 * (T - Tref)
        HH = CPH0 * (T - Tref) + CPH1 * (T - Tref) ** 2 / 2; SH = CPH0 * lnT + CPH1 * ((T - Tref) - Tref * lnT)
        GH = HH - T * SH + fH * pH
        dG = p["dH0"] + p["dCp0"] * (T - Tref) - T * (p["dS0"] + p["dCp0"] * lnT) + fL * pL - fH * pH
        d = dict(T=T, P=P, GH=GH, dG=dG,
                 GH_T=-SH + VH0 * p["aH"] * pH, GH_TT=-CpH / T, GH_P=fH * qH, GH_PP=fH * (-p["kH1"] + 2 * p["kH2"] * P), GH_TP=VH0 * p["aH"] * qH,
                 dG_T=-p["dS0"] - p["dCp0"] * lnT + VL0 * p["aL"] * pL - VH0 * p["aH"] * pH, dG_TT=-p["dCp0"] / T,
                 dG_P=fL * qL - fH * qH, dG_PP=fL * (-p["kL1"] + 2 * p["kL2"] * P) - fH * (-p["kH1"] + 2 * p["kH2"] * P),
                 dG_TP=VL0 * p["aL"] * qL - VH0 * p["aH"] * qH)
        return d
    def equilibrium_x(self, T, P):
        d = self._parts(T, P); J = self.p["J"]; T = d["T"]; ok = (J < 2 * R * T)
        lo = np.full(T.shape, -80.0); hi = np.full(T.shape, 80.0)
        for _ in range(90):
            u = 0.5 * (lo + hi); x = 1 / (1 + np.exp(-u)); h = d["dG"] + J * (1 - 2 * x) + R * T * u; pos = h > 0; hi = np.where(pos, u, hi); lo = np.where(pos, lo, u)
        x = 1 / (1 + np.exp(-0.5 * (lo + hi))); return np.where(ok, x, np.nan)
    def evaluate(self, T, P):
        """all thermodynamic quantities at (T,P); arrays broadcast"""
        d = self._parts(T, P); T, P = d["T"], d["P"]; J = self.p["J"]; x = self.equilibrium_x(T, P); lg = np.log(x / (1 - x))
        mix = x * np.log(x) + (1 - x) * np.log(1 - x)
        G = d["GH"] + x * d["dG"] + J * x * (1 - x) + R * T * mix
        GT = d["GH_T"] + x * d["dG_T"] + R * mix; GP = d["GH_P"] + x * d["dG_P"]
        Gxx = R * T / (x * (1 - x)) - 2 * J; GxT = d["dG_T"] + R * lg; GxP = d["dG_P"]
        GTT = d["GH_TT"] + x * d["dG_TT"] - GxT ** 2 / Gxx; GPP = d["GH_PP"] + x * d["dG_PP"] - GxP ** 2 / Gxx; GTP = d["GH_TP"] + x * d["dG_TP"] - GxT * GxP / Gxx
        V = GP; S = -GT; Cp = -T * GTT; kT = -GPP / V; al = GTP / V; kS = kT - T * V * al ** 2 / Cp
        w = np.where(kS > 0, 1.0 / np.sqrt(np.where(kS > 0, kS, 1) * 1e-6 * (M / V) * 1e3), np.nan)   # kS MPa^-1 -> Pa^-1 ; rho kg/m3
        return dict(T=T, P=P, x=x, G=G, H=G + T * S, S=S, V=V, rho=M / V, Cp=Cp, alpha=al, kappa_T=kT, kappa_S=kS, sound_speed=w, Gxx=Gxx, det_hessian=GTT * GPP - GTP ** 2, hessian_rhs=V * Cp * kS / T)
    def region(self, T, P):
        """classification of a state point. verified = inside the calibration window (255-300 K, 0.1-100 MPa); computable = 180-320 K, 0-100 MPa;
        extrapolation = computable but outside the calibration window (includes the supercooled region below the ice-Ih melting curve inside the window: flagged 'metastable' separately)."""
        T = np.atleast_1d(np.asarray(T, float)); P = np.atleast_1d(np.asarray(P, float)); r = self.evaluate(T, P); T, P = np.atleast_1d(r["T"]), np.atleast_1d(r["P"]); code = np.empty(T.shape, dtype=object)
        r = {k: np.atleast_1d(v) for k, v in r.items()}; bad = ~np.isfinite(r["x"]) | ~np.isfinite(r["Cp"]) | ~np.isfinite(r["kappa_T"]); unst = (r["kappa_T"] <= 0) | (r["Cp"] <= 0) | (r["kappa_S"] <= 0) | (r["Gxx"] <= 0)
        inside = (T >= 255) & (T <= 300) & (P >= 0.1) & (P <= 100); comp = (T >= 180) & (T <= 320) & (P >= 0) & (P <= 100)
        code[:] = EXTRAPOLATION; code[comp & ~inside] = EXTRAPOLATION; code[inside] = VERIFIED; code[unst] = UNSTABLE; code[bad] = UNCOMPUTABLE
        Pm = melting_pressure_Ih(T); metastable = np.isfinite(Pm) & (P > Pm) | (T < 251.165)   # below the ice-Ih melting temperature at this pressure
        return code, metastable
    WINDOWS = {"rho": (230.0, 300.0), "kappa_T": (185.0, 260.0), "Cp": (185.0, 260.0), "c": (180.0, 260.0), "widom": (190.0, 320.0)}
    def find_lines(self, P, kind, T_lo=None, T_hi=None, n=None):
        """temperature of the LOCAL interior extremum of kind in {'rho' (max),'kappa_T' (max),'Cp' (max),'c' (min),'widom' (max |dx/dT|)} inside the stated search window
        (defaults WINDOWS; the lines are window-defined: e.g. Cp rises again above ~300 K, so a global maximum over 180-320 K is not the anomaly line). NaN if the extremum is on the window edge."""
        lo, hi = self.WINDOWS[kind]; T_lo = lo if T_lo is None else T_lo; T_hi = hi if T_hi is None else T_hi; n = int(round((T_hi - T_lo) / 0.05)) + 1 if n is None else n
        T = np.linspace(T_lo, T_hi, n)
        if kind == "widom": f = np.abs(self.equilibrium_x(T + 0.01, P) - self.equilibrium_x(T - 0.01, P)) / 0.02; sgn = 1
        else:
            r = self.evaluate(T, P); f, sgn = {"rho": (r["rho"], 1), "kappa_T": (r["kappa_T"], 1), "Cp": (r["Cp"], 1), "c": (r["sound_speed"], -1)}[kind]; f = np.where(np.isfinite(f), f, -np.inf * sgn)
        f = sgn * np.asarray(f, float); i = int(np.argmax(f))
        if i in (0, n - 1) or not np.isfinite(f[i]): return np.nan
        d = 0.5 * (f[i - 1] - f[i + 1]) / (f[i - 1] - 2 * f[i] + f[i + 1]); return T[i] + (T[1] - T[0]) * d
