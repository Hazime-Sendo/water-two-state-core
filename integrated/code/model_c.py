"""Model C: thermodynamically consistent two-state model with ONE added non-ideal mixing term J x (1-x).
G(T,P,x) = G_H + x dG + J x(1-x) + R T [x ln x + (1-x) ln(1-x)];  x*(T,P) = argmin_x G (global minimum).
J = 0 reproduces Model B (ideal mixing, consistent_model.py). Parameters: B's nine + J (J/mol).
Convexity in x: G_xx = RT/(x(1-x)) - 2J >= 4RT - 2J > 0 for all x iff J < 2RT. With T >= 180 K this holds for J < 2993 J/mol,
so x* is unique and no spinodal/multiple root exists in the fitted domain; J >= 2RT is handled by `all_roots` (global-minimum selection).
All response functions use the envelope theorem: V=G_P|x, S=-G_T|x, G_TT = G_TT|x - G_xT^2/G_xx, etc. (Maxwell relations hold exactly)."""
import numpy as np, sympy as sp
from consistent_model import M, R, T0, Tref, VL0, VH0, CPH0, CPH1, NAMES as NB
NAMES = NB + ["J"]
_T, _P, _x = sp.symbols("T P x", positive=True); _th = sp.symbols(NAMES)
_dH0, _dS0, _dCp0, _aL, _aH, _kL1, _kL2, _kH1, _kH2, _J = _th
def _build():
    T, P, x = _T, _P, _x
    pint = lambda k1, k2: P - k1 * P**2 / 2 + k2 * P**3 / 3
    t = sp.symbols("t", positive=True)
    SH = sp.integrate((CPH0 + CPH1 * (t - Tref)) / t, (t, Tref, T)); HH = sp.integrate(CPH0 + CPH1 * (t - Tref), (t, Tref, T))
    GH = HH - T * SH + VH0 * (1 + _aH * (T - T0)) * pint(_kH1, _kH2)
    dG = (_dH0 + _dCp0 * (T - Tref)) - T * (_dS0 + _dCp0 * sp.log(T / Tref)) + VL0 * (1 + _aL * (T - T0)) * pint(_kL1, _kL2) - VH0 * (1 + _aH * (T - T0)) * pint(_kH1, _kH2)
    G = GH + x * dG + _J * x * (1 - x) + R * T * (x * sp.log(x) + (1 - x) * sp.log(1 - x))
    return dG, G
_dG, _G = _build()
_args = (_T, _P, _x) + tuple(_th)
_d = lambda *v: sp.diff(_G, *v)
_ex = dict(dG=_dG.subs(_x, 0) if False else _dG, G=_G, Gx=_d(_x), Gxx=_d(_x, 2), GxT=_d(_x, _T), GxP=_d(_x, _P), GT=_d(_T), GP=_d(_P), GTT=_d(_T, 2), GPP=_d(_P, 2), GTP=_d(_T, _P))
_f = {k: sp.lambdify(_args, v, modules="numpy", cse=True) for k, v in _ex.items()}
def solve_x(T, P, th):
    """unique root of G_x=0 by vectorised bisection in u=logit(x) (valid for J<2RT)."""
    T, P = np.broadcast_arrays(np.asarray(T, float), np.asarray(P, float)); dG = _f["dG"](T, P, 0.5, *th); J = th[-1]
    lo = np.full(T.shape, -80.0); hi = np.full(T.shape, 80.0)
    for _ in range(80):
        u = 0.5 * (lo + hi); x = 1 / (1 + np.exp(-u)); h = dG + J * (1 - 2 * x) + R * T * u
        pos = h > 0; hi = np.where(pos, u, hi); lo = np.where(pos, lo, u)
    return 1 / (1 + np.exp(-0.5 * (lo + hi)))
class ModelC:
    def __init__(self, theta):
        self.th = tuple(float(v) for v in theta)
        if len(self.th) == 9: self.th += (0.0,)
    def _s(self, T, P):
        T, P = np.broadcast_arrays(np.asarray(T, float), np.asarray(P, float)); x = solve_x(T, P, self.th); return T, P, x
    def _c(self, k, T, P):
        T, P, x = self._s(T, P); return _f[k](T, P, x, *self.th)
    def x(self, T, P): return self._s(T, P)[2]
    def V(self, T, P): return self._c("GP", T, P)
    def rho(self, T, P): return M / self.V(T, P)
    def S(self, T, P): return -self._c("GT", T, P)
    def _G2(self, T, P):
        T, P, x = self._s(T, P); a = lambda k: _f[k](T, P, x, *self.th); gxx = a("Gxx")
        return T, a("GTT") - a("GxT") ** 2 / gxx, a("GPP") - a("GxP") ** 2 / gxx, a("GTP") - a("GxT") * a("GxP") / gxx
    def Cp(self, T, P): T, gtt, _, _ = self._G2(T, P); return -T * gtt
    def kT(self, T, P): return -self._G2(T, P)[2] / self.V(T, P)
    def alpha(self, T, P): return self._G2(T, P)[3] / self.V(T, P)
    def kS(self, T, P):
        V = self.V(T, P); T_ = np.asarray(T, float); return self.kT(T, P) - T_ * V * self.alpha(T, P) ** 2 / self.Cp(T, P)
    def c_arb(self, T, P):
        ks = self.kS(T, P); r = self.rho(T, P); return np.where(ks > 0, 1.0 / np.sqrt(r * np.where(ks > 0, ks, 1)), np.nan)
    def sound_speed_ms(self, T, P):
        ks = self.kS(T, P) * 1e-6; r = self.rho(T, P) * 1e3; return np.where(ks > 0, 1.0 / np.sqrt(r * np.where(ks > 0, ks, 1)), np.nan)
    def hessian_check(self, T, P):
        T_, gtt, gpp, gtp = self._G2(T, P); return gtt * gpp - gtp ** 2, self.V(T, P) * self.Cp(T, P) * self.kS(T, P) / T_

def all_roots(T, P, th, n=20001):
    """All stationary points of G in x and the global minimiser (for J >= 2RT; scalar T,P). Returns (roots, x_global, G values, metastable flags)."""
    xs = np.linspace(1e-9, 1 - 1e-9, n); dG = _f["dG"](T, P, 0.5, *th)
    h = dG + th[-1] * (1 - 2 * xs) + R * T * np.log(xs / (1 - xs)); idx = np.where(np.sign(h[:-1]) != np.sign(h[1:]))[0]
    roots = [0.5 * (xs[i] + xs[i + 1]) for i in idx]
    G = [float(_f["G"](T, P, r, *th)) for r in roots]; Gxx = [float(_f["Gxx"](T, P, r, *th)) for r in roots]
    return roots, (roots[int(np.argmin(G))] if roots else None), G, Gxx
