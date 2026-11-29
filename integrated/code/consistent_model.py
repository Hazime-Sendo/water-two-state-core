"""W-R01: thermodynamically consistent ideal-mixing two-state model (NEW model, separate from the frozen baseline).

G(T,P,x) = x G_L + (1-x) G_H + R T [x ln x + (1-x) ln(1-x)],   x = LDL fraction.
Equilibrium (dG/dx = 0):  x = 1/(1+exp(dG/RT)),  dG = G_L - G_H   (identical to the baseline logistic form)
G_eq = G_H - R T ln(1 + exp(-dG/RT)).
Every response function is a derivative of G_eq (Maxwell relations hold by construction).
Units: molar; V cm^3/mol, P MPa, G J/mol (1 cm^3 MPa = 1 J), kappa MPa^-1, alpha K^-1, Cp J/(mol K).
Pure-structure volumes keep the baseline form V_i = M*Vsp_i0 (1+a_i (T-T0)) (1 - k1_i P + k2_i P^2);
the pressure term of dG is *derived* (integral of V_L - V_H dP), not an independent function.
"""
import numpy as np, sympy as sp
M = 18.01528; R = 8.314; T0 = 273.15; Tref = 273.15
VL0 = M / 0.930; VH0 = M / 1.054          # cm^3/mol at T0, P=0 (same pure-structure densities as the baseline)
CPH0 = M * 4.0; CPH1 = M * 0.005          # Cp_H(T) = CPH0 + CPH1 (T-Tref)  (baseline Cp_HDL, J/mol/K)
NAMES = ["dH0", "dS0", "dCp0", "aL", "aH", "kL1", "kL2", "kH1", "kH2"]

_T, _P = sp.symbols("T P", positive=True)
_th = sp.symbols(NAMES)
_dH0, _dS0, _dCp0, _aL, _aH, _kL1, _kL2, _kH1, _kH2 = _th

def _build():
    T, P = _T, _P
    pint = lambda k1, k2: P - k1 * P**2 / 2 + k2 * P**3 / 3          # integral_0^P (1 - k1 p + k2 p^2) dp
    VL = VL0 * (1 + _aL * (T - T0)) * (1 - _kL1 * P + _kL2 * P**2)
    VH = VH0 * (1 + _aH * (T - T0)) * (1 - _kH1 * P + _kH2 * P**2)
    # pure-H Gibbs energy: G_H(T,0) from Cp_H(T) (S=0 at Tref, H=0 at Tref), plus integral of V_H dP
    t = sp.symbols("t", positive=True)
    SH = sp.integrate((CPH0 + CPH1 * (t - Tref)) / t, (t, Tref, T))
    HH = sp.integrate(CPH0 + CPH1 * (t - Tref), (t, Tref, T))
    GH = HH - T * SH + VH0 * (1 + _aH * (T - T0)) * pint(_kH1, _kH2)
    # dG = G_L - G_H : T part from constant Cp difference dCp0, P part from the volume difference
    dG0 = (_dH0 + _dCp0 * (T - Tref)) - T * (_dS0 + _dCp0 * sp.log(T / Tref))
    dGP = VL0 * (1 + _aL * (T - T0)) * pint(_kL1, _kL2) - VH0 * (1 + _aH * (T - T0)) * pint(_kH1, _kH2)
    dG = dG0 + dGP
    Geq = GH - R * T * sp.log(1 + sp.exp(-dG / (R * T)))
    return dG, Geq

_dG, _Geq = _build()
_args = (_T, _P) + tuple(_th)
_ex = {
    "dG": _dG, "G": _Geq,
    "V": sp.diff(_Geq, _P), "S": -sp.diff(_Geq, _T),
    "Cp": -_T * sp.diff(_Geq, _T, 2),
    "GPP": sp.diff(_Geq, _P, 2), "GTP": sp.diff(_Geq, _T, _P),
    "dVdT": sp.diff(_Geq, _P, _T),
}
# Third derivatives (for dF/dT, F=0 lines and implicit-function geometry) are built on demand in geometry code.
_f = {k: sp.lambdify(_args, v, modules="numpy", cse=True) for k, v in _ex.items()}

class Model:
    def __init__(self, theta):
        self.th = tuple(float(v) for v in theta)
    def _c(self, k, T, P):
        T, P = np.broadcast_arrays(np.asarray(T, float), np.asarray(P, float))
        return _f[k](T, P, *self.th)
    def x(self, T, P): return 1.0 / (1.0 + np.exp(np.clip(self._c("dG", T, P) / (R * np.asarray(T, float)), -700, 700)))
    def V(self, T, P): return self._c("V", T, P)
    def rho(self, T, P): return M / self.V(T, P)                      # g/cm^3
    def S(self, T, P): return self._c("S", T, P)
    def Cp(self, T, P): return self._c("Cp", T, P)                    # J/(mol K)
    def kT(self, T, P): return -self._c("GPP", T, P) / self.V(T, P)  # MPa^-1
    def alpha(self, T, P): return self._c("dVdT", T, P) / self.V(T, P)
    def kS(self, T, P):
        V = self.V(T, P); T_ = np.asarray(T, float)
        return self.kT(T, P) - T_ * V * self.alpha(T, P) ** 2 / self.Cp(T, P)   # V in cm^3/mol -> kappa_S = kT - T V a^2 / Cp  (MPa^-1)
    def c_arb(self, T, P):
        ks = self.kS(T, P); r = self.rho(T, P)
        return np.where(ks > 0, 1.0 / np.sqrt(r * np.where(ks > 0, ks, 1)), np.nan)  # (MPa cm^3/g)^-1/2 units as in baseline
    def sound_speed_ms(self, T, P):
        # c^2 = 1/(rho kS): rho kg/m^3, kS Pa^-1 ; with rho g/cm^3 and kS MPa^-1: c [m/s] = 1000*sqrt(1/(rho_gcc*kS_MPa))*... computed explicitly
        ks = self.kS(T, P) * 1e-6; r = self.rho(T, P) * 1e3            # Pa^-1, kg/m^3
        return np.where(ks > 0, 1.0 / np.sqrt(r * np.where(ks > 0, ks, 1)), np.nan)

def hessian_det_check(m, T, P):
    """det of Hessian of G wrt (T,P) = G_TT G_PP - G_TP^2 ; should equal V * Cp * kS / T  (up to sign convention) -> returns both."""
    GTT = -m.Cp(T, P) / np.asarray(T, float); GPP = m._c("GPP", T, P); GTP = m._c("GTP", T, P)
    return GTT * GPP - GTP ** 2, m.V(T, P) * m.Cp(T, P) * m.kS(T, P) / np.asarray(T, float)
