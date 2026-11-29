# TSTE (Two-State Thermodynamic Engine, WATER-ENGINE-CORE) — minimal specification
Status: reusable calculation core for the Model C family. Not a GUI, web app, product, or multi-substance tool. Code: `tste/tste.py` (NumPy only). Tests: `tests/test_tste.py`.

## Inputs
T [K], P [MPa] (scalars or arrays); model parameters dict (dH0, dS0, dCp0, aL, aH, kL1, kL2, kH1, kH2, J); constants R=8.314 J/mol/K, M=18.01528 g/mol (fixed in the module); applicability information is returned by `region()`.

## Functions (implemented)
| function | content |
|---|---|
| `equilibrium_x(T,P)` | LDL fraction x*, unique minimiser of G(x) (unique for J < 2RT) |
| `evaluate(T,P)` | G, H, S, V, rho, Cp, alpha, kappa_T, kappa_S, sound speed, G_xx, det Hessian and its V·Cp·kappa_S/T counterpart (all analytic, envelope theorem) |
| `region(T,P)` | class per point + metastable flag (below ice-Ih melting curve, IAPWS R14-08) |
| `find_lines(P,kind)` | local extremum of rho(max), kappa_T(max), Cp(max), sound speed(min), max|dx/dT| inside fixed search windows (NaN if on the window edge) |

Future (not implemented): thermal/stability boundary search beyond the windows, composition critical point tracing, pressure-dependent J, global selection for J >= 2RT, parameter fitting API, uncertainty propagation.

## Region classes
VERIFIED = inside the calibration window 255–300 K, 0.1–100 MPa (calibrated to IAPWS-95, itself an extrapolation below the melting curve; part of this window is metastable); EXTRAPOLATION = computable (180–320 K, 0–100 MPa) but outside that window; UNSTABLE = kappa_T, Cp, kappa_S or G_xx not positive; UNCOMPUTABLE = non-finite. "Computable" does not mean practically accurate. The metastable flag is independent of the class.

## Limits
Single parameter set (Model C, one optimum, one objective). Composition critical point T_c = J/2R = 171 K, P ≈ 202 MPa is an extrapolation of the fit and not a determined critical point of water. Interval certificates exist only for 20 designated extrema + 2 crossing pressures (local). Valid for pure water only.

## API details, units and errors (A001 addition)
- Units: T [K], P [MPa], G/H [J/mol], S, Cp [J/(mol K)], V [cm³/mol], rho [g/cm³], alpha [1/K], kappa_T/kappa_S [1/MPa], sound speed [m/s]; 1 cm³·MPa = 1 J.
- Reference state: T_ref = T0 = 273.15 K, P = 0, pure-HDL enthalpy and entropy zero there.
- Parameter definitions: see SI S9 of the paper (names dH0, dS0, dCp0, aL, aH, kL1, kL2, kH1, kH2, J).
- Input handling: scalars or arrays (broadcast); `region()` accepts scalars.
- Error handling: non-finite or non-positive response values are not raised; they are reported through `region()` as UNSTABLE/UNCOMPUTABLE, and `find_lines` returns NaN when the extremum lies on a window edge or κS ≤ 0. No exception is raised for J ≥ 2RT: the unique-minimiser guarantee then no longer holds and results must not be used (not implemented: global minimiser selection).
- Verified: Hessian identity (1e-16), Maxwell relation, positivity on 200–320 K × 0–100 MPa, agreement with the SymPy Model C (~1e-14) and with the interval-certified brackets. Tests: 13 (8 package tests + 5 in `test_tste.py`).
- Not verified: pressures above 100 MPa, T below 180 K, other parameter sets, accuracy against experiment.
- Other substances: a future research hypothesis only (would need pure-structure volumes/heat capacities, calibration data and region definitions); nothing implemented. GUI, commercial product and property database: out of scope; application development is to be transferred to a separate project.
- Public vs future-product assets: the code in this folder is what the paper's reproduction needs; any product-oriented wrapper stays outside the public repository.
