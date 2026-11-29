import sys, numpy as np; sys.path.insert(0, sys.argv[1])
from consistent_model import *
th = [-6000.0, -25.0, 40.0, -1e-4, 3e-4, 7e-4, 1e-6, -8e-5, 2e-7]
m = Model(th)
for T, P in [(260., .1), (280., 50.), (240., 100.)]:
    print(T, P, "rho %.4f Cp %.2f kT %.3e alpha %.3e kS %.3e x %.3f c %.0f" % (m.rho(T,P), m.Cp(T,P), m.kT(T,P), m.alpha(T,P), m.kS(T,P), m.x(T,P), m.sound_speed_ms(T,P)))
    a, b = hessian_det_check(m, T, P); print("   det(H)=%.6e   V Cp kS/T=%.6e" % (a, b))
# finite-difference Maxwell check: (dV/dT)_P vs -(dS/dP)_T
T, P, e = 270., 50., 1e-3
print("Maxwell dV/dT %.8e   -dS/dP %.8e" % ((m.V(T+e,P)-m.V(T-e,P))/(2*e), -(m.S(T,P+e)-m.S(T,P-e))/(2*e)))
