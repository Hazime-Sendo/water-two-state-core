import sys, json, numpy as np
W = sys.argv[1]; P = W + "/manuscript_integrated/parts/"
c = json.load(open(W + "/results/certify_baseline.json")); g = json.load(open(W + "/results/wr02_05.json"))
# certification table: bracket mid and half-width
ln = ["TMD", "kT", "Cp", "c"]; hdr = {"TMD": r"$T_{\mathrm{MD}}$", "kT": r"$\kappa_T$ max", "Cp": r"$C_p$ max", "c": r"$c$ min"}
rows = []
for Pm in (0.1, 25, 50, 75, 100):
    cells = []
    for l in ln:
        e = [x for x in c if x["line"] == l and x["P"] == Pm][0]; a, b = e["bracket"]; cells.append("%.5f" % (0.5 * (a + b)))
    rows.append("%g & " % Pm + " & ".join(cells) + r" \\")
open(P + "tab_cert.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Interval-certified temperatures (K) of the 20 designated extrema of Model~A (bracket centre; every bracket has width $1.2\times10^{-5}$~K, i.e.\ $\le0.01$~K). In each bracket a root of $\partial_T f$ exists (sign change of the enclosure of $f'$ at the end points) and is unique, and $f''$ has one strict sign (maximum for $T_{\mathrm{MD}}$, $\kappa_T$, $C_p$ and for $\rho\kappa_S$, i.e.\ minimum of $c$). The guarantee is restricted to these 20 brackets.}
\label{tab:cert}
\begin{tabular}{ccccc}
\toprule
$P$ (MPa) & """ + " & ".join(hdr[l] for l in ln) + r""" \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
r = g["WR02"]; rows = []
for l in ln:
    for x in r:
        if x["line"] == l and x["P"] in (25, 50, 75, 100):
            rows.append("%s & %g & %.3f & %.4f & %.2f & %s \\\\" % (hdr[l], x["P"], x["T"], x["dTdP_implicit"], x["d2TdP2_implicit"] * 1e3, r"$<0$" if x["F_T"] < 0 else r"$>0$"))
open(P + "tab_geom.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Geometry of the four anomaly lines of Model~A from the implicit-function formulas ($T_i'=-F_{i,P}/F_{i,T}$, $T_i''$ as in Eq.~\eqref{eq:Tpp}) with $F_i=\partial_T f_i$, evaluated by Taylor-series arithmetic at the root. $F_{i,T}=\partial_T^2 f_i<0$ at every listed point, so every root is a maximum (for $c$: of $\rho\kappa_S$). The slopes agree with root-tracking differences to $<2\times10^{-4}$~K\,MPa$^{-1}$ at $P\ge25$~MPa.}
\label{tab:geom}
\small
\begin{tabular}{lcccccc}
\toprule
Line & $P$ (MPa) & $T_i$ (K) & $T_i'$ (K\,MPa$^{-1}$) & $T_i''$ ($10^{-3}$ K\,MPa$^{-2}$) & sign $F_{i,T}$ \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
s = g["WR04_svd"]; names = list(s)
rk = lambda v, t: int(sum(np.array(v) > t * v[0]))
rows = ["%s & %d & %d & %d & %d \\\\" % (k.replace("&", r"\&"), len(v) and {"TMD only (5 rows)": 5, "TMD+kT (10)": 10, "TMD+kT+Cp (15)": 15, "all four lines (20)": 20}[k], rk(v, 1e-2), rk(v, 1e-3), rk(v, 1e-4)) for k, v in s.items()]
open(P + "tab_rank.tex", "w").write(r"""\begin{table}[t]
\centering
\caption{Local effective rank of the normalised sensitivity matrix $S_{ij}=\theta_j\,\partial T_i/\partial\theta_j$ (K per unit relative parameter change; central differences with relative step $10^{-3}$; 10 fitted parameters; Model~A at its published parameter values), for the stated observation sets of line temperatures ($T_i$ at 0.1, 25, 50, 75, 100~MPa for each included line), counting singular values $s_k>\tau\,s_1$. The values are local statements about this matrix, set and threshold; they are not global identifiability results.}
\label{tab:rank}
\begin{tabular}{lcccc}
\toprule
Observation set & rows & $\tau=10^{-2}$ & $\tau=10^{-3}$ & $\tau=10^{-4}$ \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
""")
print(open(P + "tab_rank.tex").read())
