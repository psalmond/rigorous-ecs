"""Controls for the determinant-sign criterion (docs/INSTABILITY_PLAN.md, section 6; amendment 25, S4).

    python scripts/instability_control.py HARM Re  M N L  [margin]

Base flow: the parallel flow U = sqrt2 sin(HARM pi y/2) e_x (in the symmetry class for odd HARM).  It is not a steady
solution of the forced problem; the criterion (Theorem 2 with t = 0) is a statement about L = DF(U) alone:
    det(G - mu C) < 0  =>  L + sigma*iota is singular for some sigma > 0.
The full rigorous chain of cap.scale.verified_CL is run on the solve band (M, N, L) (basis, V_N, columns, certificates,
verified inverse, verified sign), then the float Galerkin spectrum on the same band is computed for comparison:
the verified sign must equal (-1)^(number of real positive eigenvalues).
"""
import sys, os, json, time
import numpy as np
from scipy.linalg import eigvals, cholesky, solve_triangular
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from cap.ball import Ball
from cap.fourier import Space
from cap import scale
from cap.linear import Problem
T0 = time.time()
def P(*s): print(f"[{(time.time()-T0)/60:6.1f}m]", *s, flush=True)
harm, Re = int(sys.argv[1]), float(sys.argv[2]); band = tuple(int(a) for a in sys.argv[3:6])
margin = float(sys.argv[6]) if len(sys.argv) > 6 else 1.1
Su = Space(0.5, 2.0, (1, harm, 1)); Ss = Space(0.5, 2.0, band)
def flow(S):
    M, N, L = ((n - 1) // 2 for n in S.shape)
    u = np.zeros((3,) + S.shape, complex)
    ph = {1: -1j, 3: 1j, 5: -1j, 7: 1j}[harm % 8]          # exp(-i harm pi/2), exact
    for sgn in (1, -1):                                     # sin(h pi (S-1)/2): coefficient sgn*exp(-i sgn h pi/2)/(2i)
        u[0, M, N + sgn * harm, L] = np.sqrt(2.0) * sgn * (ph if sgn == 1 else np.conj(ph)) / 2j
    return u
u = flow(Su)
assert np.abs(Su.sym_project(Ball.exact(u)).mid - u).max() < 1e-15, "base flow is not in the symmetry class"
s_up = float(np.sqrt(2.0) * harm * np.pi / 4) * (1 + 1e-9)   # sup of -lambda_min(S) = max|U'|/2, exactly sqrt2 harm pi/4
KN = float(np.sqrt(margin * Re * s_up)) * 1.001
mu = s_up * (1 + 1e-6)
ub = Ball(u, np.abs(u) * 4e-16)                              # sqrt2 is rounded: radius covers it
P(f"=== control: U = sqrt2 sin({harm} pi y/2) e_x, Re = {Re:g}, solve band {band}; s_minus <= {s_up:.6f}, K_N = {KN:.4f}, mu = {mu:.6f}")
prob = Problem(ub, Su, Re, mu, KN, Ss)
CL, eta, info = scale.verified_CL(prob, s_up, workers=int(os.environ.get("CAP_WORKERS", "2")), log=P)
P(f"RIGOROUS: N = {info['N']}, nb = {info['nb']}, ||I - RA|| <= {info['f']:.2e}, C_L <= {float(CL.upper()):.4e}, verified sign det(G - mu C) = {info['det_sign']:+d}")
# float comparison on the same band
B = scale.build_basis(Ss, log=lambda *a: None); vol = Ss.volume_mid
A = np.array(scale.galerkin_parallel(Problem(ub, Su, Re, 0.0, 0.1, Ss), B, log=lambda *a: None)[0])
Lc = cholesky((B.GL[0] * vol).toarray(), lower=True)
ev = eigvals(solve_triangular(Lc, solve_triangular(Lc, -A, lower=True).T, lower=True).T)
uns = ev[ev.real > 1e-10]; uns = uns[np.argsort(-uns.real)]
nreal = int((np.abs(uns.imag) < 1e-8).sum())
expect = (-1) ** nreal
P(f"FLOAT:    {len(uns)} eigenvalues with positive real part, {nreal} real: " + ", ".join(f"{z.real:+.4f}{z.imag:+.4f}i" for z in uns[:8]))
ok = info["det_sign"] == expect
P(f"CONTROL {'PASS' if ok else '**FAIL**'}: verified sign {info['det_sign']:+d}, (-1)^(real positive eigenvalues) = {expect:+d}")
json.dump(dict(harm=harm, Re=Re, band=list(band), margin=margin, N=info["N"], nb=info["nb"], f=info["f"], C_L=float(CL.upper()),
               det_sign=info["det_sign"], n_unstable=int(len(uns)), n_real_unstable=nreal, ok=bool(ok),
               unstable=[[float(z.real), float(z.imag)] for z in uns], minutes=(time.time() - T0) / 60),
          open(os.path.join(ROOT, "results", f"instability_control_h{harm}_Re{Re:g}.json"), "w"), indent=1)
sys.exit(0 if ok else 1)
