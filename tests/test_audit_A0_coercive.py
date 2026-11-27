"""Cold audit, attack T8: Lemma 1 (coercive shift) and the strain bound, on a Galerkin subspace.

On ANY subspace W of H the restrictions must satisfy
    (a)  <L_mu w, w> >= c ||w||_H^2            (Lemma 1; c, mu, K_N as logged in run 2)
    (b)  -(w, S w) <= s_minus ||w||_L2^2       (definition of s_minus; certified bound 1.164980)
so the smallest generalised eigenvalue of sym(A_mu) against the H Gram must be >= c, and the largest generalised
eigenvalue of the strain form against the L2 Gram must be <= s_minus.  A violation would disprove the lemma, the
strain certificate, or the code's L_mu.  Float computation on the band (8,20,10); a pass proves nothing.
"""
import os, sys, json, time
import numpy as np
from scipy.linalg import eigh
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from cap.fourier import Space
from cap import state as st, scale
from cap.linear import Problem

R = os.path.join(ROOT, "results", "cap_targetA")
run = json.load(open(os.path.join(ROOT, "results", "targetA_run_2026-11-17", "result.json")))
Re, mu, KN, c, s_up = run["state"]["Re"], run["mu"], run["KN"], run["c"], run["state"]["s_up"]
Su = Space(0.5, 2.0, (13, 28, 18)); ub = st.ubar_from_potential(np.load(os.path.join(R, "psi1.npy")), Su)
Ss = Space(0.5, 2.0, (8, 20, 10))
B = scale.build_basis(Ss, log=lambda *a: None)
vol = Ss.volume_mid
GH = (B.GH[0] * vol).toarray(); GL = (B.GL[0] * vol).toarray()
t = time.time()
A_mu, _ = scale.galerkin_parallel(Problem(ub, Su, Re, mu, KN, Ss), B, log=lambda *a: None)
A_mu = np.array(A_mu)
A_0, _ = scale.galerkin_parallel(Problem(ub, Su, Re, 0.0, 0.1, Ss), B, log=lambda *a: None)
A_0 = np.array(A_0)
sym = lambda M: 0.5 * (M + M.T)
lam_mu = eigh(sym(A_mu), GH, eigvals_only=True, subset_by_index=[0, 0])[0]
lam_0 = eigh(sym(A_0), GH, eigvals_only=True, subset_by_index=[0, 0])[0]
# strain form: sym(A_0) = GH/Re + (w, S w)  =>  -(w, S w) = GH/Re - sym(A_0)
strain = eigh(GH / Re - sym(A_0), GL, eigvals_only=True, subset_by_index=[B.nb - 1, B.nb - 1])[0]
# the shift really is mu * (L2 projection on |k| < K_N): A_mu - A_0 against mu * GL restricted to those functions
inN = B.k2hi < KN ** 2
D = A_mu - A_0
shift_err = np.abs(D - mu * GL * inN[None, :]).max()
ok = lam_mu >= c and strain <= s_up and shift_err < 1e-9
print(f"T8 {'PASS' if ok else '**FAIL**'}  band (8,20,10), {B.nb} functions ({time.time()-t:.0f}s): "
      f"min <L_mu w,w>/||w||_H^2 = {lam_mu:.6e} (Lemma 1 needs >= c = {c:.6e}); without the shift {lam_0:.3e} (negative: L is not coercive); "
      f"max -(w,Sw)/||w||_L2^2 = {strain:.6f} (certified s_minus <= {s_up:.6f}); "
      f"A_mu - A_0 equals mu x (L2 Gram on |k| < K_N) to {shift_err:.1e}")
