"""Gate S4: full CAP pipeline on laminar Waleffe flow at low Re (known exact solution, linearly stable).
Checks: delta ~ 0; s_minus bound ~ sqrt2 pi/4; the certified C_L is finite (L provably invertible, with the shift
correction exercised: Re*s_minus > k_min^2 so <L w,w> is indefinite); NK closes trivially.
Also compares C_L with a floating-point estimate of the true ||L^{-1}||_{H*->H} (sigma_min of the Galerkin operator
in H/H* norms on a large band) -- C_L must be >= it, and the ratio shows how pessimistic the bound is."""
import sys, os, time; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from flint import arb
from cap.fourier import Space
from cap import state as st
from cap.strain import s_minus_upper, s_minus_upper_frob
from cap.linear import Problem
from cap.verify import verified_CL, newton_kantorovich
from cap.sobolev import C4
from cap.basis import invariant_potential_basis
from cap.ball import Ball

Re = float(sys.argv[1]) if len(sys.argv) > 1 else 10.0
margin = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0
def P(*s): print(*s, flush=True)
P(f"=== laminar gate Re={Re} margin={margin}")
Su = Space(0.5, 2.0, (1, 2, 1))
ub = st.laminar_coeffs(Su)
Pe, e = st.residual_functional(ub, Su, Re, Space(0.5, 2.0, (2, 4, 2)))
delta = float(np.sqrt(Space(0.5, 2.0, (2, 4, 2)).Hstar_norm_sq_upper(Pe)))
P(f"delta <= {delta:.3e}  (exact value 0)")
s1, samp, _ = s_minus_upper(ub, Su, max_evals=60000, log=P)
s_up = s1
mu = s_up * (1 + 1e-6)
KN = float(np.sqrt(margin * Re * s_up)) * 1.0003          # nudge off lattice values
mN, nN, lN = int(KN / 0.5), int(KN / (np.pi / 2)), int(KN / 2.0)
Ss = Space(0.5, 2.0, (mN, max(nN + 10, 12), lN))
P(f"s_up = {s_up:.5f}, mu = {mu:.5f}, K_N = {KN:.4f};  solve band {(Ss.M, Ss.N, Ss.L)}")
prob = Problem(ub, Su, Re, mu, KN, Ss)
t = time.time()
CL, info = verified_CL(prob, s_up, log=P)
c4 = C4(0.5, 2.0, 4 * arb.pi(), arb.pi(), R=40.0)[0]
CB = c4 * c4
ok, r = newton_kantorovich(CL, CB, delta, log=P)
P(f"pipeline time {time.time()-t:.0f}s;  info {info}")

# float estimate of the true ||L^{-1}||_{H*->H} on the solve band (Galerkin, unshifted L)
Psi, reps = invariant_potential_basis(Ss)
Bv = np.array([Ss.curl(Ball.exact(p)).mid for p in Psi]); nb = len(Bv)
prob0 = Problem(ub, Su, Re, 0.0, KN, Ss)
W = np.array([prob0.apply_float(b) for b in Bv])
vol = Ss.volume_mid
Bf = Bv.reshape(nb, -1); Wf = W.reshape(nb, -1)
A = vol * (np.conj(Bf) @ Wf.T).real
GH = vol * (np.conj(Bf) @ (Bv * Ss.k2.mid.real[None, None]).reshape(nb, -1).T).real    # H Gram
Lc = np.linalg.cholesky(GH)
# ||L^{-1}||_{H*->H} = 1/sigma_min(Lc^{-1} A Lc^{-T}) in the Galerkin approximation
Mt = np.linalg.solve(Lc, np.linalg.solve(Lc, A.T).T)
smin = np.linalg.svd(Mt, compute_uv=False).min()
P(f"float estimate of true ||L^-1||_(H*->H) ~ {1/smin:.4e};   certified C_L / estimate = {float(CL.mid())*smin:.2f}")
