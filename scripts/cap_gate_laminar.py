"""Gates S4 / S5: the full CAP pipeline on (perturbed) laminar Waleffe flow at low Re.

  python scripts/cap_gate_laminar.py RE [MARGIN [YPAD [PERTURBATION]]]        (defaults 10, 2.0, 10, 0)
  CAP_OLD=1 selects the first-generation serial route (cap.verify.verified_CL_scalable) for comparison.

S4 (PERTURBATION = 0): delta ~ 0; the certified C_L is finite with the shift correction exercised
(Re*s_minus > k_min^2, so <L w,w> is indefinite); the fixed-point test closes; C_L >= float ||L^{-1}||.

S5 (PERTURBATION > 0): ubar = U_lam + small invariant perturbation, so E = F(ubar) is NOT small relative to
rounding and the bound eta >= ||L^{-1}E||_H is exercised.  Falsification check: the theorem proved by the pipeline
says "exactly one solution within r_plus of ubar, and it lies within r*".  The laminar flow is a solution at
distance d = ||ubar - U_lam||_H.  So whenever d < r_plus the bound must give r* >= d; r* < d would expose an
unsound eta.  The gate also requires that eta is not wildly pessimistic (r* <= 3 d).
"""
import sys, os, time; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from flint import arb
from cap.fourier import Space
from cap import state as st
from cap.strain import s_minus_upper
from cap.linear import Problem
from cap.verify import verified_CL_scalable, newton_kantorovich, fixed_point_test, galerkin
from cap import scale
from cap.sobolev import C4
from cap.basis import invariant_potential_basis
from cap.ball import Ball

Re = float(sys.argv[1]) if len(sys.argv) > 1 else 10.0
margin = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0
ypad = int(sys.argv[3]) if len(sys.argv) > 3 else 10
pert = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
OLD = os.environ.get("CAP_OLD") == "1"
def P(*s): print(*s, flush=True)
P(f"=== laminar gate Re={Re} margin={margin} ypad={ypad} perturbation={pert} route={'old serial' if OLD else 'scale'}")
if pert == 0.0:
    Su = Space(0.5, 2.0, (1, 2, 1))
    ub = st.laminar_coeffs(Su)
else:
    Su = Space(0.5, 2.0, (2, 3, 2))
    rng = np.random.default_rng(7)
    p = (rng.standard_normal((3,) + Su.shape) + 1j * rng.standard_normal((3,) + Su.shape)) * np.exp(-np.sqrt(Su.k2.mid.real))[None]
    p = Su.make_invariant(p + np.conj(p[:, ::-1, ::-1, ::-1]), pseudo=True)
    p *= pert / np.sqrt(Su.H_norm_sq_upper(Su.curl(Ball.exact(p))))
    ub = st.ubar_from_potential(Su.make_invariant(p, pseudo=True), Su)
S2 = Space(0.5, 2.0, (2 * Su.M, 2 * Su.N, 2 * Su.L))
Pe, e = st.residual_functional(ub, Su, Re, S2)
delta = float(np.sqrt(S2.Hstar_norm_sq_upper(Pe)))
dist = ub - st.laminar_coeffs(Su)
d_lo, d_up = float(np.sqrt(Su.H_norm_sq_lower(dist))), float(np.sqrt(Su.H_norm_sq_upper(dist)))
P(f"delta <= {delta:.3e};  ||ubar - U_lam||_H in [{d_lo:.6e}, {d_up:.6e}]")
s_up, samp, _ = s_minus_upper(ub, Su, max_evals=60000, log=P)
mu = s_up * (1 + 1e-6)
KN = float(np.sqrt(margin * Re * s_up)) * 1.0003          # nudge off lattice values
mN, nN, lN = int(KN / 0.5), int(KN / (np.pi / 2)), int(KN / 2.0)
Ss = Space(0.5, 2.0, (mN + (2 if pert else 0), max(nN + ypad, 12), lN + (2 if pert else 0)))
P(f"s_up = {s_up:.5f}, mu = {mu:.5f}, K_N = {KN:.4f};  solve band {(Ss.M, Ss.N, Ss.L)}")
prob = Problem(ub, Su, Re, mu, KN, Ss)
t = time.time()
c4 = C4(0.5, 2.0, 4 * arb.pi(), arb.pi(), R=40.0)[0]
CB = c4 * c4
if OLD:
    CL, info = verified_CL_scalable(prob, s_up, log=P)
    ok, r = newton_kantorovich(CL, CB, delta, log=P)
    eta = None
else:
    CL, eta, info = scale.verified_CL(prob, s_up, Pe=Pe, S2=S2, delta=delta, log=P)
    P("   older test, for comparison:"); newton_kantorovich(CL, CB, delta, log=P)
    ok, r, rplus = fixed_point_test(CL, CB, eta, log=P)
P(f"pipeline time {time.time()-t:.0f}s;  info {info}")

# float estimate of the true ||L^{-1}||_{H*->H} and of the true eta on the solve band (Galerkin, unshifted L)
PsiS, reps = invariant_potential_basis(Ss, sparse=True)
prob0 = Problem(ub, Su, Re, 0.0, KN, Ss)
A, _, Bs = galerkin(prob0, PsiS)
vol = Ss.volume_mid
k2w = np.tile(Ss.k2.mid.real.ravel(), 3)
GH = vol * (Bs.conj() @ Bs.multiply(k2w[None, :]).T).real.toarray()    # H Gram
Lc = np.linalg.cholesky(GH)
Mt = np.linalg.solve(Lc, np.linalg.solve(Lc, A.T).T)                    # Lc^{-1} A Lc^{-T}
smin = np.linalg.svd(Mt, compute_uv=False).min()
truth = 1 / smin
P(f"float estimate of true ||L^-1||_(H*->H) ~ {truth:.4e};   certified C_L / estimate = {float(CL.mid())*smin:.2f}")
good = ok and float(CL.lower()) >= truth * (1 - 1e-6)
if eta is not None:
    Em = np.zeros((3,) + Ss.shape, complex)
    M_, N_, L_ = min(Ss.M, S2.M), min(Ss.N, S2.N), min(Ss.L, S2.L)
    Em[:, Ss.M - M_:Ss.M + M_ + 1, Ss.N - N_:Ss.N + N_ + 1, Ss.L - L_:Ss.L + L_ + 1] = \
        Pe.mid[:, S2.M - M_:S2.M + M_ + 1, S2.N - N_:S2.N + N_ + 1, S2.L - L_:S2.L + L_ + 1]
    ev = vol * (Bs.conj() @ Em.ravel()).real
    w = np.linalg.solve(A, ev)
    eta_float = float(np.sqrt(w @ GH @ w))
    P(f"float estimate of true eta = ||L^-1 E||_H ~ {eta_float:.4e};   certified eta / estimate = {eta/max(eta_float,1e-300):.2f}")
    good = good and eta >= eta_float * (1 - 1e-6)
    if pert:
        rs = float(r.upper())
        cons = (d_up >= rplus) or (rs >= d_lo)
        P(f"S5 consistency: d = {d_lo:.6e}, r* <= {rs:.6e}, r_plus >= {rplus:.3e}:  {'r* >= d as required' if cons else 'r* < d: UNSOUND'};  r*/d = {rs/d_lo:.3f}")
        good = good and cons and d_up < rplus and rs <= 3 * d_lo
P(f"GATE {'S5' if pert else 'S4'} Re={Re:g}: {'PASS' if good else 'FAIL'}")
sys.exit(0 if good else 1)
