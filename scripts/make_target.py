"""Create a proof target results/cap_<NAME>/ from a state in the proof basis (step A2 of handoff v10).

    python scripts/make_target.py NAME Re PSI.npy M N L [--certify]

PSI.npy: exactly pseudo-invariant potential on the band (M, N, L), e.g. from scripts/cont_proof.py.
Writes psi.npy and scalars.json with the rigorous delta of this pre-polish state, ||ubar - U_lam||_H and a sampled
value of sqrt(2/3) max ||S||_F.  With --certify it also runs the branch-and-bound certificate of
sup ||S||_F (cap.strain.s_minus_upper_frob, the route of scripts/cap_targetA_strain.py) and stores s_up_frob,
which scripts/targetA_state.py and scripts/run_targetA.py need.  Then:
    CAP_TARGET=NAME python scripts/targetA_polish.py 13 28 18
    CAP_TARGET=NAME python scripts/targetA_state.py
"""
import sys, os, json, time, hashlib
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from cap.fourier import Space
from cap import state as st
from cap.strain import s_minus_upper_frob

def P(*s): print(*s, flush=True)
certify = "--certify" in sys.argv
argv = [a for a in sys.argv[1:] if a != "--certify"]
NAME, Re, PSI = argv[0], float(argv[1]), argv[2]
band = tuple(int(a) for a in argv[3:6])
R = os.path.join(ROOT, "results", f"cap_{NAME}"); os.makedirs(R, exist_ok=True)
fs = os.path.join(R, "scalars.json")
S = Space(0.5, 2.0, band); S2 = Space(0.5, 2.0, tuple(2 * b for b in band))
psi_in = np.load(PSI)
psi = S.make_invariant(psi_in, pseudo=True)
P(f"=== target {NAME}: Re = {Re:g}, band {band}; symmetrisation changed the potential by {np.abs(psi - psi_in).max():.1e}")
np.save(os.path.join(R, "psi.npy"), psi)
ub = st.ubar_from_potential(psi, S)
d = json.load(open(fs)) if os.path.exists(fs) else {}
sha = hashlib.sha256(open(os.path.join(R, "psi.npy"), "rb").read()).hexdigest()
if d.get("psi0_sha256") != sha:
    d = {}
t = time.time()
Pe, _ = st.residual_functional(ub, S, Re, S2)
delta = float(np.sqrt(S2.Hstar_norm_sq_upper(Pe)))
Hn = float(np.sqrt(S.H_norm_sq_upper(ub - st.laminar_coeffs(S))))
s_crude, s_samp, n = s_minus_upper_frob(ub, S, n0=(48, 64, 48), tol_rel=0.03, max_evals=0, log=lambda *a: None)
P(f"delta = ||E||_H* <= {delta:.4e};  ||ubar - U_lam||_H ~ {Hn:.6f};  sampled sqrt(2/3) max||S||_F = {s_samp:.6f} "
  f"(one-pass bound {s_crude:.4f}, {n} points)  ({time.time()-t:.0f}s)")
d.update(Re=Re, band=list(band), delta=delta, ubar_minus_lam_H=Hn, s_samp_frob=s_samp, psi0_sha256=sha)
if certify:
    t = time.time()
    s_up, s_samp2, n = s_minus_upper_frob(ub, S, n0=(48, 64, 48), tol_rel=0.03, max_evals=800000, log=P)
    d.update(s_up_frob=s_up, s_up=s_up, strain_evals=n)
    P(f"s_minus <= {s_up:.6f} (Frobenius route, branch and bound; sampled {s_samp2:.6f})  ({time.time()-t:.0f}s)")
json.dump(d, open(fs, "w"), indent=1)
P(f"wrote {os.path.relpath(fs, ROOT)}" + ("" if "s_up_frob" in d else "   (no s_up_frob yet: rerun with --certify before targetA_state.py)"))
