"""Target-A state: the residual functional E in double-precision balls and in 256-bit Arb (cap/hires.py), side by side.
Run from the repository root:  python scripts/hires_targetA.py   (about 35 s, 1 GB)."""
import sys, time, json, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from cap.fourier import Space
from cap import state as st, hires
from cap.ball import Ball
R = "results/cap_targetA"
pj = json.load(open(f"{R}/polish.json"))
Su = Space(0.5, 2.0, tuple(pj["band"])); S2 = Space(0.5, 2.0, tuple(2 * b for b in pj["band"]))
psi = np.load(f"{R}/psi1.npy")
t = time.time(); ub = st.ubar_from_potential(psi, Su); Pe_lo, _ = st.residual_functional(ub, Su, 250.0, S2); print("double route", time.time() - t, "s")
t = time.time(); Pe_hi = hires.residual_functional_arb(psi, Su, 250.0, S2, log=print); print("arb route", time.time() - t, "s")
ok, worst = hires.check_containment(Pe_hi, Pe_lo); print("containment", ok, worst)
Ps = S2.sym_project(Pe_hi)
d_lo = float(np.sqrt(S2.Hstar_norm_sq_upper(Pe_lo))); d_hi = float(np.sqrt(S2.Hstar_norm_sq_upper(Ps)))
print("delta", d_lo, "->", d_hi)
# in-band / out-of-band split (information only)
inb = (np.abs(S2.m) <= Su.M) & (np.abs(S2.n) <= Su.N) & (np.abs(S2.l) <= Su.L)
def hs(P, mask):
    Q = Ball(np.where(mask[None], P.mid, 0), np.where(mask[None], P.rad, 0)); return float(np.sqrt(S2.Hstar_norm_sq_upper(Q)))
print("in-band  H* norm: double route", hs(Pe_lo, inb), " arb route", hs(Ps, inb))
print("out-band H* norm: double route", hs(Pe_lo, ~inb), " arb route", hs(Ps, ~inb))
rr = Ball(np.zeros_like(Pe_lo.mid), Pe_lo.rad); print("H* norm of the double-route radii alone:", float(np.sqrt(S2.Hstar_norm_sq_upper(rr))))
rr = Ball(np.zeros_like(Ps.mid), Ps.rad); print("H* norm of the arb-route radii alone:", float(np.sqrt(S2.Hstar_norm_sq_upper(rr))))
print("max |mid diff| between sym-projected and raw arb:", float(np.abs(Ps.mid - Pe_hi.mid).max()), " max |mid|", float(np.abs(Pe_hi.mid).max()))
