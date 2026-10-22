import sys, os, json, time; import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from cap.fourier import Space
from cap import state as st
from cap.strain import s_minus_upper_frob
d = json.load(open("results/cap_targetA/scalars.json"))
S = Space(0.5, 2.0, tuple(d["band"]))
psi = np.load("results/cap_targetA/psi.npy")
ub = st.ubar_from_potential(psi, S)
t = time.time()
s_up, s_samp, n = s_minus_upper_frob(ub, S, n0=tuple(int(a) for a in os.environ.get("N0", "48,64,48").split(",")), tol_rel=float(os.environ.get("TOL", "0.03")), max_evals=int(os.environ.get("MAXEV", "800000")))
s_direct = d.get("s_up_direct", d["s_up"]); d["s_up_direct"] = s_direct
d["s_up_frob"] = s_up; d["s_up"] = min(s_direct, s_up)
json.dump(d, open("results/cap_targetA/scalars.json", "w"), indent=1)
print(f"s_minus <= {d['s_up']:.6f} (direct route {s_direct:.6f}, Frobenius route {s_up:.6f}); sampled -lambda_min {d['s_samp']:.6f}  ({time.time()-t:.0f}s)")
