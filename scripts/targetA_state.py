"""Target A, step 2 (rigorous): scalars of the polished state.  Reads results/cap_targetA/{psi,psi1}.npy,
scalars.json, polish.json; writes results/cap_targetA/state1.json."""
import sys, os, json, time
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from cap.fourier import Space
from cap.target import polished_state, sha256

def P(*s): print(*s, flush=True)
R = os.path.join(ROOT, "results", "cap_targetA")
d0 = json.load(open(os.path.join(R, "scalars.json"))); pj = json.load(open(os.path.join(R, "polish.json")))
S0 = Space(0.5, 2.0, tuple(d0["band"])); S1 = Space(0.5, 2.0, tuple(pj["band"]))
t = time.time()
P(f"=== target A polished state: band {tuple(pj['band'])}")
_, _, _, info = polished_state(np.load(os.path.join(R, "psi.npy")), S0, np.load(os.path.join(R, "psi1.npy")), S1, d0["Re"], d0["s_up_frob"], log=P)
info.update(psi0_sha256=sha256(os.path.join(R, "psi.npy")), psi1_sha256=sha256(os.path.join(R, "psi1.npy")), delta0=d0["delta"])
json.dump(info, open(os.path.join(R, "state1.json"), "w"), indent=1)
P(f"STATE: delta {d0['delta']:.3e} -> {info['delta']:.3e}; s_minus <= {info['s_up']:.6f}  ({time.time()-t:.0f}s)")
