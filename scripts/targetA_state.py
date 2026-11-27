"""Target A, step 2 (rigorous): scalars of the polished state.  Target: environment CAP_TARGET (default targetA).
Reads results/cap_<target>/{psi,psi1}.npy, scalars.json, polish.json; writes results/cap_<target>/state1.json."""
import sys, os, json, time
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from cap.fourier import Space
from cap.target import polished_state, sha256

def P(*s): print(*s, flush=True)
NAME = os.environ.get("CAP_TARGET", "targetA")
R = os.path.join(ROOT, "results", f"cap_{NAME}")
d0 = json.load(open(os.path.join(R, "scalars.json"))); pj = json.load(open(os.path.join(R, "polish.json")))
S0 = Space(0.5, 2.0, tuple(d0["band"])); S1 = Space(0.5, 2.0, tuple(pj["band"]))
t = time.time()
P(f"=== {NAME} polished state: band {tuple(pj['band'])}")
_, _, _, info = polished_state(np.load(os.path.join(R, "psi.npy")), S0, np.load(os.path.join(R, "psi1.npy")), S1, d0["Re"], d0["s_up_frob"], log=P)
info.update(psi0_sha256=sha256(os.path.join(R, "psi.npy")), psi1_sha256=sha256(os.path.join(R, "psi1.npy")), delta0=d0["delta"])
json.dump(info, open(os.path.join(R, "state1.json"), "w"), indent=1)
P(f"STATE: delta {d0['delta']:.3e} -> {info['delta']:.3e}; s_minus <= {info['s_up']:.6f}  ({time.time()-t:.0f}s)")
