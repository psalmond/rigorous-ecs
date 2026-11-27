"""Target A, step 1 (float): polish the base state by Galerkin-Newton on a larger proof band.
Usage: python scripts/targetA_polish.py [M N L]      (default 13 28 18)
Target: environment CAP_TARGET (default targetA).  Re comes from the target's scalars.json.
Reads results/cap_<target>/psi.npy + scalars.json; writes results/cap_<target>/psi1.npy + polish.json."""
import sys, os, json, hashlib
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from cap.fourier import Space
from cap.polish import polish

def P(*s): print(*s, flush=True)
band = tuple(int(a) for a in sys.argv[1:4]) if len(sys.argv) > 3 else (13, 28, 18)
NAME = os.environ.get("CAP_TARGET", "targetA")
R = os.path.join(ROOT, "results", f"cap_{NAME}")
d = json.load(open(os.path.join(R, "scalars.json")))
psi0 = np.load(os.path.join(R, "psi.npy"))
P(f"=== {NAME} polish: state band {tuple(d['band'])} -> {band}, Re = {d['Re']}")
psi1, info = polish(psi0, Space(0.5, 2.0, tuple(d["band"])), Space(0.5, 2.0, band), d["Re"], log=P)
np.save(os.path.join(R, "psi1.npy"), psi1)
info.update(band=band, psi0_sha256=hashlib.sha256(open(os.path.join(R, "psi.npy"), "rb").read()).hexdigest(),
            psi1_sha256=hashlib.sha256(open(os.path.join(R, "psi1.npy"), "rb").read()).hexdigest())
json.dump(info, open(os.path.join(R, "polish.json"), "w"), indent=1)
P(f"POLISH {'PASS' if info['history'][-1] < 1e-13 else 'CHECK'}: in-band residual {info['history'][0]:.2e} -> {info['history'][-1]:.2e} in {len(info['history'])-1} iterations")
