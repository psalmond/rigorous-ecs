import sys; import numpy as np
sys.path.insert(0, "/home/claude/rigorous-ecs/src")
from ecs import newton as nk
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner
W = WaleffeMapped(4*np.pi, np.pi, 32, 64, 24, 600.0, a=0.6)
xc = np.load("" + sys.argv[1] + "")
M = StreakPreconditioner(W, W.project(W.from_vec(xc)), log=lambda s: None)
akx = np.abs(W.KX); rng = np.random.default_rng(1)
base = W.spec(rng.standard_normal((3, 32, 64, 24)))
for m in range(0, 12):
    for label, h0 in (("proj", W.project(base)), ("raw", base)):
        h = h0.copy(); h[:, ~np.isclose(akx, m*0.5)] = 0
        v = W.to_vec(h)
        if np.linalg.norm(v) == 0: continue
        e = np.linalg.norm(M(nk.dG_of(W, xc, v)) - v)/np.linalg.norm(v)
        print(f"m={m:2d} {label}: |v|={np.linalg.norm(v):.2e} rel err {e:.2e}", flush=True)
