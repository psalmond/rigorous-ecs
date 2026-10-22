"""Where does the residual of a (nearly) converged state live?  Spectrum of G by |kx|, |kz| and s-mode;
also components outside the symmetric / divergence-free / dealiased subspace."""
import sys, os, json; import numpy as np, scipy.fft as sf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs.mapped import WaleffeMapped
X, Re = sys.argv[1], float(sys.argv[2])
W = WaleffeMapped(4*np.pi, np.pi, 32, 64, 32, Re, a=0.6)
x = np.load(X); h0 = W.from_vec(x); h = W.project(h0)
g = h0 + W.stokes_solve(W.nonlin(h) + W.project(W.fh))
print(f"|G| rms = {np.linalg.norm(W.phys(g))/np.sqrt(x.size):.2e}")
print(f"part of x outside projected subspace: {np.linalg.norm(h0 - h)/np.linalg.norm(h0):.1e}")
gp = W.project(g)
print(f"|G - P G| / |G| = {np.linalg.norm(g - gp)/np.linalg.norm(g):.2e}  (non-symmetric / non-solenoidal / aliased part)")
mx = np.rint(np.abs(sf.fftfreq(32)*32)).astype(int); mz = np.rint(np.abs(sf.fftfreq(32)*32)).astype(int)
ms = np.rint(np.abs(sf.fftfreq(64)*64)).astype(int)
print("by |kx|:", " ".join(f"{np.linalg.norm(g[:, mx == m]):.1e}" for m in range(12)))
print("by |kz|:", " ".join(f"{np.linalg.norm(g[..., mz == m]):.1e}" for m in range(12)))
gs = sf.fft(g, axis=2)
print("by s-mode:", " ".join(f"{np.linalg.norm(gs[:, :, ms == m]):.1e}" for m in range(0, 33, 2)))
print("by component u,v,w:", " ".join(f"{np.linalg.norm(g[c]):.1e}" for c in range(3)))
