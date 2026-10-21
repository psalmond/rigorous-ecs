"""Lyapunov-Schmidt normal form at the Z2 pitchfork (x_c, q_c).  All D2G via exact polarisation (G quadratic)."""
import sys, time; import numpy as np
sys.path.insert(0, "/home/claude/rigorous-ecs/src")
from ecs import newton as nk, continuation as ct
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner
from scipy.linalg import svd
alpha, gamma, Re = 0.5, 2.0, 600.0
W = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, 32, 64, 24, Re, a=0.6)
X, Yg, Z = np.meshgrid(W.x, W.y, W.z, indexing="ij")
roll = np.stack([0*X, gamma*np.cos(np.pi*Yg/2)*np.cos(gamma*Z), (np.pi/2)*np.sin(np.pi*Yg/2)*np.sin(gamma*Z)])
Frh = W.project(W.spec(roll))*(gamma**2+np.pi**2/4)/Re
fP = W.project(W.fh)
def G(x, q):
    h = W.project(W.from_vec(x))
    return W.phys(W.from_vec(x) + W.stokes_solve(W.nonlin(h) + fP + q*0.01*Frh)).ravel()
def Gp(): return 0.01*W.phys(W.stokes_solve(Frh)).ravel()
d = "/home/claude/rigorous-ecs/results/keller_a05g2Re600/"
xc = np.load(d+"x_c.npy"); q = 0.36220
phi = np.load(d+"phi.npy"); phi /= np.linalg.norm(phi)
i1 = 1
M = StreakPreconditioner(W, W.project(W.from_vec(xc)), log=print, keep_dense=(i1,))
def blk(v): return W.from_vec(v)[:, i1][:, :, M.kz_idx].reshape(-1)
amask = np.isclose(np.abs(W.KX), alpha)
def nonalpha(v):
    h = W.from_vec(v); h[:, amask] = 0; return W.to_vec(h)
def D2(u, v): return G(xc+u+v, q) - G(xc+u, q) - G(xc+v, q) + G(xc, q)
t = time.time()
U, S, Vh = svd(M.dense[i1])
print(f"svd {time.time()-t:.0f}s; smallest sigma {S[-3:]}")
psi = U[:, -1]; vr = Vh[-1].conj()
pb = blk(phi)
print("phi block vs right sing. vector: |<vr,phi_b>|/|phi_b| =", abs(np.vdot(vr, pb))/np.linalg.norm(pb))
s0 = np.vdot(psi, blk(nk.dG_of(W, xc, phi)))
w2 = -M(nonalpha(0.5*D2(phi, phi)))
c3 = np.vdot(psi, blk(D2(phi, w2)))
xq = -M(Gp())
mu = np.vdot(psi, blk(D2(xq, phi)))
print(f"|w2|={np.linalg.norm(w2):.3e} |xq|={np.linalg.norm(xq):.3e}")
print(f"s0 = psi.J phi = {s0:.3e}\nmu = psi.D2G[x_q, phi] = {mu:.3e}\nc3 = psi.D2G[phi, w2] = {c3:.3e}")
r = c3/mu
print(f"c3/mu = {r:.3e}   (should be ~real)")
qcs = q - (s0/mu).real
print(f"exact pitchfork q_c* = {qcs:.7f} (eps_c* = {qcs*0.01:.8f})")
print(f"branch: q - q_c* = -(c3/mu) a^2 = {-r.real:+.4e} a^2  -> {'SUBcritical (3D branch at eps < eps_c)' if -r.real < 0 else 'SUPERcritical (3D branch at eps > eps_c)'}")
for a in (0.01, 0.038, 0.1, 0.384):
    print(f"   a={a:.3f} (rms {a/np.sqrt(xc.size):.1e}): q-q_c* = {-r.real*a*a:+.3e}, eps shift {-r.real*a*a*0.01:+.3e}")
# validity check of the 3-term ansatz: residual of G at the normal-form point, alpha and non-alpha parts
for a in (0.01, 0.038, 0.1):
    qa = qcs - r.real*a*a
    xa = xc + (qa - q)*xq + a*phi + a*a*w2
    g = G(xa, qa)
    print(f"   ansatz a={a}: |G|={np.linalg.norm(g):.2e} psi.G={abs(np.vdot(psi, blk(g))):.2e}  (|a*J phi| scale {a*np.linalg.norm(nk.dG_of(W, xc, phi)):.1e})")
