"""Gates M1-M8 for the graded (mapped) solver.  Criteria: docs/GATES_IX1b_mapped.md."""
import os, sys, time
import numpy as np
import scipy.fft as sf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs.waleffe import Waleffe, SYMS
from ecs.mapped import WaleffeMapped, from_uniform

rng = np.random.default_rng(7)
res = []
def report(name, val, crit, ok):
    print(f"{name:4s} {'PASS' if ok else 'FAIL'}  value={val:.3e}  criterion: {crit}", flush=True); res.append(ok)

t0 = time.time()
Lx, Lz, Re = 2*np.pi, np.pi, 600.0
# ---- M1 tie at a=0
Wu = Waleffe(Lx, Lz, 16, 32, 16, Re)
Wm0 = WaleffeMapped(Lx, Lz, 16, 32, 16, Re, a=0.0, dealias_s=True)
uh = Wu.project(Wu.lamh + 0.2*Wu.spec(rng.standard_normal((3,16,32,16))))
hm = sf.ifft(uh, axis=2)
r_u = sf.ifft(Wu.rhs(uh), axis=2); r_m = Wm0.rhs(hm)
m1 = np.linalg.norm(r_u - r_m)/np.linalg.norm(r_u)
report("M1", m1, "a=0 mapped rhs == uniform rhs, rel <= 1e-12", m1 <= 1e-12)

# ---- mapped instance a=0.6
W = WaleffeMapped(Lx, Lz, 16, 48, 16, Re, a=0.6)
def rnd(amp=0.2):
    return W.spec(amp*rng.standard_normal((3,W.Nx,W.Ny,W.Nz)))
# ---- M2 projection
h = rnd(); p1 = W.project(h); p2 = W.project(p1)
idem = W.norm(p2-p1)/W.norm(p1)
divp = np.max(np.abs(W.div(p1)))/np.max(np.abs(p1))
v = rnd(); orth = abs(W.inner(W.project(v), v - W.project(v)))/(W.norm(v)**2)
symd = max(W.norm(W.apply_sym(p1, s)-p1) for s in W.syms)/W.norm(p1)
m2 = max(idem, divp, orth, symd)
print(f"     idem={idem:.1e} div={divp:.1e} J-orth={orth:.1e} sym={symd:.1e}")
report("M2", m2, "projection idempotent/div-free/J-orthogonal/symmetric <= 1e-12", m2 <= 1e-12)
# ---- M3 equivariance (no symmetry imposed)
Wn = WaleffeMapped(Lx, Lz, 16, 48, 16, Re, a=0.6, syms=())
hn = Wn.project(Wn.lamh + Wn.spec(0.3*rng.standard_normal((3,16,48,16))))
worst = 0.0
for s in SYMS:
    a_ = Wn.rhs(Wn.apply_sym(hn, s)); b_ = Wn.apply_sym(Wn.rhs(hn), s)
    worst = max(worst, Wn.norm(a_-b_)/Wn.norm(b_))
report("M3", worst, "rhs(S u) = S rhs(u), rel <= 1e-12", worst <= 1e-12)
# ---- M4 skewness
u = W.project(W.lamh + rnd()); N = W.nonlin(u)
m4 = abs(W.inner(N, u))/(W.norm(N)*W.norm(u))
report("M4", m4, "<N(u),u>_J / (|N||u|) <= 1e-13", m4 <= 1e-13)
# ---- M5 Jacobian
vv = W.project(rnd(0.1)); Jv = W.dnonlin(u, vv)
fd = (W.nonlin(u+1e-3*vv) - W.nonlin(u-1e-3*vv))/2e-3
m5 = W.norm(fd-Jv)/W.norm(Jv)
report("M5", m5, "central-FD Jacobian <= 1e-8", m5 <= 1e-8)
# ---- M6 laminar residual vs Ny
vals = []
for Ny in (32, 48, 64):
    Wl = WaleffeMapped(Lx, Lz, 8, Ny, 8, Re, a=0.6)
    vals.append(Wl.norm(Wl.rhs(Wl.project(Wl.lamh)))/Wl.norm(Wl.lamh)*Re)
print("     laminar residual*Re at Ny=32,48,64: " + " ".join(f"{x:.1e}" for x in vals))
report("M6", vals[-1], "laminar residual (x Re) <= 1e-10 at Ny=64, decreasing", vals[-1] <= 1e-10 and vals[0] > vals[1] > vals[2] or vals[-1] < 1e-13)
# ---- M7 interpolation round trip at Ny=128
Wc = Waleffe(Lx, Lz, 16, 32, 16, Re)
uc = Wc.project(Wc.spec(rng.standard_normal((3,16,32,16))))
Wf = WaleffeMapped(Lx, Lz, 16, 128, 16, Re, a=0.6, syms=())
hf = from_uniform(Wc, uc, Wf)
# evaluate hf back at the uniform y-grid: invert y(s) by Newton, then Fourier-interpolate in s
yt = Wc.y; st = yt.copy()
for _ in range(50):
    st = st - (st - (Wf.a/np.pi)*np.sin(np.pi*st) - yt)/(1 - Wf.a*np.cos(np.pi*st))
ms = sf.fftfreq(Wf.Ny)*Wf.Ny; ks = 2*np.pi*ms/4.0; keep = np.abs(ms) < Wf.Ny/2
C = sf.fft(hf, axis=2)
E = np.exp(1j*np.outer(st+1.0, ks[keep]))/Wf.Ny
back = np.einsum("jk,cxkz->cxjz", E, C[:,:,keep,:])
ref = sf.ifft(uc, axis=2)
m7 = np.max(np.abs(back-ref))/np.max(np.abs(ref))
report("M7", m7, "uniform -> mapped(Ny=128,a=0.6) -> uniform round trip <= 1e-10", m7 <= 1e-10)
# ---- M8 energy budget
W8 = WaleffeMapped(Lx, Lz, 16, 48, 16, 150.0, a=0.6)
h0 = W8.project(W8.lamh + W8.spec(0.05*rng.standard_normal((3,16,48,16))))
h0, _ = W8.step(h0, 0.002, 250)
mis = []
for dt in (0.01, 0.005):
    n = int(round(1.0/dt)); h = h0.copy(); E0 = W8.energy(h); Pp=[]; D=[]; Nm=None
    for k in range(n):
        Pp.append(W8.input_power(h)); D.append(W8.dissipation(h)/W8.Re); h, Nm = W8.step(h, dt, 1, Nm)
    Pp.append(W8.input_power(h)); D.append(W8.dissipation(h)/W8.Re); Pp=np.array(Pp); D=np.array(D)
    pred = dt*(Pp.sum()-0.5*(Pp[0]+Pp[-1]) - (D.sum()-0.5*(D[0]+D[-1])))
    mis.append(abs(W8.energy(h)-E0-pred)/(dt*D.mean()*n))
print(f"     budget mismatch dt=0.01: {mis[0]:.2e}  dt=0.005: {mis[1]:.2e}  ratio {mis[0]/mis[1]:.2f}")
report("M8", mis[1], "mismatch <= 1e-4, ratio >= 3", mis[1] <= 1e-4 and mis[0]/mis[1] >= 3)
print(f"elapsed {time.time()-t0:.1f}s"); print("ALL PASS" if all(res) else "SOME FAIL")
