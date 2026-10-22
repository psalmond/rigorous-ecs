"""Floating-point feasibility study for the IX-2 computer-assisted proof (energy framework, CAP_PLAN_IX2.md).
NOT rigorous: sampled maxima, interpolation residuals.  Purpose: size the proof and the rented machine.

For an equilibrium found on the graded grid:
  1. Uniform-Fourier representation (a = 0, as the proof needs): truncation residual |G| and wall-normal
     spectral tail after exact interpolation onto uniform grids of increasing Ny (no re-solve).
  2. Strain of the full flow u: s_minus = max over the domain of (-lambda_min(sym grad u)), on a fine grid.
  3. Tail radius K with K^2/Re = margin * s_minus (viscous coercivity beats the non-skew strain term).
  4. Finite block: Fourier modes with |k| < K in the symmetric subspace; unknowns ~ 2 (div-free) per mode
     / 8 (symmetry group {wall, s1, s2} has order 8); dense memory and flop counts.

Usage: python scripts/cap_feasibility.py STATE.npy Re a_src NxA NyA NzA label
"""
import sys, os, json, time; import numpy as np, scipy.fft as sf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs.mapped import WaleffeMapped, remap

X0, Re, a_src = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
NA = tuple(map(int, sys.argv[4:7])); label = sys.argv[7]
alpha, gamma = 0.5, 2.0
out = {"label": label, "Re": Re}
def P(*s): print(*s, flush=True)

WA = WaleffeMapped(2*np.pi/alpha, 2*np.pi/gamma, *NA, Re, a=a_src)
hA = WA.project(WA.from_vec(np.load(X0)))
fA = WA.project(WA.fh)
gA = WA.from_vec(np.load(X0)) + WA.stokes_solve(WA.nonlin(hA) + fA)
P(f"=== {label}: Re={Re}, source grid {NA} a={a_src}; |G| on source = {np.linalg.norm(WA.phys(gA))/np.sqrt(3*np.prod(NA)):.2e}")

# ---- 1. uniform Fourier representation
rows = []
for Ny in (64, 96, 128, 160, 192):
    WB = WaleffeMapped(WA.Lx, WA.Lz, NA[0], Ny, NA[2], Re, a=0.0)
    hB = remap(WA, hA, WB)
    gB = hB + WB.stokes_solve(WB.nonlin(hB) + WB.project(WB.fh))
    rms = np.linalg.norm(WB.phys(gB))/np.sqrt(3*NA[0]*Ny*NA[2])
    ms = np.rint(np.abs(sf.fftfreq(Ny)*Ny)).astype(int)
    Cs = np.abs(sf.fft(hB, axis=2)).max(axis=(0, 1, 3))/(NA[0]*Ny*NA[2])
    tail = float(Cs[ms >= Ny//2 - 4].max())
    rows.append(dict(Ny=Ny, G=float(rms), ytail=tail))
    P(f"   uniform Ny={Ny:4d}: interpolation residual |G| = {rms:.2e}   y-spectrum tail (last 4 shells) = {tail:.1e}")
    del WB, hB, gB
out["uniform"] = rows

# ---- 2. strain on a fine uniform grid (zero-padded 3/2 in x, z; Ny = 192)
WF = WaleffeMapped(WA.Lx, WA.Lz, 3*NA[0]//2, 192, 3*NA[2]//2, Re, a=0.0)
hF = remap(WA, hA, WF)
G = np.empty((3, 3) + (WF.Nx, WF.Ny, WF.Nz))
for c in range(3):
    G[c] = WF.phys(WF.grad(hF[c]))
S = 0.5*(G + G.transpose(1, 0, 2, 3, 4))
lam = np.linalg.eigvalsh(np.moveaxis(S.reshape(3, 3, -1), -1, 0))
s_minus = float(-lam[:, 0].min()); s_plus = float(lam[:, 2].max())
u = WF.phys(hF)
umax = float(np.sqrt((u**2).sum(0)).max())
P(f"   strain (fine grid {WF.Nx}x{WF.Ny}x{WF.Nz}): s_minus = max(-lambda_min) = {s_minus:.4f};  max lambda_max = {s_plus:.4f};  max|u| = {umax:.3f}")
out.update(s_minus=s_minus, s_plus=s_plus, umax=umax)

# ---- 3./4. tail radius and finite block
def count_modes(K):
    mmax = int(K/alpha) + 1; nmax = int(K/(np.pi/2)) + 1; lmax = int(K/gamma) + 1
    m = np.arange(-mmax, mmax+1)[:, None, None]*alpha
    n = np.arange(-nmax, nmax+1)[None, :, None]*(np.pi/2)
    l = np.arange(-lmax, lmax+1)[None, None, :]*gamma
    return int(((m**2 + n**2 + l**2) < K**2).sum()), (mmax, nmax, lmax)
blk = []
for margin in (1.0, 1.25, 1.5):
    K = np.sqrt(margin*Re*s_minus)
    nm, ext = count_modes(K)
    nu = 2*nm/8
    mem = nu**2*8/1e9
    blk.append(dict(margin=margin, K=float(K), modes=nm, extent=ext, unknowns=int(nu), dense_GB=mem, flops_n3=nu**3))
    P(f"   margin {margin:.2f}: K = {K:.1f} (|m|<={ext[0]}, |n|<={ext[1]}, |l|<={ext[2]}); modes |k|<K: {nm:,}; "
      f"unknowns ~ {int(nu):,}; one dense float64 matrix {mem:.1f} GB; n^3 = {nu**3:.1e} flops")
out["block"] = blk
os.makedirs(os.path.join(os.path.dirname(__file__), "..", "results", "cap_feasibility"), exist_ok=True)
json.dump(out, open(os.path.join(os.path.dirname(__file__), "..", "results", "cap_feasibility", f"{label}.json"), "w"), indent=1)
P("=== end")
