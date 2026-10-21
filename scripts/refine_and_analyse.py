"""Refine an equilibrium to finer grids by spectral interpolation + Newton, and
analyse it: residual, spectral decay per direction (W2), unstable eigenvalues
in the symmetric subspace (W4), energy / dissipation / input.

Usage: python scripts/refine_and_analyse.py STATE.npy alpha gamma Re Nx Ny Nz  NX2 NY2 NZ2 [NX3 NY3 NZ3 ...]
"""

import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from ecs import continuation as ct  # noqa: E402
from ecs import newton as nk  # noqa: E402
from ecs.waleffe import Waleffe  # noqa: E402


def pad(W_from, W_to, uh):
    """Spectral interpolation (exact for band-limited fields)."""
    out = np.zeros((3, W_to.Nx, W_to.Ny, W_to.Nz), complex)
    def idx(N, M):
        m = np.rint(np.fft.fftfreq(N) * N).astype(int)
        keep = np.abs(m) < N / 2  # drop Nyquist
        return np.where(keep)[0], (m[keep] % M)
    ix, jx = idx(W_from.Nx, W_to.Nx)
    iy, jy = idx(W_from.Ny, W_to.Ny)
    iz, jz = idx(W_from.Nz, W_to.Nz)
    scale = (W_to.Nx * W_to.Ny * W_to.Nz) / (W_from.Nx * W_from.Ny * W_from.Nz)
    for c in range(3):
        out[c][np.ix_(jx, jy, jz)] = uh[c][np.ix_(ix, iy, iz)] * scale
    return W_to.project(out)


def spectra(W, uh):
    """max |coefficient| (normalised) versus |mode index| along each axis."""
    n = W.Nx * W.Ny * W.Nz
    a = np.abs(uh).max(axis=0) / n
    mx = np.rint(np.abs(np.fft.fftfreq(W.Nx) * W.Nx)).astype(int)
    my = np.rint(np.abs(np.fft.fftfreq(W.Ny) * W.Ny)).astype(int)
    mz = np.rint(np.abs(np.fft.fftfreq(W.Nz) * W.Nz)).astype(int)
    sx = [a[mx == m].max() for m in range(mx.max() + 1)]
    sy = [a[:, my == m].max() for m in range(my.max() + 1)]
    sz = [a[:, :, mz == m].max() for m in range(mz.max() + 1)]
    return sx, sy, sz


def solve(W, x0, tag, log):
    Linv = -W.Re * W.K2inv
    fP = W.project(W.fh)

    def G(x, p):
        uh = W.project(W.from_vec(x))
        return W.phys(W.from_vec(x) + Linv[None] * (W.nonlin(uh) + fP)).ravel()

    def J(x, p, v):
        return nk.dG_of(W, x, v)

    return ct.newton_fixed(G, J, x0, 0.0, tol=1e-12, maxit=20, log=log)


if __name__ == "__main__":
    path = sys.argv[1]
    alpha, gamma, Re = map(float, sys.argv[2:5])
    grids = [tuple(map(int, sys.argv[i:i + 3])) for i in range(5, len(sys.argv), 3)]
    outdir = os.path.join(os.path.dirname(path), "refine")
    os.makedirs(outdir, exist_ok=True)
    logf = open(os.path.join(outdir, "log.txt"), "a")

    def P(*a):
        s = " ".join(str(t) for t in a)
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    Wprev = Waleffe(2 * np.pi / alpha, 2 * np.pi / gamma, *grids[0], Re)
    uh = Wprev.project(Wprev.from_vec(np.load(path)))
    summary = []
    for gi, g in enumerate(grids):
        W = Waleffe(2 * np.pi / alpha, 2 * np.pi / gamma, *g, Re)
        x0 = W.to_vec(pad(Wprev, W, uh)) if gi > 0 else W.to_vec(uh)
        t0 = time.time()
        x, ok = solve(W, x0, f"{g}", P)
        uh = W.project(W.from_vec(x))
        rel, _ = nk.true_residual(W, x)
        d = uh - W.lamh
        mask3d = W.KX != 0
        E, E3 = W.energy(d), 0.5 * W.norm(d * mask3d[None]) ** 2
        Diss = W.dissipation(uh) / Re
        Din = W.input_power(uh)
        sx, sy, sz = spectra(W, uh)
        P(f"grid {g}: converged={ok} ({time.time()-t0:.0f}s)  |R|/|u|={rel:.2e}  E'={E:.8e}  E3d={E3:.8e}  D={Diss:.8e}  I={Din:.8e}  D/D_lam={Diss/(np.pi**2/4/Re):.8f}")
        P("   max|coef| vs |m|  x: " + " ".join(f"{v:.1e}" for v in sx))
        P("                     y: " + " ".join(f"{v:.1e}" for v in sy))
        P("                     z: " + " ".join(f"{v:.1e}" for v in sz))
        np.save(os.path.join(outdir, f"EQ_{g[0]}x{g[1]}x{g[2]}.npy"), x)
        summary.append(dict(grid=g, converged=bool(ok), rel_residual=rel, E=E, E3d=E3, D=Diss, I=Din))
        Wprev = W
    # eigenvalues on the finest grid
    t0 = time.time()
    ev = nk.eigs_timestepper(Wprev, Wprev.to_vec(uh), k=8, T=4.0, dt=0.02)
    nun = sum(1 for l, r in ev if l.real > 0)
    P(f"eigenvalues on {grids[-1]} ({time.time()-t0:.0f}s), symmetric subspace, all kx: " + "  ".join(f"{l.real:+.5f}{l.imag:+.4f}i" for l, r in ev))
    P(f"unstable count (among the 8 rightmost) = {nun}")
    summary.append(dict(unstable=nun, eigs=[[l.real, l.imag] for l, r in ev]))
    json.dump(summary, open(os.path.join(outdir, "summary.json"), "w"), indent=1, default=float)
