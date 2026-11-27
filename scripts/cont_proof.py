"""FLOAT continuation of the target-A branch in Re, done directly in the proof basis (step A2 of handoff v10).

Nothing here is trusted: it produces candidate states and floating-point estimates.  The proof run measures
every candidate a posteriori, as it did at Re = 250.

    python scripts/cont_proof.py M N L  Re1,Re2,...  [--report Re,...] [--start STATE.npy Re0 M0 N0 L0]

Starts from results/cap_targetA/psi1.npy (Re = 250, band (13,28,18)) cut to the band (M, N, L), converges there,
then walks through the list of Reynolds numbers with a tangent predictor and Newton/chord corrections
(Galerkin equations in the invariant divergence-free basis of cap/scale.py; dense LU).
At every Re in --report (default: all) the matrix is assembled again at the converged state and
    Lambda = ||L^{-1}||_{H* -> H}  on the band  (power iteration on  G A^{-T} G A^{-1},  G = H Gram)
is estimated.  Output: results/contProof_M_N_L/{psi_ReXXX.npy, branch.json}.
"""
import argparse, json, os, sys, time
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from scipy.sparse.linalg import splu
from cap.ball import Ball
from cap.fourier import Space
from cap import state as st, scale
from cap.linear import Problem, _coef

T0 = time.time()


def P(*s):
    print(f"[{(time.time()-T0)/60:6.1f}m]", *s, flush=True)


class Cont:
    def __init__(self, band):
        self.S = S = Space(0.5, 2.0, band)
        self.B = B = scale.build_basis(S, log=P)
        scale.check_invariance(B)
        self.vol = S.volume_mid
        self.shape = (3,) + S.shape
        self.lam = st.laminar_coeffs(S).mid
        self.k2 = S.k2.mid.real
        self.Bc = B.Bm.conj().tocsr(); self.BT = B.Bm.T.tocsr()
        self.G = (B.GH[0] * self.vol).tocsc()                # H Gram, |T| included
        self.Glu = splu(self.G)
        self.GLlu = splu(B.GL[0].tocsc())
        self.lu = None

    def from_velocity(self, v):
        a = self.GLlu.solve((self.Bc @ v.ravel()).real)
        err = float(np.abs(self.BT @ a - v.ravel()).max())
        return a, err

    def potential(self, a):
        return self.S.make_invariant((self.B.Psi.T @ a).reshape(self.shape), pseudo=True)

    def residual(self, a, Re):
        """e_i = <F(u), b_i>, its H* norm on the band, and the linearisation data at u."""
        u = self.lam + (self.BT @ a).reshape(self.shape)
        prob = Problem(Ball.exact(u), self.S, Re, 0.0, 0.1, self.S)
        adv = np.zeros((3,) + prob.P, complex)
        for i in range(3):
            for j in range(3):
                adv[i] += prob.ug[j] * prob.gradu[i][j]
        F = _coef(adv, self.S) + (u - self.lam) * self.k2[None] / Re        # f = -Lap U_lam / Re
        e = self.vol * (self.Bc @ F.ravel()).real
        return e, float(np.sqrt(e @ self.Glu.solve(e))), prob

    def assemble(self, prob):
        self.lu = None                                       # free the old factorisation first
        t = time.time()
        A, mm = scale.galerkin_parallel(prob, self.B, log=lambda *s: None)
        lu, piv = scale.lu_inplace(A, log=lambda *s: None)
        self.lu, self.piv, self._mm = lu, piv, mm
        return time.time() - t

    def solve(self, rhs, trans=0):
        return scale.lu_solve(self.lu, self.piv, np.asfortranarray(np.asarray(rhs, float)[:, None].copy()), trans=trans)[:, 0]

    def hnorm(self, a):
        return float(np.sqrt(a @ (self.G @ a)))

    def newton(self, a, Re, tol=1e-12, max_it=30, fresh=True):
        """Newton with chord steps: the matrix is rebuilt only when the last step did not contract by 5."""
        e, rn, prob = self.residual(a, Re)
        hist = [rn]; nasm = 0
        need = fresh or self.lu is None
        for it in range(max_it):
            if rn < tol:
                break
            if need:
                dt = self.assemble(prob); nasm += 1
            da = self.solve(-e)
            a2 = a + da
            e2, rn2, prob2 = self.residual(a2, Re)
            if not np.isfinite(rn2) or rn2 > 2 * rn:
                if not need:                                 # chord step failed: retry from the same point with a new matrix
                    need = True; continue
                P(f"      Newton diverged at Re = {Re} (residual {rn:.2e} -> {rn2:.2e})")
                return a, hist, nasm, False
            need = rn2 > 0.2 * rn
            a, e, rn, prob = a2, e2, rn2, prob2
            hist.append(rn)
        return a, hist, nasm, rn < tol

    def Linv_norm(self, its=60):
        x = np.random.default_rng(0).standard_normal(self.B.nb)
        lam_prev = 0.0
        for it in range(its):
            x /= np.sqrt(x @ self.Glu.solve(x))              # ||g||_H* = 1
            w = self.solve(x)                                # a = A^{-1} e
            lam = w @ (self.G @ w)                           # ||a||_H^2
            x = self.G @ self.solve(self.G @ w, trans=1)
            if abs(lam - lam_prev) < 1e-10 * lam:
                break
            lam_prev = lam
        return float(np.sqrt(lam)), it + 1

    def tangent(self, a, Re):
        """du/dRe:  A t = -dF/dRe,  dF/dRe = -(u - U_lam) |k|^2 / Re^2."""
        return self.solve(self.G @ a / Re ** 2)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("band", type=int, nargs=3)
    ap.add_argument("res", help="comma-separated Reynolds numbers, in the order to visit")
    ap.add_argument("--report", default=None)
    ap.add_argument("--start", nargs=5, default=None, metavar=("PSI", "RE0", "M0", "N0", "L0"))
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    band = tuple(args.band)
    Res = [float(r) for r in args.res.split(",")]
    report = set(Res) if args.report is None else {float(r) for r in args.report.split(",")}
    out = args.out or os.path.join(ROOT, "results", "contProof_%d_%d_%d" % band)
    os.makedirs(out, exist_ok=True)
    if args.start:
        psi_path, Re0, band0 = args.start[0], float(args.start[1]), tuple(int(x) for x in args.start[2:])
    else:
        psi_path, Re0, band0 = os.path.join(ROOT, "results", "cap_targetA", "psi1.npy"), 250.0, (13, 28, 18)
    P(f"=== continuation in the proof basis: band {band}, start {os.path.relpath(psi_path, ROOT)} (Re = {Re0:g}, band {band0}), visiting {Res}")
    C = Cont(band)
    S0 = Space(0.5, 2.0, band0)
    v0 = S0.curl(Ball.exact(np.load(psi_path))).mid
    M, N, L = band; M0, N0, L0 = band0
    v = np.zeros(C.shape, complex)
    m, n, l = min(M, M0), min(N, N0), min(L, L0)
    v[:, M - m:M + m + 1, N - n:N + n + 1, L - l:L + l + 1] = v0[:, M0 - m:M0 + m + 1, N0 - n:N0 + n + 1, L0 - l:L0 + l + 1]
    a, err = C.from_velocity(v)
    P(f"   {C.B.nb} functions; start state cut to the band, reconstruction error {err:.1e}, ||u - U_lam||_H = {C.hnorm(a):.6f}")
    pts = []
    fbranch = os.path.join(out, "branch.json")
    Re_prev, t_prev = None, None
    for Re in [Re0] + Res if Re0 not in Res else Res:
        a_pred = a if t_prev is None else a + (Re - Re_prev) * t_prev
        a_new, hist, nasm, ok = C.newton(a_pred, Re)
        P(f"Re = {Re:8.3f}: Newton {'converged' if ok else 'FAILED'}: residual {hist[0]:.2e} -> {hist[-1]:.2e} in {len(hist)-1} steps, {nasm} matrices"
          + ("" if t_prev is None else f"; predictor error ||a - a_pred||_H = {C.hnorm(a_new - a_pred):.2e}, step ||da||_H = {C.hnorm(a_new - a):.3e}"))
        if not ok:
            break
        a = a_new
        rec = dict(Re=Re, band=list(band), residual=hist[-1], newton_steps=len(hist) - 1, matrices=nasm, dist_lam_H=C.hnorm(a))
        if Re in report:
            e, rn, prob = C.residual(a, Re)
            dt = C.assemble(prob)                            # at the converged state
            Lam, its = C.Linv_norm()
            rec.update(Linv=Lam, power_its=its)
            np.save(os.path.join(out, f"psi_Re{Re:07.3f}.npy"), C.potential(a))
            P(f"      Lambda = ||L^-1|| ~ {Lam:.6e}  (power its {its}; assembly + LU {dt:.0f}s); state saved")
        t_prev = C.tangent(a, Re); Re_prev = Re
        rec.update(tangent_H=C.hnorm(t_prev))
        pts.append(rec)
        json.dump(pts, open(fbranch, "w"), indent=1)
    P(f"=== done: {len(pts)} points; {fbranch}")
