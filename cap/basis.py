"""Explicit real basis of  H cap {band}  (and of V_N = H cap {|k| < K_N}):  phi = curl(Psi),  Psi a real
G-pseudo-invariant potential supported on one k-orbit (and its negative).

Construction (per k-orbit O, with dominant axis c = argmax_d |k_d|, potential components a, b != c):
   candidates  Psi = e_d [e^{ik.x} + conj]  and  e_d [i e^{ik.x} + conj]  for d in {a, b},
   made exactly pseudo-invariant (orbit copy with exact +-1), deduplicated by an independence test on the
   orbit block.  curl(e_a e^{ikx}), curl(e_b e^{ikx}) are independent unless k || e_c... which cannot happen
   for a, b != c except when k is along e_c, where k x e_a, k x e_b are still independent.  So the curls span
   the two-dimensional divergence-free space at each k.
Basis vectors are float coefficient arrays of the POTENTIAL (exact); velocities are curl(Psi) in balls.
"""
from __future__ import annotations

import numpy as np

from .ball import Ball
from .fourier import Space


def _kmag_float(S, m, n, l):
    return np.sqrt((S.alpha * m) ** 2 + (np.pi / 2 * n) ** 2 + (S.gamma * l) ** 2)


def invariant_potential_basis(S: Space, K=None, sparse=False):
    """List of exactly pseudo-invariant real potential coefficient arrays (3, *S.shape) spanning, through curl,
    H restricted to S's band (and |k| < K if given).  Returns potentials (nb, 3, *shape) and a list of the
    representative (m, n, l) of each vector."""
    seen = np.zeros(S.shape, bool)
    out = []
    reps = []
    M, N, L = S.M, S.N, S.L
    order = sorted(((m, n, l) for m in range(-M, M + 1) for n in range(-N, N + 1) for l in range(-L, L + 1)),
                   key=lambda t: (_kmag_float(S, *t), t))
    for (m, n, l) in order:
        if (m, n, l) == (0, 0, 0):
            continue
        if K is not None and _kmag_float(S, m, n, l) >= K:
            continue
        i0, j0, k0 = m + M, n + N, l + L
        if seen[i0, j0, k0]:
            continue
        kd = np.array([abs(S.alpha * m), abs(np.pi / 2 * n), abs(S.gamma * l)])
        c = int(np.argmax(kd))
        comps = [d for d in range(3) if d != c]
        block = []
        for d in comps:
            for phase in (1.0, 1j):
                psi = np.zeros((3,) + S.shape, complex)
                psi[d, i0, j0, k0] += phase
                psi[d, 2 * M - i0, 2 * N - j0, 2 * L - k0] += np.conj(phase)       # real field
                psi = S.make_invariant(psi, pseudo=True)
                if np.abs(psi).max() == 0:
                    continue
                block.append(psi)
        # mark the orbit (support of the symmetrised candidates) as seen
        support = np.zeros(S.shape, bool)
        for b in block:
            support |= np.abs(b).max(axis=0) > 0
        support[i0, j0, k0] = True
        support[2 * M - i0, 2 * N - j0, 2 * L - k0] = True
        seen |= support
        if not block:
            continue
        # independence of the VELOCITIES (curl) within the orbit: numerical rank with a generous threshold
        vel = []
        for b in block:
            v = S.curl(Ball.exact(b)).mid
            vel.append(v.ravel())
        V = np.array(vel)
        keep = []
        Q = []
        for idx, row in enumerate(V):
            r = row.copy()
            for q in Q:
                r = r - np.vdot(q, r) * q
            nr = np.linalg.norm(r)
            if nr > 1e-8 * max(1.0, np.linalg.norm(row)):
                Q.append(r / nr)
                keep.append(idx)
        for idx in keep:
            if sparse:
                from scipy import sparse as sp
                out.append(sp.csr_matrix(block[idx].reshape(1, -1)))
            else:
                out.append(block[idx])
            reps.append((m, n, l))
    if sparse:
        from scipy import sparse as sp
        return sp.vstack(out).tocsr(), reps
    return np.array(out), reps
