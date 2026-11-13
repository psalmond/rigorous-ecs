"""Proof-domain Fourier calculus on the torus  T = [0,Lx) x [0,4) x [0,Lz)  (S = y + 1, walls at S = 0, 2),
for the CAP of docs/CAP_PLAN_IX2_v3.md.

Coefficients:  u(x) = sum_k c_k e^{i k.x},  k = (alpha m, (pi/2) n, gamma l),  stored as arrays of shape
(3, 2M+1, 2N+1, 2L+1) indexed by (m+M, n+N, l+L)  ("band" (M, N, L)).

Symmetry group G = <wall, s1, s2>; each element acts as  u -> R u(R x + a)  with R = diag(+-1) and a half-period
shift, so on coefficients  (g c)_k = R c_{Rk} e^{i (Rk).a},  e^{i(Rk).a} = (-1)^{m,n,l pattern}  exactly.
Pseudovectors (potentials psi with u = curl psi) transform with an extra det(R).
Averaging over G uses only index flips, signs and halving: exact in binary floating point.
"""
from __future__ import annotations

import numpy as np

from .ball import Ball, fft, U, INFL, ETA

# (R, shift fractions of (Lx, 4, Lz))  -- identical to ecs.waleffe.SYMS (component signs = R)
GROUP_GENERATORS = {
    "wall": ((1, -1, 1), (0.0, 0.0, 0.0)),
    "s1": ((1, 1, -1), (0.5, 0.0, 0.0)),
    "s2": ((-1, -1, 1), (0.5, 0.5, 0.5)),
}


def _pi_ball():
    from flint import arb
    p = arb.pi()
    mid = float(p.mid())
    return mid, float((p - mid).abs_upper()) * (1 + 4 * U)


PI_MID, PI_RAD = _pi_ball()


class Space:
    def __init__(self, alpha, gamma, band, _idx=None):
        self.alpha, self.gamma = float(alpha), float(gamma)
        assert self.alpha in (0.5, 1.0, 0.25) and self.gamma in (1.0, 2.0, 0.5), "exactly representable alpha, gamma"
        self.M, self.N, self.L = band
        if _idx is None:
            m = np.arange(-self.M, self.M + 1)
            n = np.arange(-self.N, self.N + 1)
            l = np.arange(-self.L, self.L + 1)
        else:
            # sub-lattice (see Space.orbit_space): index sets symmetric about 0 and ascending, so that every
            # method below (axis flips = k -> -k, parities, wavenumber balls) acts exactly as on the full band
            m, n, l = (np.asarray(v, dtype=int) for v in _idx)
            for v in (m, n, l):
                assert np.array_equal(v, -v[::-1]) and np.all(np.diff(v) > 0)
        self.shape = (len(m), len(n), len(l))
        self.m, self.n, self.l = np.meshgrid(m, n, l, indexing="ij")
        # wavenumber balls: kx, kz exact; ky = (pi/2) n
        self.kx = Ball.exact(self.alpha * self.m.astype(float))
        self.kz = Ball.exact(self.gamma * self.l.astype(float))
        ky_mid = (PI_MID / 2) * self.n
        ky_rad = (np.abs(self.n) * PI_RAD / 2 + 2 * U * np.abs(ky_mid)) * INFL + ETA
        self.ky = Ball(ky_mid.astype(complex), ky_rad)
        self.k = [self.kx, self.ky, self.kz]
        k2 = self.kx * self.kx + self.ky * self.ky + self.kz * self.kz
        self.k2 = k2                                    # ball
        # rigorous lower/upper bounds of |k|^2 (real)
        self.k2_lo = np.maximum((k2.mid.real - k2.rad) * (1 - 8 * U), 0.0)
        self.k2_hi = k2.mid.real + k2.rad
        self.zero = (self.m == 0) & (self.n == 0) & (self.l == 0)
        self.volume_mid = 16 * PI_MID ** 2 * (0.5 / self.alpha) * (2.0 / self.gamma)   # |T| = (2pi/a)*4*(2pi/g)

    @classmethod
    def orbit_space(cls, alpha, gamma, m, n, l):
        """The sub-lattice {+-m} x {+-n} x {+-l}: closed under the group and under k -> -k, so the group average,
        make_invariant and curl of a field supported there give, entry for entry, the same floating-point values
        as on any full band containing it.  Used to build basis functions without dense full-band arrays."""
        ax = lambda a: [-abs(a), abs(a)] if a != 0 else [0]
        return cls(alpha, gamma, (abs(m), abs(n), abs(l)), _idx=(ax(m), ax(n), ax(l)))

    def volume_upper(self):
        Lx = 2 * (PI_MID + PI_RAD) / self.alpha
        Lz = 2 * (PI_MID + PI_RAD) / self.gamma
        return Lx * 4 * Lz * (1 + 8 * U)

    # ---------------------------------------------------------------- symmetry (exact)
    def _act(self, c, name, pseudo):
        R, a = GROUP_GENERATORS[name]
        out = c
        # index map k -> Rk : flip axes where R = -1 (arrays are symmetric about the centre index)
        for ax, r in enumerate(R):
            if r == -1:
                out = np.flip(out, axis=ax + 1)
        # phase e^{i (Rk).a}: with a = half periods this is (-1)^(m) etc. for the shifted directions
        ph = np.ones(self.shape)
        idx = [self.m, self.n, self.l]
        for d in range(3):
            if a[d] == 0.5:
                ph = ph * np.where((R[d] * idx[d]) % 2 == 0, 1.0, -1.0)
        sgn = np.array(R, dtype=float)
        if pseudo:
            sgn = sgn * float(np.prod(R))
        return out * ph[None] * sgn[:, None, None, None]

    def sym_project(self, c, pseudo=False):
        """Average over the group (order 8).
        float array -> float array (rounded; NOT exactly invariant -- use make_invariant for definitions);
        Ball -> Ball enclosing the exact average of every member of the input ball."""
        if isinstance(c, Ball):
            mid, rad = c.mid, c.rad
            for name in GROUP_GENERATORS:
                R, _ = GROUP_GENERATORS[name]
                r2 = rad
                for ax, rr in enumerate(R):
                    if rr == -1:
                        r2 = np.flip(r2, axis=ax + 1)
                mid = 0.5 * (mid + self._act(mid, name, pseudo))
                rad = (0.5 * (rad + r2) + 2 * U * np.abs(mid)) * INFL + ETA
            return Ball(mid, rad)
        out = c
        for name in GROUP_GENERATORS:
            out = 0.5 * (out + self._act(out, name, pseudo))
        return out

    def _group_elements(self):
        """All 8 group elements as sequences of generator names (identity = ())."""
        names = list(GROUP_GENERATORS)
        return [tuple(nm for nm, b in zip(names, bits) if b) for bits in np.ndindex(2, 2, 2)]

    def _apply_seq(self, c, seq, pseudo):
        out = c
        for nm in seq:
            out = self._act(out, nm, pseudo)
        return out

    def make_invariant(self, c, pseudo=False):
        """Return a float array that is EXACTLY (bitwise) invariant under the group, close to the average of c.
        Every orbit value is computed once (rounded) and copied to the orbit with exact +-1 factors; orbit
        entries forced to change sign by a stabiliser are set to exact 0."""
        avg = self.sym_project(np.asarray(c, complex), pseudo)
        # images of an index-marker array under each element give the orbit structure; use the action on a
        # basis-free encoding: act on (value) and on a unique-id array of the same shape
        ids = np.arange(avg.size, dtype=float).reshape(avg.shape) + 1.0
        out = np.zeros_like(avg)
        done = np.zeros(avg.shape, bool)
        flat_avg = avg.ravel()
        elems = self._group_elements()
        # for each element g: where does index j go, and with what sign?  act on ids (component sign applied)
        maps = []
        for seq in (elems if pseudo not in self.__dict__.get("_orbit_cache", {}) else []):
            img = self._apply_seq(ids.astype(complex), seq, pseudo).real
            src = np.abs(img).astype(np.int64).ravel() - 1        # (g c)_j = sign_j * c_{src_j}
            sgn = np.sign(img).ravel()
            maps.append((src, sgn))
        rep, sg = self._orbit_structure(pseudo, maps, avg.size)
        return (flat_avg[rep] * sg).reshape(avg.shape)

    def _orbit_structure(self, pseudo, maps, size):
        """Cached orbit structure: out_j = sg_j * avg_{rep_j} (sg in {+1,-1,0}, 0 where a stabiliser forces a sign
        flip).  Identical to the original per-call orbit walk (rep = first index of the orbit), computed once."""
        cache = self.__dict__.setdefault("_orbit_cache", {})
        if pseudo in cache:
            return cache[pseudo]
        rep = np.zeros(size, np.int64); sg = np.zeros(size)
        done = np.zeros(size, bool)
        for j in range(size):
            if done[j]:
                continue
            members = {j: 1.0}
            stack = [j]
            consistent = True
            while stack:
                a = stack.pop()
                for src, sgn in maps:
                    b = src[a]; sb = sgn[a] * members[a]
                    if b in members:
                        if members[b] != sb:
                            consistent = False
                    else:
                        members[b] = sb
                        stack.append(b)
            for b, sb in members.items():
                rep[b] = j; sg[b] = sb if consistent else 0.0
                done[b] = True
        cache[pseudo] = (rep, sg)
        return rep, sg

    # ---------------------------------------------------------------- calculus on balls
    def curl(self, psi: Ball) -> Ball:
        """curl psi = i k x psi_hat."""
        kx, ky, kz = self.k
        ix = lambda b: Ball(1j * b.mid, b.rad)
        return Ball(np.stack([(ix(ky * psi[2] - kz * psi[1])).mid, (ix(kz * psi[0] - kx * psi[2])).mid,
                              (ix(kx * psi[1] - ky * psi[0])).mid]),
                    np.stack([(ky * psi[2] - kz * psi[1]).rad, (kz * psi[0] - kx * psi[2]).rad,
                              (kx * psi[1] - ky * psi[0]).rad]))

    def grad_comp(self, c: Ball, d: int) -> Ball:
        """d/dx_d of a scalar coefficient field: i k_d c."""
        p = self.k[d] * c
        return Ball(1j * p.mid, p.rad)

    def leray(self, c: Ball) -> Ball:
        """c - k (k.c)/|k|^2 (k = 0 component returned as is)."""
        kc = self.k[0] * c[0] + self.k[1] * c[1] + self.k[2] * c[2]
        k2 = self.k2
        # 1/|k|^2 as a ball (k != 0): mid 1/k2mid, radius from |k|^2 bounds
        inv_mid = np.where(self.zero, 0.0, 1.0 / np.where(self.zero, 1.0, k2.mid.real))
        lo = np.where(self.zero, 1.0, self.k2_lo)
        inv_rad = np.where(self.zero, 0.0, np.abs(1.0 / np.maximum(lo, 1e-300) - inv_mid) * INFL + 8 * U * np.abs(inv_mid)) + ETA
        inv = Ball(inv_mid.astype(complex), np.abs(inv_rad))
        t = kc * inv
        out = [c[d] - self.k[d] * t for d in range(3)]
        return Ball(np.stack([o.mid for o in out]), np.stack([o.rad for o in out]))

    # ---------------------------------------------------------------- norms (upper bounds, as floats)
    def H_norm_sq_upper(self, c: Ball):
        """||grad u||^2_{L2(T)} = |T| sum |k|^2 |c_k|^2  (upper bound)."""
        w = self.k2_hi[None] * np.ones((3, 1, 1, 1))
        return self.volume_upper() * c.norm2_sq_upper(w) * (1 + 8 * U)

    def H_norm_sq_lower(self, c: Ball):
        """Lower bound of ||grad u||^2_{L2(T)} for every field in the ball c."""
        a = np.maximum(np.abs(c.mid) * (1 - 4 * U) - c.rad, 0.0)
        s = (self.k2_lo[None] * a * a)
        Lx = 2 * (PI_MID - PI_RAD) / self.alpha
        Lz = 2 * (PI_MID - PI_RAD) / self.gamma
        return float(Lx * 4 * Lz * s.sum() * (1 - 4 * (s.size + 16) * U))

    def L2_norm_sq_upper(self, c: Ball):
        return self.volume_upper() * c.norm2_sq_upper() * (1 + 8 * U)

    def Hstar_norm_sq_upper(self, c: Ball):
        """Dual norm of the functional v -> (c, v)_{L2} on H, c already projected onto (closure of) H:
        |T| sum_{k != 0} |k|^-2 |c_k|^2.  The k = 0 component pairs to zero with every v in H (H contains no
        constants), so it is ignored."""
        w = np.where(self.zero, 0.0, 1.0 / np.maximum(self.k2_lo, 1e-300))[None] * np.ones((3, 1, 1, 1))
        return self.volume_upper() * c.norm2_sq_upper(w) * (1 + 8 * U)

    # ---------------------------------------------------------------- grids (ball FFT)
    def grid_sizes(self, factor=4):
        """Power-of-2 grid sizes P >= factor*band + 2 in each direction (factor 4: exact quadratic products)."""
        def p2(x):
            p = 1
            while p < x:
                p *= 2
            return p
        return p2(factor * self.M + 2), p2(factor * self.N + 2), p2(factor * self.L + 2)

    def to_grid(self, c: Ball, P) -> Ball:
        """Point values u(x_j) on the P-grid: u_j = sum_k c_k e^{i k x_j} (exact if P >= 2*band+1)."""
        lead = c.shape[:-3]
        A = Ball(np.zeros(lead + tuple(P), complex), np.zeros(lead + tuple(P)))
        im = self.m % P[0]; inn = self.n % P[1]; il = self.l % P[2]
        A.mid[..., im, inn, il] = c.mid
        A.rad[..., im, inn, il] = c.rad
        nd = len(lead)
        for ax, p in zip(range(nd, nd + 3), P):
            A = fft(A, ax, inverse=True)
            A = A.scale_pow2(p.bit_length() - 1)      # undo the 1/N of the inverse transform
        return A

    def from_grid(self, A: Ball, out_space: "Space") -> Ball:
        """Coefficients c_k = (1/|P|) sum_j u_j e^{-i k x_j}, restricted to out_space's band
        (exact for band-limited data whose band fits the grid without aliasing)."""
        P = A.shape[-3:]
        nd = len(A.shape) - 3
        B = A
        for ax, p in zip(range(nd, nd + 3), P):
            B = fft(B, ax, inverse=False).scale_pow2(-(p.bit_length() - 1))
        im = out_space.m % P[0]; inn = out_space.n % P[1]; il = out_space.l % P[2]
        return Ball(B.mid[..., im, inn, il], B.rad[..., im, inn, il])


def embed(c: Ball, src: Space, dst: Space) -> Ball:
    """Zero-pad (or must fit) coefficients of src's band into dst's (larger) band."""
    assert src.M <= dst.M and src.N <= dst.N and src.L <= dst.L
    lead = c.shape[:-3]
    out = Ball(np.zeros(lead + dst.shape, complex), np.zeros(lead + dst.shape))
    sl = (Ellipsis, slice(dst.M - src.M, dst.M + src.M + 1), slice(dst.N - src.N, dst.N + src.N + 1),
          slice(dst.L - src.L, dst.L + src.L + 1))
    out.mid[sl] = c.mid
    out.rad[sl] = c.rad
    return out
