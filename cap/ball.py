"""Midpoint-radius ("ball") complex arrays with rigorous rounding-error accounting, and a ball FFT.

Rounding model (documented assumptions, to be checked by the reviewer):
  * IEEE-754 binary64, round-to-nearest, numpy elementwise ops.  CORRECTION 2026-11-19 (audit A0, comment only): an
    earlier version of this line said "no FMA contraction in numpy ufuncs".  That is false: numpy 2.5.3 array loops
    for complex multiplication use FMA on the AVX-512 machine tested (tests/test_audit_A0.py, T1).  No bound below
    depends on it: see the complex-multiplication line.
  * Unit roundoff u = 2^-53.  For real ops: fl(a op b) = (a op b)(1 + e), |e| <= u (normal range).
  * Complex add/sub: componentwise, |fl(z+w) - (z+w)| <= u |z+w|.
  * Complex mul (numpy: (ac-bd) + i(ad+bc)): |fl(zw) - zw| <= sqrt(5) u |z||w|  (Brent-Percival-Zimmermann 2007)
    without FMA.  With or without FMA on either product of each component, elementary bounds give
    |fl(zw) - zw| <= (1 + sqrt2) u (1 + u) |z||w| < 2.42 u |z||w|   (docs/AUDIT_A0_2026-11-19.md, finding F1).
    We use 4u|z||w|, with |z|, |w| from np.abs, which is assumed accurate to 4u (observed: 2.2u).
  * Underflow: absolute error <= 2^-1074 per op; covered by adding ETA to every radius.
  * Radius arithmetic is itself rounded (nonnegative terms, round-to-nearest): every radius expression below
    uses <= 8 ops, so the true value is <= computed * (1+u)^8 <= computed * (1 + 16u).  We inflate by INFL.
A Ball represents the set { z : |z - mid| <= rad } elementwise (complex modulus).  Every operation returns a
ball containing all results of the exact operation applied to members of the operand balls.
"""
from __future__ import annotations

import numpy as np

U = 2.0 ** -53
INFL = 1.0 + 16 * U
ETA = 1e-300


class Ball:
    __slots__ = ("mid", "rad")

    def __init__(self, mid, rad=None):
        self.mid = np.asarray(mid, dtype=np.complex128)
        self.rad = np.zeros(self.mid.shape) if rad is None else np.asarray(rad, dtype=np.float64)

    # ---- construction helpers
    @staticmethod
    def exact(x):
        """Ball around exactly representable data (radius 0)."""
        return Ball(x, np.zeros(np.shape(x)))

    def copy(self):
        return Ball(self.mid.copy(), self.rad.copy())

    @property
    def shape(self):
        return self.mid.shape

    def __getitem__(self, idx):
        return Ball(self.mid[idx], self.rad[idx])

    def __setitem__(self, idx, val):
        self.mid[idx] = val.mid
        self.rad[idx] = val.rad

    def reshape(self, *s):
        return Ball(self.mid.reshape(*s), self.rad.reshape(*s))

    def moveaxis(self, a, b):
        return Ball(np.moveaxis(self.mid, a, b), np.moveaxis(self.rad, a, b))

    def conj(self):
        return Ball(np.conj(self.mid), self.rad.copy())

    def absmax(self):
        """Upper bound for |z| elementwise."""
        return (np.abs(self.mid) + self.rad) * INFL + ETA

    # ---- arithmetic
    def __add__(self, o):
        if not isinstance(o, Ball):
            o = Ball.exact(o)
        m = self.mid + o.mid
        r = (self.rad + o.rad + 2 * U * np.abs(m)) * INFL + ETA
        return Ball(m, r)

    __radd__ = __add__

    def __neg__(self):
        return Ball(-self.mid, self.rad.copy())

    def __sub__(self, o):
        if not isinstance(o, Ball):
            o = Ball.exact(o)
        m = self.mid - o.mid
        r = (self.rad + o.rad + 2 * U * np.abs(m)) * INFL + ETA
        return Ball(m, r)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Ball):
            o = Ball.exact(o)
        m = self.mid * o.mid
        a, b = np.abs(self.mid), np.abs(o.mid)
        r = (a * o.rad + b * self.rad + self.rad * o.rad + 4 * U * a * b) * INFL + ETA
        return Ball(m, r)

    __rmul__ = __mul__

    def scale_pow2(self, p):
        """Multiply by 2**p (exact, barring under/overflow)."""
        f = 2.0 ** p
        return Ball(self.mid * f, self.rad * f + ETA)

    def sum(self, axis=None):
        """Rigorous sum: |fl(sum) - sum| <= (n-1) u sum|terms| (recursive summation bound, gamma_{n-1})."""
        m = self.mid.sum(axis=axis)
        n = self.mid.size if axis is None else self.mid.shape[axis]
        absum = (np.abs(self.mid)).sum(axis=axis)
        g = (n * U) / (1 - n * U)
        r = (self.rad.sum(axis=axis) + 2 * g * absum) * (1 + 4 * n * U) * INFL + ETA
        return Ball(m, r)

    def real_part(self):
        return Ball(self.mid.real.astype(np.complex128), self.rad.copy())

    def norm2_sq_upper(self, weights=None):
        """Upper bound for sum w |z|^2 (w >= 0 exact floats)."""
        a = self.absmax()
        s = a * a if weights is None else weights * a * a
        n = s.size
        return float(s.sum() * (1 + 4 * (n + 4) * U)) + ETA


# ------------------------------------------------------------------ rigorous twiddles and FFT
_TW = {}


def _twiddles(h, sign):
    """Ball enclosure of exp(sign * i * pi * j / h), j = 0..h-1, computed with Arb."""
    key = (h, sign)
    if key not in _TW:
        from flint import acb, arb, ctx
        old = ctx.prec
        ctx.prec = 120
        mids = np.empty(h, np.complex128)
        rads = np.empty(h)
        for j in range(h):
            z = (acb(0, sign) * arb.pi() * j / h).exp()
            re, im = z.real, z.imag
            mr, mi = float(re.mid()), float(im.mid())
            # |exact - double midpoint| <= Arb radius + rounding of the midpoint; abs_upper() is a rigorous
            # upper bound (as an arf); convert up and inflate one ulp for the float conversion
            er = float((re - mr).abs_upper()) * (1 + 4 * U)
            ei = float((im - mi).abs_upper()) * (1 + 4 * U)
            mids[j] = complex(mr, mi)
            rads[j] = er + ei
        ctx.prec = old
        _TW[key] = Ball(mids, rads * INFL + ETA)
    return _TW[key]


def _bitrev(n):
    p = n.bit_length() - 1
    r = np.zeros(n, dtype=np.int64)
    for i in range(n):
        b = 0
        x = i
        for _ in range(p):
            b = (b << 1) | (x & 1)
            x >>= 1
        r[i] = b
    return r


def fft(x: Ball, axis: int, inverse: bool = False) -> Ball:
    """Rigorous radix-2 DIT FFT along `axis` (length must be a power of 2).
    Forward: X_k = sum_j x_j e^{-2 pi i jk/N};  inverse: x_j = (1/N) sum_k X_k e^{+2 pi i jk/N}."""
    n = x.shape[axis]
    assert n & (n - 1) == 0, "power-of-2 length required"
    y = x.moveaxis(axis, -1)
    br = _bitrev(n)
    y = Ball(y.mid[..., br], y.rad[..., br])
    sign = 1 if inverse else -1
    lead = y.shape[:-1]
    h = 1
    while h < n:
        w = _twiddles(h, sign)                       # exp(sign i pi j / h) = exp(sign 2 pi i j / (2h))
        y = y.reshape(*lead, n // (2 * h), 2, h)
        a = y[..., 0, :]
        b = y[..., 1, :] * w
        top = a + b
        bot = a - b
        mid = np.stack([top.mid, bot.mid], axis=-2)
        rad = np.stack([top.rad, bot.rad], axis=-2)
        y = Ball(mid, rad).reshape(*lead, n)
        h *= 2
    if inverse:
        p = n.bit_length() - 1
        y = y.scale_pow2(-p)
    return y.moveaxis(-1, axis)
