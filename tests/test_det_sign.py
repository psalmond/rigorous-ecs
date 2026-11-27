"""S1 of amendment 25: cap.verify.det_sign against exact rational determinants.  A wrong sign is a failure;
"not verified" (ValueError) is allowed and counted."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from flint import fmpq_mat, fmpq
from fractions import Fraction
from cap.verify import det_sign

def exact_sign(M):
    n = M.shape[0]
    rows = [[fmpq(Fraction(float(x)).numerator, Fraction(float(x)).denominator) for x in r] for r in M]
    d = fmpq_mat(n, n, [x for r in rows for x in r]).det()
    return (d > 0) - (d < 0)

rng = np.random.default_rng(20261120)
ok = wrong = unverified = zero = 0
worst_cond_verified = 0.0
cases = []
for trial in range(360):
    n = int(rng.integers(1, 61))
    kind = trial % 6
    if kind == 0:
        M = rng.standard_normal((n, n))
    elif kind == 1:                                   # prescribed condition number, random sign pattern
        U_, _ = np.linalg.qr(rng.standard_normal((n, n))); V_, _ = np.linalg.qr(rng.standard_normal((n, n)))
        M = (U_ * 10.0 ** np.linspace(0, -rng.integers(1, 11), n)) @ V_.T
    elif kind == 2:                                   # permutation times a diagonal with random signs
        M = np.eye(n)[rng.permutation(n)] * rng.choice([-1.0, 1.0], n) * 10.0 ** rng.integers(-3, 4, n)
    elif kind == 3:                                   # rank-one dominated, like K = sigma a b^T + small
        a, b = rng.standard_normal(n), rng.standard_normal(n)
        M = 1e4 * np.outer(a, b) + rng.standard_normal((n, n))
    elif kind == 4:                                   # badly scaled rows and columns
        M = rng.standard_normal((n, n)) * 10.0 ** rng.integers(-6, 7, (n, 1)) * 10.0 ** rng.integers(-6, 7, (1, n))
    else:                                             # inverse of a matrix with one eigenvalue of chosen sign near zero
        Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
        ev = rng.uniform(0.5, 2, n) * rng.choice([-1.0, 1.0], n); ev[0] = rng.choice([-1.0, 1.0]) * 10.0 ** -rng.integers(2, 9)
        M = np.linalg.inv((Q * ev) @ Q.T)
    ex = exact_sign(M)
    if ex == 0:
        zero += 1; continue
    try:
        s, e = det_sign(M)
        if s == ex:
            ok += 1; worst_cond_verified = max(worst_cond_verified, np.linalg.cond(M))
        else:
            wrong += 1; cases.append((trial, n, kind))
    except ValueError:
        unverified += 1
print(f"det_sign: {ok} correct, {wrong} WRONG, {unverified} not verified, {zero} exactly singular; "
      f"largest condition number among the verified: {worst_cond_verified:.1e}")
assert wrong == 0, cases
assert ok >= 300
print("TEST det_sign: PASS")
