"""F10 (2026-11-26): the floating-point coercivity constant must be a true lower bound of 1/Re - s/K^2.

In a proof run the Arb working precision is 80 bits when `coercivity` is called (cap/sobolev.py: lattice_Z sets it and
the driver calls that first).  Then float(c_arb.lower()) rounds to nearest and can lie above the true value.

T1  the values of the two cloud runs at 80 bits: the old conversion lies ABOVE the true value (the defect) and equals
    the stored c of the run; the corrected double lies below the true value.
T2  random parameter sets at 53, 80 and 256 bits: the corrected double is <= the true value (400-bit Arb) and
    within 1e-13 relative of it.
"""
import json, os, sys
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
from flint import arb, ctx
from cap import scale


class P:
    def __init__(self, Re, KN, mu):
        self.Re, self.KN, self.mu = Re, KN, mu


def true_c(Re, s, KN):
    old = ctx.prec
    ctx.prec = 400
    try:
        return 1 / arb(Re) - arb(s) / arb(KN) ** 2
    finally:
        ctx.prec = old


ok = True
for name, f in (("Re = 250, run 2", "results/targetA_run_2026-11-17/result.json"),
                ("Re = 224", "results/targetRe224_run_2026-11-25/result.json")):
    R = json.load(open(os.path.join(ROOT, f)))
    Re, s, KN = R["state"]["Re"], R["state"]["s_up"], R["KN"]
    ctx.prec = 80
    c_arb, c = scale.coercivity(P(Re, KN, R["mu"]), s)
    old = float(c_arb.lower())
    t = true_c(Re, s, KN)
    above = bool(arb(old) > t)
    good = bool(arb(c) <= t) and old == R["c"] and above
    print(f"T1 {name}: old conversion {old!r} = stored c: {old == R['c']}; above the true value: {above} "
          f"(by {float(((arb(old) - t) / t).mid()):.2e} relative);  corrected {c!r} <= true: {bool(arb(c) <= t)}")
    ok &= good
rng = np.random.default_rng(20261126)
for prec in (53, 80, 256):
    bad = far = 0
    for _ in range(1000):
        Re = float(rng.uniform(5, 2000)); s = float(rng.uniform(0.5, 1.5)); KN = float(np.sqrt(s * Re) * rng.uniform(1.01, 3))
        ctx.prec = prec
        c_arb, c = scale.coercivity(P(Re, KN, s), s)
        t = true_c(Re, s, KN)
        bad += not bool(arb(c) <= t)
        far += not bool(arb(c) * (1 + arb(1e-13)) >= t)
    print(f"T2 {prec} bits, 1000 random cases: above the true value {bad}, more than 1e-13 relative below {far}")
    ok &= bad == 0 and far == 0
ctx.prec = 53
print("TEST coercivity_rounding:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
