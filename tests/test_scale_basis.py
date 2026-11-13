"""The orbit-by-orbit basis (cap.scale.build_basis) must reproduce cap.basis.invariant_potential_basis exactly,
its velocities must equal curl(Psi), its Gram enclosures must contain those of cap.verify.basis_grams, and every
potential must be exactly invariant and real.  Run: python tests/test_scale_basis.py"""
import sys, os, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from cap.fourier import Space
from cap.basis import invariant_potential_basis
from cap.ball import Ball
from cap import scale, verify

ok = True
for band in ((3, 4, 2), (6, 5, 4), (5, 9, 6)):
    S = Space(0.5, 2.0, band)
    t = time.time(); Psi, reps = invariant_potential_basis(S, sparse=True); t_old = time.time() - t
    t = time.time(); B = scale.build_basis(S, log=lambda *a: None); t_new = time.time() - t
    same = (B.nb == Psi.shape[0]) and reps == B.reps and (B.Psi != Psi).nnz == 0
    scale.check_invariance(B)
    (GLm, GLr), (GHm, GHr), Bm = verify.basis_grams(S, Psi)
    vel = abs(B.Bm - Bm).max() == 0
    # enclosures must overlap (both contain the exact Gram) and the new radii must not be larger
    dL = np.abs(B.GL[0].toarray() - GLm); dH = np.abs(B.GH[0].toarray() - GHm)
    encl = bool(np.all(dL <= B.GL[1].toarray() + GLr) and np.all(dH <= B.GH[1].toarray() + GHr))
    tight = bool(np.all(B.GL[1].toarray() <= GLr * (1 + 1e-9) + 1e-290) and np.all(B.GH[1].toarray() <= GHr * (1 + 1e-9) + 1e-290))
    good = same and vel and encl and tight
    ok &= good
    print(f"band {band}: nb = {B.nb}; potentials identical: {same}; velocities identical: {vel}; Gram enclosures overlap: {encl}; "
          f"radii not larger: {tight}; build {t_old:.1f}s -> {t_new:.1f}s  {'PASS' if good else 'FAIL'}")
print("TEST scale_basis:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
