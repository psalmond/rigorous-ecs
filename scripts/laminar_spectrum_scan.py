"""Rightmost laminar kx=alpha eigenvalues in the physical symmetry class, across
map strength a, wall-normal resolution Ny and s-dealiasing.  Laminar Waleffe flow is
linearly stable for all Re in this class, so any Re(lambda) > 0 is spurious."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import numpy as np
from ecs.mapped import WaleffeMapped
from ecs.precond import StreakPreconditioner, block_eigs_sym
Re = float(sys.argv[1]) if len(sys.argv) > 1 else 600.0
cases = [(0.0, 32, True), (0.0, 32, False), (0.0, 64, False), (0.3, 32, False), (0.3, 64, False),
         (0.6, 32, False), (0.6, 64, False), (0.6, 96, False), (0.6, 128, False)]
for a, Ny, de in cases:
    W = WaleffeMapped(2*np.pi, np.pi, 8, Ny, 12, Re, a=a, dealias_s=de)
    pc = StreakPreconditioner(W, W.project(W.lamh), keep_dense=(1,))
    v, _ = block_eigs_sym(pc, 1)
    o = np.argsort(-v.real)[:3]
    print(f"Re={Re:.0f} a={a:.1f} Ny={Ny:3d} dealias_s={de!s:5s}: " + "  ".join(f"{v[j].real:+.5f}{v[j].imag:+.4f}i" for j in o), flush=True)
