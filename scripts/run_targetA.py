"""Target A (Waleffe flow, EQ1 branch, Re = 250), or another target on the same branch: the whole proof run as
one command.

    python scripts/run_targetA.py                 # full run; finished stages are skipped on restart
    python scripts/run_targetA.py --selftest      # same code path on a tiny perturbed-laminar problem (about 1 min)

Stages (one PASS/FAIL line each):
  1 state     rigorous delta, distance to the laminar flow, s_minus, C_B; the residual functional E is enclosed
              twice: in double-precision balls (as in the run of 2026-11-16) and in 256-bit Arb (cap/hires.py)
  2 basis     invariant divergence-free basis of the solve band; exact-invariance check; memory check
  3 columns   float Galerkin matrix, one LU, 2N numerical columns (+ the numerical L_mu^{-1}E)      [checkpointed]
  4 pilot     certify a sample of columns; predict ||I - RA||, run time and memory; go / next band / stop
  5 certify   a posteriori certificates for all 2N columns (ball arithmetic, parallel)              [checkpointed]
  6 bounds    C_L, eta, fixed-point test 4 C_L C_B eta < 1, nontriviality                           -> RESULT line
              eta is bounded with both enclosures of E; both are rigorous, the smaller one is used

Options: --bands "48,33,24;48,35,24"  --margin 1.25  --workers N  --work DIR (or CAP_WORK)  --pilot-only
         --target NAME (or CAP_TARGET; default targetA): state files in results/cap_NAME/, Re from its scalars.json
         --residual arb|double   (double: skip the extended-precision enclosure of E)
Disk: the computation is all in RAM.  Disk is used only for restart checkpoints (about 6.3 GB at target A).  With too
little free disk they go to the RAM disk /dev/shm; with neither, the run continues without checkpoints.
Floating point is used for the Galerkin matrix, its LU and the columns; none of that is trusted.  Everything that
enters the RESULT line is computed with rigorous error bounds (see cap/scale.py, cap/verify.py, cap/linear.py).
"""
import argparse, json, os, sys, time, platform
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, ROOT)
from flint import arb
from cap.fourier import Space, PI_MID, PI_RAD
from cap.ball import Ball
from cap import state as st, scale, verify as V
from cap.linear import Problem, volume_arb
from cap.sobolev import C4

ap = argparse.ArgumentParser()
ap.add_argument("--selftest", action="store_true")
ap.add_argument("--target", default=os.environ.get("CAP_TARGET", "targetA"))
ap.add_argument("--bands", default="48,33,24;48,35,24")
ap.add_argument("--margin", type=float, default=1.25)
ap.add_argument("--workers", type=int, default=0)
ap.add_argument("--work", default=None)
ap.add_argument("--pilot-only", action="store_true")
ap.add_argument("--pilot-sample", type=int, default=0)
ap.add_argument("--residual", choices=("arb", "double"), default="arb")
ap.add_argument("--selftest-d", type=float, default=1e-4, help="distance of the self-test state from the laminar flow")
args = ap.parse_args()
T0 = time.time()


def P(*s):
    print(f"[{time.strftime('%H:%M:%S')} +{(time.time()-T0)/60:6.1f}m]", *s, flush=True)


def mem_gb(key="MemAvailable"):
    for line in open("/proc/meminfo"):
        if line.startswith(key + ":"):
            return int(line.split()[1]) / 1e6
    return float("nan")


def stage(n, name, ok, msg):
    P(f"STAGE {n} {name}: {'PASS' if ok else 'FAIL'}  {msg}")
    return ok


def stop(reason, code=2):
    P(f"RESULT: NOT PROVED ({reason})")
    try_save("result.json", lambda: json.dump(dict(proved=False, reason=reason, **OUT), open(os.path.join(WORK, "result.json"), "w"), indent=1, default=str))
    sys.exit(code)


NAME = "selftest" if args.selftest else args.target
WORK = args.work or os.environ.get("CAP_WORK") or os.path.join(ROOT, "run", NAME)
os.makedirs(WORK, exist_ok=True)
SHM = os.path.join("/dev/shm", "rigorous-ecs", NAME)      # RAM disk: survives a crash of the run, not a reboot


def free_gb(path):
    import shutil
    try:
        return shutil.disk_usage(path).free / 1e9
    except OSError:
        return 0.0


def checkpoint_dir(tag, need_gb):
    """Where the large checkpoint files go.  The computation itself is all in RAM; checkpoints only save a restart.
    Order: wherever a checkpoint of this band already exists; else the work directory if it has room; else the RAM
    disk if it has room; else nowhere (the run continues without checkpoints)."""
    for d in (WORK, SHM):
        if os.path.exists(os.path.join(d, f"columns_{tag}.json")):
            return d, "existing checkpoint"
    if free_gb(WORK) > need_gb + 1:
        return WORK, f"{free_gb(WORK):.0f} GB free on disk"
    try:
        os.makedirs(SHM, exist_ok=True)
        if free_gb(SHM) > need_gb + 1 and mem_gb() > need_gb + 1:
            return SHM, f"only {free_gb(WORK):.1f} GB free on disk, so the RAM disk is used ({need_gb:.1f} GB of RAM)"
    except OSError:
        pass
    return None, f"only {free_gb(WORK):.1f} GB free on disk and no usable RAM disk"


def drop_checkpoints(files):
    """Remove the large files of a solve band that is being abandoned, so that checkpoints never accumulate."""
    for f in files:
        if f and os.path.exists(f):
            try:
                os.remove(f)
            except OSError:
                pass


def try_save(what, fn):
    """A checkpoint that cannot be written is a warning, never a failure."""
    try:
        fn()
        return True
    except OSError as e:
        P(f"   WARNING: could not write {what} ({e}); continuing without it")
        return False
W = args.workers or scale.n_workers()
OUT = dict(name=NAME, started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), host=platform.node(), cores=os.cpu_count(),
           workers=W, mem_total_gb=mem_gb("MemTotal"), python=sys.version.split()[0], numpy=np.__version__)
import scipy, flint
OUT.update(scipy=scipy.__version__, flint=flint.__version__)
P(f"=== {NAME}: {os.cpu_count()} cores, {OUT['mem_total_gb']:.0f} GB RAM, {W} workers; numpy {np.__version__}, scipy {scipy.__version__}, python-flint {flint.__version__}")

# ---------------------------------------------------------------------------------------------- stage 1: state
if args.selftest:
    Re = 10.0; margin = 2.0
    Su = Space(0.5, 2.0, (2, 3, 2))
    rng = np.random.default_rng(7)
    p = (rng.standard_normal((3,) + Su.shape) + 1j * rng.standard_normal((3,) + Su.shape)) * np.exp(-np.sqrt(Su.k2.mid.real))[None]
    p = Su.make_invariant(p + np.conj(p[:, ::-1, ::-1, ::-1]), pseudo=True)
    p *= args.selftest_d / np.sqrt(Su.H_norm_sq_upper(Su.curl(Ball.exact(p))))
    psi_state = Su.make_invariant(p, pseudo=True)
    ub = st.ubar_from_potential(psi_state, Su)
    S2 = Space(0.5, 2.0, (2 * Su.M, 2 * Su.N, 2 * Su.L))
    Pe, _ = st.residual_functional(ub, Su, Re, S2)
    delta = float(np.sqrt(S2.Hstar_norm_sq_upper(Pe)))
    from cap.strain import s_minus_upper
    s_up = s_minus_upper(ub, Su, max_evals=60000, log=lambda *a: None)[0]
    dl = ub - st.laminar_coeffs(Su)
    sinfo = dict(Re=Re, band=[Su.M, Su.N, Su.L], delta=delta, s_up=s_up, dist_lam_lo=float(np.sqrt(Su.H_norm_sq_lower(dl))),
                 dist_lam_up=float(np.sqrt(Su.H_norm_sq_upper(dl))))
    bands = [(11, 13, 4)]
    CL_float = None
else:
    from cap.target import polished_state, sha256
    R = os.path.join(ROOT, "results", f"cap_{NAME}")
    d0 = json.load(open(os.path.join(R, "scalars.json"))); pj = json.load(open(os.path.join(R, "polish.json")))
    if sha256(os.path.join(R, "psi1.npy")) != pj["psi1_sha256"] or sha256(os.path.join(R, "psi.npy")) != pj["psi0_sha256"]:
        stop("state files do not match the hashes recorded in polish.json")
    Re = d0["Re"]; margin = args.margin
    Su = Space(0.5, 2.0, tuple(pj["band"]))
    psi_state = np.load(os.path.join(R, "psi1.npy"))
    ub, S2, Pe, sinfo = polished_state(np.load(os.path.join(R, "psi.npy")), Space(0.5, 2.0, tuple(d0["band"])),
                                       psi_state, Su, Re, d0["s_up_frob"], log=P)
    sinfo.update(psi1_sha256=pj["psi1_sha256"])
    delta, s_up = sinfo["delta"], sinfo["s_up"]
    bands = [tuple(int(a) for a in b.split(",")) for b in args.bands.split(";")]
    CL_float = d0.get("CL_float", 1.92e5 if NAME == "targetA" else None)
# Two enclosures of the same functional E = F(ubar).  (Pe_d, delta_d): double-precision balls, the route of the
# run of 2026-11-16.  (Pe, delta): 256-bit Arb, converted to balls (cap/hires.py).  Both contain the exact Pi e, so
# they must intersect on every coefficient; if they do not, one of the two codes is wrong and the run stops.
Pe_d, delta_d = Pe, delta
if args.residual == "arb":
    from cap import hires
    t = time.time()
    Pe_hi = hires.residual_functional_arb(psi_state, Su, Re, S2)
    okc, worst = hires.check_containment(Pe_hi, Pe_d)
    if not okc:
        stop(f"the extended-precision and double-precision enclosures of the residual do not intersect (worst ratio {worst:.3g})")
    Pe = S2.sym_project(Pe_hi)
    delta = float(np.sqrt(S2.Hstar_norm_sq_upper(Pe)))
    rad_d = float(np.sqrt(S2.Hstar_norm_sq_upper(Ball(np.zeros_like(Pe_d.mid), Pe_d.rad))))
    rad_h = float(np.sqrt(S2.Hstar_norm_sq_upper(Ball(np.zeros_like(Pe.mid), Pe.rad))))
    sinfo.update(delta=delta, delta_double=delta_d, residual="arb256", residual_containment=worst,
                 residual_radius_Hstar=rad_h, residual_radius_Hstar_double=rad_d)
    P(f"   residual E in 256-bit Arb: delta <= {delta:.4e} (double-precision route {delta_d:.4e}); H* norm of the interval "
      f"radii {rad_d:.2e} -> {rad_h:.2e}; the two enclosures intersect on every coefficient "
      f"(worst |difference|/(sum of radii) = {worst:.2e})  ({time.time()-t:.0f}s)")
else:
    sinfo.update(residual="double")
c4 = C4(0.5, 2.0, 4 * arb.pi(), arb.pi(), R=40.0)[0]
CB = c4 * c4
mu = s_up * (1 + 1e-6)
OUT.update(state=sinfo, margin=margin, mu=mu, C_B=float(CB.upper()))
stage(1, "state", True, f"Re = {Re:g}, state band {tuple(sinfo['band'])}, delta <= {delta:.4e}, s_minus <= {s_up:.6f}, "
                        f"C_B <= {float(CB.upper()):.4f}, ||ubar - U_lam||_H >= {sinfo['dist_lam_lo']:.6g}")

proved = False
for ib, band in enumerate(bands):
    last_band = ib == len(bands) - 1
    tag = "%d_%d_%d" % band
    Ss = Space(0.5, 2.0, band)
    P(f"--- solve band {band}")
    # K_N: nudged off lattice values of |k|; the band must contain every lattice point with |k| < K_N
    prob = None
    for bump in (1.0003, 1.0007, 1.0013, 1.0019, 1.0029):
        KN = float(np.sqrt(margin * Re * s_up)) * bump
        try:
            prob = Problem(ub, Su, Re, mu, KN, Ss)
            break
        except ValueError:
            continue
    if prob is None:
        stop("could not place K_N off the lattice values")
    c_arb, c = scale.coercivity(prob, s_up)
    # ------------------------------------------------------------------------------------------ stage 2: basis
    t = time.time()
    B = scale.build_basis(Ss, log=P)
    scale.check_invariance(B)
    try:
        idxN = scale.select_VN(B, KN)
    except ValueError as e:
        if last_band:
            stop(f"band {band}: {e}")
        P(f"   band {band} rejected: {e}"); continue
    N = len(idxN)
    need = (B.nb ** 2 * 8 + 3 * B.nb * N * 8 * 2.2) / 1e9 + 4
    ck_gb = (2 * B.nb * N * 8 + 2 * N * N * 8 * 2 + B.nb * 8) / 1e9           # Xi, Eta, Zeta, certificates (+ temp copy)
    CKDIR, why = checkpoint_dir(tag, ck_gb)
    if CKDIR == SHM:
        need += ck_gb
    avail = mem_gb()
    ok = stage(2, "basis", need < 0.9 * avail, f"{B.nb} functions, N = dim V_N = {N}, K_N = {KN:.4f}, 1/c = {1/c:.1f}; "
               f"exact invariance verified; needs about {need:.0f} GB RAM, {avail:.0f} GB available  ({time.time()-t:.0f}s)")
    P(f"   checkpoints ({ck_gb:.1f} GB): " + (f"{CKDIR}  [{why}]" if CKDIR else f"NONE [{why}]: a stopped run would restart from stage 3"))
    OUT.update(band=band, nb=B.nb, N=N, KN=KN, c=c, checkpoint_dir=CKDIR)
    if not ok:
        if last_band:
            stop(f"band {band} needs about {need:.0f} GB but only {avail:.0f} GB is available")
        continue
    vol = volume_arb(Ss)
    ebm, ebr = scale.functional_pairings(B, Pe, S2)
    ebm_d, ebr_d = (ebm, ebr) if Pe_d is Pe else scale.functional_pairings(B, Pe_d, S2)
    # ---------------------------------------------------------------------------------------- stage 3: columns
    t = time.time()
    meta = dict(band=list(band), KN=KN, mu=mu, nb=B.nb, N=N, state=sinfo.get("psi1_sha256", "selftest"), delta=delta)
    fmeta = CKDIR and os.path.join(CKDIR, f"columns_{tag}.json")
    fcol = CKDIR and [os.path.join(CKDIR, f"{nm}_{tag}.npy") for nm in ("Xi", "Eta", "Zeta")]
    ck = CKDIR and os.path.join(CKDIR, f"cert_{tag}.npz")
    if CKDIR and os.path.exists(fmeta) and json.load(open(fmeta)) == meta and all(os.path.exists(f) for f in fcol):
        Xi, Eta, Zeta = (np.load(f) for f in fcol)
        stage(3, "columns", True, f"loaded from checkpoint in {CKDIR}")
    else:
        if CKDIR:
            for f in fcol + [fmeta, ck]:       # stale or partial files of an earlier attempt must not be reused
                if os.path.exists(f):
                    os.remove(f)
        Xi, Eta, Zeta = scale.galerkin_columns(prob, B, idxN, extra_rhs=ebm * float(vol.mid()), workers=W, log=P)
        if CKDIR:
            def _save_columns():
                for f, a in zip(fcol, (Xi, Eta, Zeta)):
                    np.save(f, a)
                json.dump(meta, open(fmeta, "w"))          # written last: marks the set as complete
            if not try_save("the column checkpoint", _save_columns):
                for f in fcol + [fmeta]:
                    if os.path.exists(f):
                        try:
                            os.remove(f)
                        except OSError:
                            pass
                ck = None
        fin = bool(np.isfinite(Xi).all() and np.isfinite(Eta).all())
        if not stage(3, "columns", fin, f"{B.nb} x {B.nb} float system, {2*N} columns  ({(time.time()-t)/60:.1f} min)"):
            stop("non-finite numerical columns")
    # ------------------------------------------------------------------------------------------ stage 4: pilot
    t = time.time()
    ns = args.pilot_sample or max(W, 32)
    sample = sorted(set(np.linspace(0, N - 1, min(N, ns)).astype(int)) | set(range(max(0, N - 8), N)))
    ce, cinfo = scale.certify_columns(prob, B, idxN, Xi, Eta, Zeta, c, which=sample, workers=W, checkpoint=ck, log=P)
    eps, etas = ce.eps, ce.etas
    have = np.nonzero(ce.done)[0]
    eps_pred = np.interp(np.arange(N), have, eps[have]) * 1.5
    eta_pred = np.interp(np.arange(N), have, etas[have]) * 1.5
    vm = float(vol.mid())
    GPf = B.GL[0][idxN][:, idxN].toarray() * vm
    Cf = (B.GL[0][idxN] @ Xi) * vm
    Rf = np.linalg.inv(GPf - mu * Cf)
    # remainder of C after the duality correction: |D_ij| <= eta_i * c * eps_j  (see cap/scale.py)
    f_col = mu * c * np.linalg.norm(np.abs(Rf) @ eta_pred) * np.linalg.norm(eps_pred)
    # rounding part: radii of G_Phi, C and D (D's radii taken from the nearest sampled column), crude 2-norm as in CL_fast2
    Cr_ = V.rig_matmul(B.GL[0][idxN], B.GL[1][idxN], Xi, None)[1]
    near = have[np.abs(have[None, :] - np.arange(N)[:, None]).argmin(axis=1)]
    Ar_ = vm * (B.GL[1][idxN][:, idxN].toarray() + mu * (Cr_ + ce.Dr[:, near])) + 4e-16 * (np.abs(GPf) + mu * np.abs(Cf))
    Mx = np.abs(Rf) @ Ar_
    f_round = float(np.sqrt(Mx.sum(axis=0).max() * Mx.sum(axis=1).max()) + np.linalg.norm(Rf @ (GPf - mu * Cf) - np.eye(N)))
    f_pred = f_col + f_round
    del Cr_, Ar_, Mx
    xH = np.sqrt(np.maximum(np.einsum("ij,ij->j", Xi[:, have], (B.GH[0] @ Xi[:, have])) * vm, 1e-300))
    rel = float((eps[have] / xH).max())
    hrs = cinfo["sec_per_col"] * (N - len(have)) / max(1, W) / 3600 if cinfo["sec_per_col"] else 0.0
    wmax = W
    if cinfo["rss_gb"]:
        wmax = int(max(1, min(W, (mem_gb() - 6) // (cinfo["rss_gb"] * 1.15))))
    ok = stage(4, "pilot", f_pred < 0.5, f"{len(have)} sample columns: max eps = {eps[have].max():.2e} (relative {rel:.2e}), "
               f"predicted ||I - RA|| ~ {f_pred:.2e} (column errors {f_col:.1e} + rounding {f_round:.1e}; need < 0.5), float ||K|| ~ {np.linalg.norm(Rf, 2):.3e}; "
               f"{cinfo['sec_per_col']:.1f} s and {cinfo['rss_gb']:.1f} GB per column, {wmax} workers -> about {hrs*W/wmax:.1f} h to certify the rest")
    OUT.update(pilot=dict(band=band, f_pred=float(f_pred), f_col=float(f_col), f_round=float(f_round), eps_max=float(eps[have].max()), eps_rel_max=rel, **cinfo))
    del Rf, Cf, GPf
    if not ok:
        if last_band:
            stop(f"pilot: columns on band {band} are not accurate enough (predicted ||I - RA|| ~ {f_pred:.2e}); use a larger solve band (--bands)")
        P("   trying the next, larger solve band"); del Xi, Eta, Zeta
        drop_checkpoints((fcol or []) + [fmeta, ck]); continue
    if args.pilot_only:
        P("pilot only: stopping here as requested"); sys.exit(0)
    # ---------------------------------------------------------------------------------------- stage 5: certify
    t = time.time()
    ce, _ = scale.certify_columns(prob, B, idxN, Xi, Eta, Zeta, c, workers=wmax, checkpoint=ck, log=P)
    eps, etas = ce.eps, ce.etas
    ok = bool(np.isfinite(eps).all() and np.isfinite(etas).all())
    if not stage(5, "certify", ok, f"{2*N} certified columns: max eps = {eps.max():.2e}, max eta = {etas.max():.2e}, "
                 f"|eps|_2 = {np.linalg.norm(eps):.2e}, |eta|_2 = {np.linalg.norm(etas):.2e}  ({(time.time()-t)/3600:.2f} h)"):
        stop("column certification returned non-finite bounds")
    # ----------------------------------------------------------------------------------------- stage 6: bounds
    t = time.time()
    try:
        CL, eta, pc = scale.bounds(prob, B, idxN, Xi, Eta, Zeta, ce, c_arb, c, Pe=Pe, S2=S2, delta=delta, ebm=ebm, ebr=ebr, log=P)
    except ValueError as e:
        if last_band:
            stop(str(e))
        P(f"   {e}; trying the next, larger solve band")
        drop_checkpoints((fcol or []) + [fmeta, ck]); continue
    OUT.update(eta_arb=None, eta_double=eta)
    if Pe_d is not Pe:
        # the same bound with the double-precision enclosure of E (the route of 2026-11-16); z~ is the same element
        OUT.update(eta_arb=eta)
        b_d, rho_d = scale.shifted_solve_bound(prob, B, Zeta, Pe_d, S2, c, log=P)
        eta_d = V.eta_bound(pc, ebm_d, ebr_d, Eta, ce.eps, ce.etas, delta_d, c, mu, vol, first=min(delta_d / c, b_d),
                            s=(ce.sm, ce.sr), rhoE=rho_d, log=P)
        OUT.update(eta_double=eta_d, test_double=float((4 * CL * CB * arb(eta_d)).upper()),
                   test_arb=float((4 * CL * CB * arb(eta)).upper()))
        P(f"   4 C_L C_B eta:  {OUT['test_arb']:.4e} with the Arb enclosure of E,  {OUT['test_double']:.4e} with the "
          f"double-precision enclosure (2026-11-16 route); both are rigorous, the smaller eta is used")
        eta = min(eta, eta_d)
    ok, r, rplus = V.fixed_point_test(CL, CB, eta, log=P)
    CLu = float(CL.upper())
    xH = np.sqrt(np.maximum(pc["GXdiag"] * float(vol.mid()), 1e-300)); yH = np.sqrt(np.maximum(pc["GYdiag"] * float(vol.mid()), 1e-300))
    OUT.update(C_L=CLu, eta=eta, eta_over_delta=eta / delta, f=pc["f"], f0=pc["f0"], f1=pc["f1"], m1=pc["m1"], m2=pc["m2"], m3=pc["m3"], nK=pc["nK"],
               eps_max=float(eps.max()), etas_max=float(etas.max()), eps_l2=float(np.linalg.norm(eps)), etas_l2=float(np.linalg.norm(etas)),
               eps_rel_max=float((eps / xH).max()), etas_rel_max=float((etas / yH).max()),
               test_new=float((4 * CL * CB * arb(eta)).upper()), test_old=float((4 * CL * CL * CB * arb(delta)).upper()),
               C_L_over_float=(CLu / CL_float if CL_float else None))
    try_save("the certificate file", lambda: np.savez(os.path.join(WORK, f"certificates_{tag}.npz"), eps=eps, etas=etas, sm=ce.sm, sr=ce.sr))
    if not ok:
        stage(6, "bounds", False, f"C_L <= {CLu:.4e}, eta <= {eta:.4e}: 4 C_L C_B eta = {OUT['test_new']:.3e} is not < 1")
        stop("fixed-point test does not close")
    rs = float(r.upper())
    nontrivial = sinfo["dist_lam_lo"] > rs
    OUT.update(r_star=rs, r_plus=rplus, nontrivial=bool(nontrivial))
    head = (f"C_L <= {CLu:.6e}" + (f" ({CLu/CL_float:.2f} x float)" if CL_float else "") +
            f", eta <= {eta:.4e} ({eta/delta:.0f} x delta), 4 C_L C_B eta <= {OUT['test_new']:.3e} < 1, r* <= {rs:.3e}; ")
    if args.selftest:
        # here the only solution near ubar is the laminar flow, at distance d < r_plus: soundness demands r* >= d
        good = sinfo["dist_lam_up"] < rplus and rs >= sinfo["dist_lam_lo"] and rs <= 3 * sinfo["dist_lam_lo"]
        stage(6, "bounds", good, head + f"laminar flow at distance d = {sinfo['dist_lam_lo']:.4g}: r*/d = {rs/sinfo['dist_lam_lo']:.2f} (must be in [1, 3])")
        if not good:
            stop("selftest consistency check failed")
    else:
        stage(6, "bounds", nontrivial, head + f"||ubar - U_lam||_H >= {sinfo['dist_lam_lo']:.4g} "
              f"{'>' if nontrivial else 'is NOT >'} r*  ({(time.time()-t)/60:.1f} min)")
        if not nontrivial:
            stop("the proved solution is not separated from the laminar flow")
    # instability criterion (docs/INSTABILITY_PLAN.md, Theorem 2): det(G - mu C) < 0 and c > C_B r*
    ds = pc.get("det_sign", 0)
    cond = bool(arb(c) > CB * r)
    OUT.update(det_sign=ds, det_sign_e=pc.get("det_sign_e"), nRX=pc["nRX"], nRY=pc["nRY"], unstable_proved=bool(ds < 0 and cond))
    if ds < 0 and cond:
        P("   INSTABILITY: det(G - mu C) < 0 verified and c > C_B r*: DF(u) + sigma*iota is singular for some sigma > 0, "
          "so the proved steady solution has a real positive eigenvalue (Theorem 2 of docs/INSTABILITY_PLAN.md; not human-reviewed)")
    elif ds > 0:
        P("   instability criterion: det(G - mu C) > 0 verified; the criterion is silent (an even number of real positive eigenvalues, possibly none)")
    else:
        P("   instability criterion: not evaluated (sign of det(G - mu C) not verified" + ("" if cond else "; c > C_B r* fails") + ")")
    proved = True
    break

if not proved:
    stop("no solve band succeeded")
OUT.update(proved=True, wall_hours=(time.time() - T0) / 3600, mem_peak_parent_gb=__import__("resource").getrusage(__import__("resource").RUSAGE_SELF).ru_maxrss / 1e6)
try_save("result.json", lambda: json.dump(OUT, open(os.path.join(WORK, "result.json"), "w"), indent=1, default=str))
P("RESULT DATA: " + json.dumps({k: v for k, v in OUT.items() if k not in ("state", "pilot")}, default=str))   # also in the log
what = ("SELFTEST PASSED: the pipeline proves the (laminar) solution near the perturbed state" if args.selftest else
        f"PROVED (subject to human review of the analytic estimates): Waleffe flow at Re = {Re:g} in the box 4pi x 2 x pi has a "
        f"steady solution u with ||u - ubar||_H <= {OUT['r_star']:.3e}, at H-distance >= {sinfo['dist_lam_lo'] - OUT['r_star']:.4g} "
        f"from the laminar flow; hence Re_G <= {Re:g} for this flow and box")
P(f"RESULT: {what}")
P(f"total wall time {OUT['wall_hours']:.2f} h")
