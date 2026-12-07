"""
1D IC power deposition for Tomator: module bTOMASIC with "rf_ic_solver": "1D".
IC version of the stand-alone 1D EC script (script.py): same solver and conventions,
profiles from Tomator, no plots.

Conventions (pyRFplasma GetSolution1D): time e^{-i om t}, toroidal e^{-i n phi};
solver frame (x, y, z) = (R, -Z, phi), so Ex = E_R, Ey = -E_Z, Ez = E_phi.

IC geometry: PEC walls at R0 - Ra ("l") and R0 + Ra ("r"); antenna current strap at Rant
(source "ICDirichlet", boundary "ant"), with the toroidal spectrum of a strap of thickness
--antenna-thickness. Each toroidal mode n = -maxn..maxn is solved separately and their
POWERS are summed (toroidal average). Deposition between the antenna and the LFS wall is
set to zero (as in the 1D/2D IC scripts) unless --keep-beyond-antenna.

Mesh: a coarse uniform mesh locates the hybrid resonance (S = 0), the R/L cutoffs
(R = S + D = 0, L = S - D = 0) and the ion-cyclotron harmonics; the mesh is then rebuilt with
fine elements around the chosen layers (--refine-kinds), plus a node at the antenna.
The power is normalised to the RF power.

Usage (Tomator passes the first five):
  python 1DTOMASIC.py --workdir <dir> --R0 0.78 --Ra 0.26 --Bt 0.09 --Rant 1.0 [--maxn 40]
"""
import numpy as np

import tomator_rf1d as rf
from tomator_rf1d import logger

ap = rf.common_parser("1D IC power deposition (Tomator bTOMASIC, rf_ic_solver = 1D)")
ap.add_argument("--Rant", type=float, default=0.99, help="antenna (current strap) position R (m)")
ap.add_argument("--antenna-thickness", type=float, default=0.088, help="strap width for the toroidal spectrum (m)")
ap.add_argument("--maxn", type=int, default=40, help="toroidal modes -maxn..maxn")
ap.add_argument("--species", default="H", help="ion species")
ap.add_argument("--refine-kinds", default="S=0,cutoff",
                help="layers to refine around: kinds (cutoff, resonance) and/or names (S=0, 'ICR m=2', ...)")
ap.add_argument("--max-harmonic", type=int, default=10)
ap.add_argument("--keep-beyond-antenna", action="store_true",
                help="keep the deposition between the antenna and the LFS wall")
args = ap.parse_args()

rf.setup_logging(args.workdir, "1D IC (bTOMASIC, rf_ic_solver = 1D)")

from pyRFplasma.system import System
from pyRFplasma.solve import Solve

rf.enable_parallel_epsilon(System, args.workers if args.workers is not None else rf.default_workers())

R0, Ra, RANT = args.R0, args.Ra, args.Rant
Rmin, Rmax = R0 - Ra, R0 + Ra
if not (Rmin < RANT < Rmax):
    raise SystemExit(f"antenna position Rant = {RANT} m is outside the domain {Rmin}..{Rmax} m")
MODE_NUMBERS = list(range(-args.maxn, args.maxn + 1))
REFINE_KINDS = tuple(k.strip() for k in args.refine_kinds.split(",") if k.strip())
H_FINE = args.maxh / args.h_fine_factor
CYLINDRICAL = not args.slab
NQ = args.order + 2
SP = args.species

with rf.Timer("Reading profiles"):
    prof = rf.read_tomator_profiles(args.workdir, R0, Ra, args.profile_step)
FREQ, POWER = prof["freq"], prof["power"]
I_COIL = rf.coil_current(args.Bt)
logger.info(f"f = {FREQ:.4e} Hz, P = {POWER:.1f} W, Bt = {args.Bt} T (I = {I_COIL:.1f} A), "
            f"Rant = {RANT} m, n = -{args.maxn}..{args.maxn}")

common = dict(gasnd=prof["gasn"], neutral_temperature=args.neutral_temperature,
              AntennaPos=RANT, AntennaThickness=args.antenna_thickness)


def make_systems(mesh, h_eps, which=("tot", "e", "i")):
    """Total, electron-only and ion-only systems with their tensors; those not in `which` are None."""
    args_ = (I_COIL, FREQ, POWER, prof["ne"], prof["Ti"], prof["Te"], R0, Ra, mesh)
    out = []
    for name, conc, extra in (("tot", {"e": 1, SP: 1}, dict(mode_numbers=max(1, args.maxn))),
                              ("e", {"e": 1}, {}), ("i", {SP: 1}, {})):
        if name not in which:
            out.append(None)
            continue
        s = System(conc, *args_, **extra, **common)
        s.Epsilon1D(h_eps, temperature="CXD")
        out.append(s)
    return tuple(out)


def oriented(eps):
    """The solver uses eps^T for B_dir = -1, so the power must use the same tensor."""
    return eps if args.b_dir > 0 else eps.trans


def ic_layers(mesh, R, eps_all, eps_ion):
    """Hybrid resonance (S = 0), R/L cutoffs from the full tensor; ICR harmonics from the ions."""
    pts = mesh(R)
    S, D, P = rf.stix(eps_all, pts)
    layers = [(r, "S=0 (hybrid resonance)", "resonance") for r in rf.crossings(R, S.real)]
    layers += [(r, "R-cutoff (S+D=0)", "cutoff") for r in rf.crossings(R, (S + D).real)]
    layers += [(r, "L-cutoff (S-D=0)", "cutoff") for r in rf.crossings(R, (S - D).real)]
    X, Y = rf.species_XY(eps_ion, pts)
    Y[~np.isfinite(Y) | (X < 1e-12)] = np.nan
    ok = np.isfinite(Y)
    if ok.any():
        if not ok.all():                               # fill gaps by B ~ 1/R
            j = np.flatnonzero(ok)
            Y = np.interp(R, R[j], Y[j] * R[j]) / R
        for m in range(1, args.max_harmonic + 1):
            layers += [(r, f"ICR m={m}", "resonance") for r in rf.crossings(R, Y - 1.0 / m)]
    layers.sort(key=lambda t: -t[0])                   # from the antenna (LFS) inwards
    return layers


def selected(layers):
    out = []
    for r, name, kind in layers:
        if kind in REFINE_KINDS or name in REFINE_KINDS or any(name.startswith(k) for k in REFINE_KINDS):
            out.append(r)
    return out


# Pass 1: coarse uniform mesh, locate the layers
with rf.Timer("Coarse mesh, tensors and layer check"):
    nodes = rf.insert_node(np.linspace(Rmin, Rmax, int(2 * Ra / args.maxh) + 1), RANT)
    mesh = rf.build_mesh(nodes, {"ant": RANT})
    TOMAS, TOMASe, TOMASi = make_systems(mesh, args.maxh / args.meshscale, which=("tot", "i"))  # layers only
    layers = ic_layers(mesh, nodes, TOMAS.eps, TOMASi.eps)
    rf.log_layers(layers, "IC layers")

# Pass 2: refine around the selected layers (and keep a node at the antenna)
centers = selected(layers)
if centers:
    with rf.Timer("Refined mesh and tensors"):
        nodes = rf.graded_nodes(Rmin, Rmax, args.maxh, H_FINE, args.refine_width, args.growth, centers)
        nodes = rf.insert_node(nodes, RANT)
        mesh = rf.build_mesh(nodes, {"ant": RANT})
        TOMAS, TOMASe, TOMASi = make_systems(mesh, H_FINE / args.meshscale)
    logger.info(f"refined around {len(centers)} layer(s): {len(nodes) - 1} elements, "
                f"h = {np.diff(nodes).min() * 1e3:.4f} .. {np.diff(nodes).max() * 1e3:.4f} mm")
else:
    logger.info(f"no layers of kind {REFINE_KINDS}: keeping the uniform mesh")
    with rf.Timer("Electron tensor on the uniform mesh"):
        TOMASe = make_systems(mesh, args.maxh / args.meshscale, which=("e",))[1]

# Solve per toroidal mode; sum the POWER of each mode (modes are orthogonal in phi)
Rq, Wq = rf.gauss_points(nodes, NQ)
pts_q = mesh(Rq)
q_tot, q_e, q_i = (np.zeros(len(Rq)) for _ in range(3))
with rf.Timer(f"Solving {len(MODE_NUMBERS)} toroidal mode(s)"):
    for n in MODE_NUMBERS:
        solution = Solve(TOMAS)
        solution.GetSolution1D(order_mesh=args.order, mode_number=n, source="ICDirichlet",
                               B_dir=args.b_dir, cylindrical=CYLINDRICAL)
        E = list(solution.result)
        for sys_, q in ((TOMAS, q_tot), (TOMASe, q_e), (TOMASi, q_i)):
            q += solution.PowerDeposition1D(oriented(sys_.eps), E=E)(pts_q)[:, 0].real

logger.info(f"min/max total power density before clipping: {q_tot.min():.3e} / {q_tot.max():.3e}")
q_tot, q_e, q_i = (np.clip(q, 0, None) for q in (q_tot, q_e, q_i))
if not args.keep_beyond_antenna:
    beyond = Rq > RANT
    for q in (q_tot, q_e, q_i):
        q[beyond] = 0.0

# Power per Tomator cell, normalised to the RF power
Rt = prof["R_tomator"]
P_tot, P_e, P_i = (rf.cell_power(nodes, Rq, Wq, q, Rt, NQ) for q in (q_tot, q_e, q_i))
rf.write_power(args.workdir, POWER, P_tot, P_e, P_i)
logger.info("Finished 1D IC")
