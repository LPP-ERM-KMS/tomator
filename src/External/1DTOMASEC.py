"""
1D EC (ECWC) power deposition for Tomator, module bTOMASEC_ARTHUR.
Headless version of the stand-alone EC script (script.py): same physics and conventions,
profiles from Tomator instead of a measured profile file, no plots.

Conventions (pyRFplasma GetSolution1D): time e^{-i om t}, toroidal e^{-i n phi};
solver frame (x, y, z) = (R, -Z, phi), so Ex = E_R, Ey = -E_Z, Ez = E_phi.

EC launch: tangential field imposed at the LFS wall "r" (R0 + Ra); HFS wall "l" is PEC.
X-mode: E perpendicular to B0, (Ey, Ez) = (1, 0); O-mode: E parallel to B0, (0, 1).
The field amplitude is arbitrary: the deposited power is normalised to the RF power.

Mesh: a coarse uniform mesh locates the EC resonances, UHR and cutoffs; the mesh is then
rebuilt with fine elements around the chosen layers (--refine-kinds) and solved on that.

Usage (Tomator passes the first four):
  python 1DTOMASEC.py --workdir <dir> --R0 0.78 --Ra 0.26 --Bt 0.09 [--polarisation X] [--modes 0]
"""
import numpy as np

import tomator_rf1d as rf
from tomator_rf1d import logger

ap = rf.common_parser("1D EC power deposition (Tomator bTOMASEC_ARTHUR)")
ap.add_argument("--polarisation", choices=("X", "O"), default="X")
ap.add_argument("--modes", default="0",
                help="comma-separated toroidal mode numbers; their powers are summed")
ap.add_argument("--refine-kinds", default="cutoff,UHR",
                help="layers to refine around: kinds (cutoff, resonance) and/or names (UHR, 'ECR m=1', ...)")
ap.add_argument("--max-harmonic", type=int, default=4)
args = ap.parse_args()

rf.setup_logging(args.workdir, "1D EC (bTOMASEC_ARTHUR)")

from pyRFplasma.system import System
from pyRFplasma.solve import Solve

rf.enable_parallel_epsilon(System, args.workers if args.workers is not None else rf.default_workers())

R0, Ra = args.R0, args.Ra
MODE_NUMBERS = [int(m) for m in args.modes.split(",")]
E_BC = {"X": (1, 0), "O": (0, 1)}[args.polarisation]
REFINE_KINDS = tuple(k.strip() for k in args.refine_kinds.split(",") if k.strip())
H_FINE = args.maxh / args.h_fine_factor
CYLINDRICAL = not args.slab
NQ = args.order + 2

with rf.Timer("Reading profiles"):
    prof = rf.read_tomator_profiles(args.workdir, R0, Ra, args.profile_step)
FREQ, POWER = prof["freq"], prof["power"]
I_COIL = rf.coil_current(args.Bt)
k0 = 2 * np.pi * FREQ / rf.SPEED_OF_LIGHT
logger.info(f"f = {FREQ:.4e} Hz, P = {POWER:.1f} W, Bt = {args.Bt} T (I = {I_COIL:.1f} A), "
            f"{args.polarisation}-mode, n = {MODE_NUMBERS}")

maxn = max(1, max(abs(n) for n in MODE_NUMBERS))
common = dict(gasnd=prof["gasn"], neutral_temperature=args.neutral_temperature)


def make_systems(mesh, h_eps, which=("tot", "e", "i")):
    """Total, electron-only and ion-only systems with their tensors; those not in `which` are None."""
    args_ = (I_COIL, FREQ, POWER, prof["ne"], prof["Ti"], prof["Te"], R0, Ra, mesh)
    out = []
    for name, conc, extra in (("tot", {"e": 1, "H": 1}, dict(mode_numbers=maxn)),
                              ("e", {"e": 1}, {}), ("i", {"H": 1}, {})):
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


def ec_layers(mesh, R, eps_e):
    """EC resonances (harmonics), UHR and O/R/L cutoffs from the electron-only tensor."""
    X, Y = rf.species_XY(eps_e, mesh(R))
    Y[~np.isfinite(Y) | (X < 1e-8)] = np.nan          # undefined where there is no plasma
    ok = np.isfinite(Y)
    if ok.any() and not ok.all():                      # fill vacuum gaps by B ~ 1/R
        j = np.flatnonzero(ok)
        Y = np.interp(R, R[j], Y[j] * R[j]) / R
    layers = []
    for m in range(1, args.max_harmonic + 1):
        layers += [(r, f"ECR m={m}", "resonance") for r in rf.crossings(R, Y - 1.0 / m)]
    layers += [(r, "UHR", "resonance") for r in rf.crossings(R, X - (1 - Y**2))]
    layers += [(r, "O-cutoff (X=1)", "cutoff") for r in rf.crossings(R, X - 1)]
    layers += [(r, "R-cutoff (X=1-Y)", "cutoff") for r in rf.crossings(R, X - (1 - Y))]
    layers += [(r, "L-cutoff (X=1+Y)", "cutoff") for r in rf.crossings(R, X - (1 + Y))]
    layers.sort(key=lambda t: -t[0])                   # from the LFS launcher inwards

    relevant = {"X": "R-cutoff", "O": "O-cutoff"}[args.polarisation]
    first_res = next((l for l in layers if l[2] == "resonance"
                      and (args.polarisation == "X" or l[1].startswith("ECR"))), None)
    blocking = [l for l in layers if l[1].startswith(relevant)
                and (first_res is None or l[0] > first_res[0])]
    if first_res is None:
        logger.warning(f"no resonance for {args.polarisation}-mode in the domain: expect little absorption")
    elif blocking:
        logger.warning(f"{args.polarisation}-mode meets {blocking[0][1]} at R = {blocking[0][0]:.4f} m "
                       f"before {first_res[1]} at R = {first_res[0]:.4f} m: power must tunnel")
    return layers


Rmin, Rmax = R0 - Ra, R0 + Ra

# Pass 1: coarse uniform mesh, locate the layers
with rf.Timer("Coarse mesh, tensors and layer check"):
    nodes = np.linspace(Rmin, Rmax, int(2 * Ra / args.maxh) + 1)
    mesh = rf.build_mesh(nodes)
    TOMAS, TOMASe, TOMASi = make_systems(mesh, args.maxh / args.meshscale, which=("e",))  # layers only
    layers = ec_layers(mesh, nodes, TOMASe.eps)
    rf.log_layers(layers, "EC layers")

# Pass 2: refine around the selected layers
centers = [r for r, name, kind in layers if kind in REFINE_KINDS or name in REFINE_KINDS]
if centers:
    with rf.Timer("Refined mesh and tensors"):
        nodes = rf.graded_nodes(Rmin, Rmax, args.maxh, H_FINE, args.refine_width, args.growth, centers)
        mesh = rf.build_mesh(nodes)
        TOMAS, TOMASe, TOMASi = make_systems(mesh, H_FINE / args.meshscale)
    logger.info(f"refined around {len(centers)} layer(s): {len(nodes) - 1} elements, "
                f"h = {np.diff(nodes).min() * 1e3:.4f} .. {np.diff(nodes).max() * 1e3:.4f} mm")
else:
    logger.info(f"no layers of kind {REFINE_KINDS}: keeping the uniform mesh")
    with rf.Timer("Tensors on the uniform mesh"):
        TOMAS, TOMASe, TOMASi = make_systems(mesh, args.maxh / args.meshscale)

# Solve per toroidal mode; sum the POWER of each mode (modes are orthogonal in phi)
Rq, Wq = rf.gauss_points(nodes, NQ)
pts_q = mesh(Rq)
q_tot, q_e, q_i = (np.zeros(len(Rq)) for _ in range(3))
for n in MODE_NUMBERS:
    with rf.Timer(f"mode n={n}"):
        solution = Solve(TOMAS)
        solution.GetSolution1D(order_mesh=args.order, mode_number=n, source="ECWC", E_bc=E_BC,
                               B_dir=args.b_dir, cylindrical=CYLINDRICAL)
        E = list(solution.result)
        for sys_, q in ((TOMAS, q_tot), (TOMASe, q_e), (TOMASi, q_i)):
            q += solution.PowerDeposition1D(oriented(sys_.eps), E=E)(pts_q)[:, 0].real

logger.info(f"min/max total power density before clipping: {q_tot.min():.3e} / {q_tot.max():.3e}")
q_tot, q_e, q_i = (np.clip(q, 0, None) for q in (q_tot, q_e, q_i))

# Power per Tomator cell, normalised to the RF power
Rt = prof["R_tomator"]
P_tot, P_e, P_i = (rf.cell_power(nodes, Rq, Wq, q, Rt, NQ) for q in (q_tot, q_e, q_i))
rf.write_power(args.workdir, POWER, P_tot, P_e, P_i)
logger.info("Finished 1D EC")
