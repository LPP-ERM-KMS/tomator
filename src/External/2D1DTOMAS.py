"""
2D version of the coupled 1D TOMAS script.

  <workdir>/DensAndTemp.csv  --(fast gaussian fit)-->  ne, Te, Ti on the 2D grid
                             --(2D toroidal-mode solve)-->  fields
                             --(line cut at z=0)-->  <workdir>/PowerDeposition.csv  (eP, HP)

Output format is identical to the 1D script: one row per Tomator grid point (nmeshp),
columns eP,HP, W per
meshpoint, scaled so that the total (e + ion) deposition sums to Power.

Usage:  python 2D1DTOMAS.py [--workdir /tmp] [--R0 0.78] [--Ra 0.26] [--maxh 0.003] [--maxn 0] [--refinements 0]
(Tomator's coupledBTOMASIC passes --workdir, --R0 and --Ra.)

--reduction chooses how the 2D power becomes the 1D eP, HP in PowerDeposition.csv:
  midplane  (default) the cut at z = 0
  height    summed over the full height at each R: a Tomator cell is a full-height ring
(Tomator passes general_ic.rf_ic_reduction.)

--compare-height also writes <workdir>/PowerDeposition_compare.csv: the midplane cut above
next to the power summed over the full height at each R (what a Tomator cell, a full-height
ring, contains). PowerDeposition.csv, the file Tomator reads, is not changed by it.
"""
import argparse
import csv
import logging
import pickle
import time
import os

import numpy as np
from scipy.optimize import least_squares, nnls
from ngsolve import *

from pyRFplasma.system import System
from pyRFplasma.solve import Solve

# ============================================================
# Config
# ============================================================
ap = argparse.ArgumentParser()
ap.add_argument("--workdir", default="/tmp", help="directory for the exchange files, log and mesh cache")
ap.add_argument("--R0", type=float, default=0.780, help="major radius (m)")
ap.add_argument("--Ra", type=float, default=0.260, help="minor radius (m)")
ap.add_argument("--maxh", type=float, default=0.003)
ap.add_argument("--maxn", type=int, default=0,
                help="toroidal modes -maxn..maxn (1D script used 40; 2D script used 0)")
ap.add_argument("--refinements", type=int, default=2,
                help="adaptive resonance refinements (disables mesh caching)")
ap.add_argument("--I", type=int, default=1600)
ap.add_argument("--mapping", choices=["isotropic", "slab"], default="isotropic",
                help="isotropic: gaussian blobs centred at z=0 (same as the 2D solver). "
                     "slab: profile depends on rho only (exact 1D profile at every z)")
ap.add_argument("--ngauss-n", type=int, default=4)   # gaussians for ne
ap.add_argument("--ngauss-t", type=int, default=5)   # gaussians for Te / Ti
ap.add_argument("--ngauss-gas", type=int, default=3)  # gaussians for nH / nH2
ap.add_argument("--reduction", choices=["midplane", "height"], default="midplane",
                help="2D power to 1D: cut at z = 0, or summed over the full height at each R")
ap.add_argument("--compare-height", action="store_true",
                help="also write PowerDeposition_compare.csv: midplane cut vs power summed over the height")
args = ap.parse_args()

MAXH = args.maxh
MAXN = args.maxn
I = args.I
R0, Ra, Rant = args.R0, args.Ra, 0.210
order_mesh = 3
neutral_temperature = 55
species = "H"
NE_FLOOR, T_FLOOR = 1e10, 0.1     # keep dielectric well-behaved far from the core
GAS_FLOOR_REL = 1e-6              # neutral density floor, relative to its maximum
REFINE_FRACTION, MIN_REFINEMENT = 0.15, 20
CSV_IN = os.path.join(args.workdir, "DensAndTemp.csv")
CSV_OUT = os.path.join(args.workdir, "PowerDeposition.csv")

logging.basicConfig(filename=os.path.join(args.workdir, "pyrfplasma.log"), level=logging.INFO)
logger = logging.getLogger(__name__)
logger.info("Started 2D")


class Timer:
    def __init__(self, msg):
        self.msg = msg
    def __enter__(self):
        self.t = time.time()
    def __exit__(self, *a):
        logger.info(f"{self.msg} took {time.time() - self.t:.2f}s")
        print(f"{self.msg}: {time.time() - self.t:.2f}s")


# ============================================================
# Read profiles (same file/format as the 1D script)
# ============================================================
with open(CSV_IN) as f:
    header = f.readline().strip("\n")
cols = header.split(",")
freq = float(cols[-2])
Power = float(cols[-1]) * 1e3

P = np.genfromtxt(CSV_IN, delimiter=",", skip_header=1)  # header already skipped: all rows are data
resolution = P.shape[0]           # output points: one per Tomator grid point (nmeshp)
col = lambda name: P[:, cols.index(name)]

r = col("Ra") * 1e-2              # cm -> m
# ASSUMPTION: "Ra" is the major-radius coordinate. If it looks like an offset
# from R0 (or a minor radius) shift it onto the R axis.
if r.max() < R0 - 0.5 * Ra:
    r = R0 + r
    print("Profile radial coordinate interpreted as offset from R0")
ne_1d, Te_1d = col("Ne") * 1e6, col("Te")      # m^-3, eV
Ti_1d = col("THi")
nH_1d, nH2_1d = col("nH") * 1e6, col("nH2") * 1e6


# ============================================================
# Fast gaussian + constant fit (variable projection)
#   nonlinear params: centres + widths  -> least_squares
#   linear params: amplitudes + constant -> NNLS (inner solve, >= 0)
# ============================================================
def _design(rho, rho0, sig):
    G = np.exp(-(rho[:, None] - rho0[None, :]) ** 2 / (2 * sig[None, :] ** 2))
    return np.hstack([G, np.ones((rho.size, 1))])


def fit_profile(rr, yy, ng, sig_min=None, sig_max=0.15, npts=150):
    sig_min = sig_min or MAXH
    lo, hi = R0 - Ra, R0 + Ra
    rho = np.linspace(lo, hi, npts)
    order = np.argsort(rr)
    prof = np.interp(rho, rr[order], yy[order])
    scale = prof.max() if prof.max() > 0 else 1.0
    prof = prof / scale

    def resid(p):
        rho0, sig = p[:ng], p[ng:]
        A = _design(rho, rho0, sig)
        c, _ = nnls(A, prof)
        return A @ c - prof

    bounds = (np.r_[np.full(ng, lo), np.full(ng, sig_min)],
              np.r_[np.full(ng, hi), np.full(ng, sig_max)])
    starts = []
    peak = rho[np.argmax(prof)]
    for w in (0.04, 0.08):          # two cheap starts, keep the best
        c0 = np.linspace(lo, hi, ng)
        c0[np.argmin(abs(c0 - peak))] = peak
        starts.append(np.r_[c0, np.full(ng, w)])
    best = None
    for p0 in starts:
        s = least_squares(resid, np.clip(p0, *bounds), bounds=bounds,
                          max_nfev=60, x_scale=np.r_[np.full(ng, 0.05), np.full(ng, 0.02)])
        if best is None or s.cost < best.cost:
            best = s
        if np.sqrt(2 * best.cost / npts) < 0.02:   # good enough: skip the second start
            break
    rho0, sig = best.x[:ng], best.x[ng:]
    c, _ = nnls(_design(rho, rho0, sig), prof)
    err = np.sqrt(2 * best.cost / npts)
    return dict(rho0=rho0, sig=sig, amp=c[:-1] * scale, const=c[-1] * scale, rms_rel=err)


def eval_fit_2d(fit, rho1, z1, mapping):
    """Separable evaluation on the (rho, z) grid, indexed [i_rho, j_z]:
    exp(-drho^2/2s^2) * exp(-z^2/2s^2) is an outer product, so no 2D exponentials are needed."""
    out = np.full((rho1.size, z1.size), fit["const"], dtype=float)
    for A, s_, rho0 in zip(fit["amp"], fit["sig"], fit["rho0"]):
        if A == 0:
            continue
        g_rho = np.exp(-(rho1 - rho0) ** 2 / (2 * s_ ** 2))
        g_z = np.exp(-z1 ** 2 / (2 * s_ ** 2)) if mapping == "isotropic" else np.ones_like(z1)
        out += A * np.outer(g_rho, g_z)
    return out


with Timer("Fitting profiles"):
    fit_ne = fit_profile(r, ne_1d, args.ngauss_n)
    fit_Te = fit_profile(r, Te_1d, args.ngauss_t)
    fit_Ti = fit_profile(r, Ti_1d, args.ngauss_t)
    fit_nH = fit_profile(r, nH_1d, args.ngauss_gas)
    fit_nH2 = fit_profile(r, nH2_1d, args.ngauss_gas)
for name, f in (("ne", fit_ne), ("Te", fit_Te), ("Ti", fit_Ti), ("nH", fit_nH), ("nH2", fit_nH2)):
    print(f"  {name}: relative rms fit error {f['rms_rel']:.3%}")

points = 4 * (int(np.ceil(2 * Ra / MAXH)) + 1)
rho_ = np.linspace(R0 - Ra, R0 + Ra, points)
z_ = np.linspace(-Ra, Ra, points)
ne = np.maximum(eval_fit_2d(fit_ne, rho_, z_, args.mapping), NE_FLOOR)
Te = np.maximum(eval_fit_2d(fit_Te, rho_, z_, args.mapping), T_FLOOR)
Ti = np.maximum(eval_fit_2d(fit_Ti, rho_, z_, args.mapping), T_FLOOR)
gasn = {}
for key, f in (("H", fit_nH), ("H2", fit_nH2)):
    g = eval_fit_2d(f, rho_, z_, args.mapping)
    gasn[key] = np.maximum(g, GAS_FLOOR_REL * max(g.max(), 1.0))   # 2D neutral-density fields


# ============================================================
# Mesh (IC antenna geometry from the 2D solver; cached when not refining)
# ============================================================
def build_mesh(maxh):
    from netgen.geom2d import CSG2d, Circle, Rectangle, Solid2d
    geo = CSG2d()
    VesselWall = Circle(center=(R0, 0), radius=Ra, mat="Plasma", bc="Wall")
    CircleWithAntennaRadius = Circle(center=(R0, 0), radius=Ra - 0.045, mat="copper", bc="Wall")
    AntennaCut1 = Rectangle(pmin=(-3 + R0, -1), pmax=(0 + 0.78, 1), bc="Wall")
    r_ant = Ra - 0.045
    h = r_ant * np.sin(np.deg2rad(40)) - 0.001
    AntennaCut2 = Rectangle(pmin=(-4 + R0, h), pmax=(1, 1 + h), mat="copper", bc="Wall")
    AntennaCut3 = Rectangle(pmin=(-2 + R0, -1 - h), pmax=(1, -h), mat="copper", bc="Wall")
    CircleWithLessthanAntennaRadius = Circle(center=(R0, 0), radius=Ra - 0.05,
                                             mat="copper", bc="Antenna")
    Rant_ = R0 + Ra - 0.05
    w = 0.005
    angle = 8.67 * np.pi / 12
    p1 = (R0 + (Rant_ - R0) * np.sin(angle), (Rant_ - R0) * np.cos(angle))
    p2 = (R0 + (Ra + 0.001) * np.sin(angle), (Ra + 0.001) * np.cos(angle))
    drho, dz = p2[0] - p1[0], p2[1] - p1[1]
    L = np.hypot(drho, dz)
    nrho, nz = -dz / L, drho / L
    DiagonalCopper = Solid2d(
        [(p1[0] + w * nrho / 2, p1[1] + w * nz / 2),
         (p1[0] - w * nrho / 2, p1[1] - w * nz / 2),
         (p2[0] - w * nrho / 2, p2[1] - w * nz / 2),
         (p2[0] + w * nrho / 2, p2[1] + w * nz / 2)],
        mat="copper", bc="Wall")
    AntennaTop = Solid2d(
        [(p1[0] + w * nrho / 2, -(p1[1] + w * nz / 2)),
         (p1[0] - w * nrho / 2, -(p1[1] - w * nz / 2) + 0.1),
         (R0 + p2[0] - w * nrho / 2, -(p1[1] + w * nz / 2)),
         (R0 + p2[0] + w * nrho / 2, -(p1[1] - w * nz / 2))],
        mat="copper", bc="Wall")
    Antenna = (CircleWithAntennaRadius - CircleWithLessthanAntennaRadius + AntennaTop
               - AntennaCut1 - AntennaCut2 - AntennaCut3) + DiagonalCopper
    geo.Add(VesselWall - Antenna)
    with TaskManager():
        m = Mesh(geo.GenerateMesh(maxh=maxh))
    return m


cache = os.path.join(args.workdir, f"2Dmesh_{MAXH}_{R0}_{Ra}.pickle")
with Timer("Mesh"):
    mesh = None
    if args.refinements == 0 and os.path.exists(cache):
        try:
            with open(cache, "rb") as fh:
                mesh = pickle.load(fh)
        except Exception:
            mesh = None
    if mesh is None:
        mesh = build_mesh(MAXH)
        mesh.Curve(5)
        if args.refinements == 0:
            try:
                with open(cache, "wb") as fh:
                    pickle.dump(mesh, fh)
            except Exception as e:
                logger.info(f"mesh cache failed: {e}")
    else:
        mesh.Curve(5)


# ============================================================
# Systems
# ============================================================
def make_system(species_dict, m):
    s = System(species_dict, I, freq, Power, ne, Ti, Te, R0, Ra, m,
               gasnd=gasn, orientation="vertical", mode_numbers=MAXN,
               neutral_temperature=neutral_temperature)
    s.Epsilon2D(MAXH, temperature="CXD", simplified=False)
    return s


if args.refinements > 0:
    from pyRFplasma.mode_refinement import refine_for_modes
    for level in range(args.refinements):
        T = make_system({"e": 1, species: 1}, mesh)
        if refine_for_modes(mesh, T, modes="X", refine_fraction=REFINE_FRACTION) < MIN_REFINEMENT:
            break
        mesh.Refine()
    mesh = Mesh(mesh.ngmesh.Copy())
    mesh.Curve(5)

with Timer("Dielectrics"):
    TOMAS = make_system({"e": 1, species: 1}, mesh)
    TOMASe = make_system({"e": 1}, mesh)
    TOMASi = make_system({species: 1}, mesh)


# ============================================================
# Solve toroidal modes and sum the fields (as the 1D script does)
# ============================================================
modes = list(range(-MAXN, MAXN + 1))


with Timer(f"Solving {len(modes)} toroidal mode(s)"):
    E_sum = None
    for m in modes:
        solution = Solve(TOMAS)
        solution.GetSolutionToroidal(mode_number=int(m), power="ICDirichlet")
        if E_sum is None:
            E_sum = [GridFunction(g.space) for g in solution.result]
            for s_, g in zip(E_sum, solution.result):
                s_.vec.data = g.vec
        else:
            for s_, g in zip(E_sum, solution.result):
                s_.vec.data += g.vec


# ============================================================
# Power deposition + 1D cut at z = 0
# ============================================================
def power_cf(eps=None):
    """Solve.PowerDeposition2DV(gfu1, gfu2, customdiellectric=None) on the summed fields.
    (The keyword is spelled 'customdiellectric' in pyRFplasma; matched by prefix so a
    later spelling fix doesn't break this.)"""
    kw = {}
    if eps is not None:
        import inspect
        names = [n for n in inspect.signature(solution.PowerDeposition2DV).parameters
                 if n.startswith("customdi")]
        if not names:
            raise TypeError("PowerDeposition2DV has no custom-dielectric argument")
        kw[names[0]] = eps
    return solution.PowerDeposition2DV(E_sum[0], E_sum[1], **kw)


def line_cut(cf, rho_grid, z=0.0):
    out = np.full(len(rho_grid), 1e-12)
    inside = rho_grid < R0 + Rant                       # beyond the antenna: 1e-12 as in 1D
    rhos = rho_grid[inside]
    try:                                             # fast path: one vectorised evaluation
        vals = np.asarray(cf(mesh(rhos, np.full_like(rhos, z)))).reshape(rhos.size, -1)[:, 0].real
        if not np.all(np.isfinite(vals)):
            raise ValueError("non-finite")
    except Exception:                                # slow path: point by point
        vals = np.empty(rhos.size)
        for i, rho in enumerate(rhos):
            try:
                vals[i] = np.atleast_1d(cf(mesh(rho, z)))[0].real
            except Exception:                        # point outside mesh (wall / copper)
                vals[i] = 1e-12
    out[inside] = vals
    return np.maximum(out, 0)


def height_sum(cfs, the_mesh, rho_grid, half_height, dz, chunk=50000):
    """
    For every R in rho_grid: R * integral of cf dz over the plasma at that R (proportional to
    the power in a full toroidal ring of fixed width). Points in copper or outside the vessel
    are not in the mesh and count as zero. Returns ([one array per cf], plasma height per R).
    """
    nz = int(np.ceil(2 * half_height / dz))
    dz = 2 * half_height / nz
    zs = -half_height + dz * (np.arange(nz) + 0.5)              # midpoint rule
    nr = len(rho_grid)
    RR, ZZ = np.tile(rho_grid, nz), np.repeat(zs, nr)
    cell = np.tile(np.arange(nr), nz)
    sums, height = [np.zeros(nr) for _ in cfs], np.zeros(nr)
    for i in range(0, RR.size, chunk):
        pts = the_mesh(RR[i:i + chunk], ZZ[i:i + chunk])
        ok = np.asarray(pts["nr"]).ravel() >= 0                 # element number, -1: not in the mesh
        if not ok.any():
            continue
        pts, c = pts.ravel()[ok], cell[i:i + chunk][ok]
        height += np.bincount(c, minlength=nr) * dz
        for total, cf in zip(sums, cfs):
            v = np.asarray(cf(pts)).reshape(c.size, -1)[:, 0].real
            if not np.all(np.isfinite(v)):
                raise ValueError("non-finite power density")
            total += np.bincount(c, weights=v, minlength=nr) * dz
    return [np.maximum(total * rho_grid, 0) for total in sums], height


def height_power(rho_grid):
    """Height-summed electron and ion power (W per Tomator cell, total = Power) and the plasma height."""
    (tot, e_h, H_h), height = height_sum([power_cf(), power_cf(TOMASe.eps), power_cf(TOMASi.eps)],
                                         mesh, rho_grid, Ra, MAXH / 2)
    if not tot.sum() > 0:
        raise ValueError("no power found in the plasma")
    return e_h * Power / tot.sum(), H_h * Power / tot.sum(), height


def write_comparison(rho_grid, eP_mid, HP_mid, e_h, H_h, height):
    """Midplane cut vs height-summed power, both in W per Tomator cell with the same total."""
    path = os.path.join(args.workdir, "PowerDeposition_compare.csv")
    with open(path, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["R_cm", "eP_midplane", "HP_midplane", "eP_height", "HP_height", "plasma_height_cm"])
        wr.writerows(zip(rho_grid * 100, eP_mid, HP_mid, e_h, H_h, height * 100))
    Rcm = rho_grid * 100
    print("Share of the electron power (%)")
    print(f"  {'R (cm)':>10} {'midplane':>9} {'height':>9}")
    edges = [Rcm[0] - 1] + list(range(90, 105))
    for lo, hi in zip(edges, edges[1:]):
        sel = (Rcm >= lo) & (Rcm < hi)
        name = f"< {hi}" if lo < 90 and hi == 90 else f"{lo}-{hi}"
        print(f"  {name:>10} {100 * eP_mid[sel].sum() / eP_mid.sum():9.1f} {100 * e_h[sel].sum() / e_h.sum():9.1f}")
    print(f"  {'peak at':>10} {Rcm[np.argmax(eP_mid)]:9.2f} {Rcm[np.argmax(e_h)]:9.2f}  cm")
    print(f"Wrote {path}")


rho_out = np.linspace(R0 - Ra + 1e-6, R0 + Ra - 1e-6, resolution)
with Timer("Power deposition"):
    TP = line_cut(power_cf(), rho_out)
    scale = Power / np.sum(TP)                      # W per meshpoint
    eP = line_cut(power_cf(TOMASe.eps), rho_out) * scale
    HP = line_cut(power_cf(TOMASi.eps), rho_out) * scale

eP_mid, HP_mid = eP, HP
if args.reduction == "height":                       # no fallback: an error here must stop the run
    with Timer("Height-summed power"):
        eP, HP, plasma_height = height_power(rho_out)

with open(CSV_OUT, "w", newline="") as fh:
    wr = csv.writer(fh, delimiter=",")
    wr.writerow(["eP", "HP"])
    for a, b in zip(eP, HP):
        wr.writerow([a, b])
if args.compare_height:
    try:                                             # a diagnostic: never stop a Tomator run for it
        with Timer("Height-summed comparison"):
            if args.reduction != "height":
                e_h, H_h, plasma_height = height_power(rho_out)
            else:
                e_h, H_h = eP, HP
            write_comparison(rho_out, eP_mid, HP_mid, e_h, H_h, plasma_height)
    except Exception as e:
        logger.exception("height-summed comparison failed")
        print(f"[Warning]: height-summed comparison failed: {type(e).__name__}: {e}")
logger.info("Finished 2D")
print(f"Wrote {CSV_OUT}")
