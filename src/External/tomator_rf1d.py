"""
Shared helpers for Tomator's 1D pyRFplasma couplings:
  1DTOMASEC.py  (EC, module bTOMASEC_ARTHUR)
  1DTOMASIC.py  (IC, module bTOMASIC with "rf_ic_solver": "1D")

Exchange with Tomator (coupledBTOMASIC.cpp), all in --workdir:
  in : DensAndTemp.csv   header "Ra,Ne,Te,nHi,THi,nH,nH2,<freq Hz>,<Prf kW>",
                         one row per Tomator grid point (R in cm, densities in cm^-3, T in eV)
  out: PowerDeposition.csv  columns eP,HP: W deposited in each Tomator cell
                         [aR_i, aR_i+1] (last row 0), summing to the RF power.
                         Tomator divides by the cell volume to get eV/(cm^3 s).
"""
import argparse
import logging
import os
import time

import numpy as np
from numpy.polynomial import legendre as L

B0_PER_AMP = 5.7e-5      # pyRFplasma System: B0 = 5.7e-5 * I at R0, B ~ 1/R
SPEED_OF_LIGHT = 299792458.0

logger = logging.getLogger("tomator_rf1d")


# ----------------------------------------------------------------------------
# Command line, logging
# ----------------------------------------------------------------------------
def common_parser(description):
    ap = argparse.ArgumentParser(description=description)
    ap.add_argument("--workdir", default="/tmp", help="folder with DensAndTemp.csv; output goes here")
    ap.add_argument("--R0", type=float, default=0.780, help="major radius (m)")
    ap.add_argument("--Ra", type=float, default=0.260, help="minor radius (m)")
    ap.add_argument("--Bt", type=float, default=0.09, help="toroidal field at R0 (T); sets the coil current")
    ap.add_argument("--maxh", type=float, default=0.0008, help="element size away from the layers (m)")
    ap.add_argument("--order", type=int, default=3, help="finite-element order")
    ap.add_argument("--h-fine-factor", type=float, default=8.0, help="element size at the layers = maxh / this")
    ap.add_argument("--refine-width", type=float, default=0.005, help="+/- zone around a layer with the fine size (m)")
    ap.add_argument("--growth", type=float, default=0.05, help="growth of h away from that zone (m per m)")
    ap.add_argument("--meshscale", type=float, default=2.0, help="epsilon grid is this much finer than the finest element")
    ap.add_argument("--profile-step", type=float, default=1e-4, help="sampling of the profiles passed to System (m)")
    ap.add_argument("--b-dir", type=int, default=1, choices=(1, -1), help="+1: B0 along +phi, -1: along -phi")
    ap.add_argument("--slab", action="store_true", help="Cartesian slab instead of cylindrical metric terms")
    ap.add_argument("--neutral-temperature", type=float, default=55.0)
    ap.add_argument("--workers", type=int, default=None,
                    help="processes for the dielectric tensor (default: $TOMATOR_RF_WORKERS or all cores; 1 = serial)")
    return ap


def setup_logging(workdir, name):
    logging.basicConfig(filename=os.path.join(workdir, "pyrfplasma.log"), level=logging.INFO)
    logger.info(f"Started {name}")


class Timer:
    def __init__(self, msg):
        self.msg = msg

    def __enter__(self):
        self.t = time.time()

    def __exit__(self, *a):
        logger.info(f"{self.msg} took {time.time() - self.t:.2f}s")


# ----------------------------------------------------------------------------
# Profiles from Tomator
# ----------------------------------------------------------------------------
def read_tomator_profiles(workdir, R0, Ra, step):
    """
    Read DensAndTemp.csv. Returns a dict with
      freq (Hz), power (W), R_tomator (m, Tomator grid) and, sampled uniformly on
      [R0-Ra, R0+Ra] every `step` m (System maps its profile arrays onto that range by
      index): ne, Te, Ti, nH, nH2 in SI (m^-3, eV).
    """
    path = os.path.join(workdir, "DensAndTemp.csv")
    with open(path) as f:
        cols = f.readline().strip().split(",")
    freq = float(cols[-2])
    power = float(cols[-1]) * 1e3
    P = np.genfromtxt(path, delimiter=",", skip_header=1)
    col = lambda name: P[:, cols.index(name)]

    Rt = col("Ra") * 1e-2
    if abs(Rt[0] - (R0 - Ra)) > 1e-6 or abs(Rt[-1] - (R0 + Ra)) > 1e-6:
        logger.warning(f"Tomator grid {Rt[0]:.4f}..{Rt[-1]:.4f} m differs from R0 -/+ Ra "
                       f"= {R0 - Ra:.4f}..{R0 + Ra:.4f} m; profiles are interpolated onto the latter")
    N = int(round(2 * Ra / step)) + 1
    R = np.linspace(R0 - Ra, R0 + Ra, N)
    on = lambda y: np.interp(R, Rt, y)

    ne = np.maximum(on(col("Ne") * 1e6), 1e6)
    Te = np.maximum(on(col("Te")), 0.1)
    Ti = np.maximum(on(col("THi")), 0.1)
    nH = on(col("nH") * 1e6)
    nH2 = on(col("nH2") * 1e6)
    gas_floor = lambda g: np.maximum(g, 1e-6 * max(g.max(), 1.0))
    return dict(freq=freq, power=power, R_tomator=Rt, R=R, ne=ne, Te=Te, Ti=Ti,
                gasn={"H": gas_floor(nH), "H2": gas_floor(nH2)})


def coil_current(Bt):
    return Bt / B0_PER_AMP


# ----------------------------------------------------------------------------
# Parallel dielectric tensor
# ----------------------------------------------------------------------------
# System.GetEpsR evaluates the tensor radius by radius in Python, which dominates the run
# time. Every radius is independent, so the radii are split over worker processes and the
# pieces concatenated: each value is computed by the same code, so the tensor is
# bit-identical to the serial one. Workers are forked, so they share the System object
# without pickling it. Number of workers: --workers, else $TOMATOR_RF_WORKERS, else all
# cores; 1 = serial.
_EPS_SELF = None
_EPS_ORIG = None


def _eps_chunk(job):
    chunk, temperature, orientation = job
    return _EPS_ORIG(_EPS_SELF, chunk, temperature, orientation)


def default_workers():
    env = os.environ.get("TOMATOR_RF_WORKERS")
    return max(1, int(env)) if env else (os.cpu_count() or 1)


def enable_parallel_epsilon(System, workers):
    """Replace System.GetEpsR by a version that splits the radii over `workers` processes."""
    global _EPS_ORIG
    if workers <= 1 or getattr(System.GetEpsR, "_tomator_parallel", False):
        return
    import multiprocessing as mp
    try:
        ctx = mp.get_context("fork")
    except ValueError:
        logger.warning("fork start method not available: dielectric tensor computed serially")
        return
    orig = System.GetEpsR
    _EPS_ORIG = orig

    def GetEpsR(self, rarray, temperature, orientation="horizontal"):
        global _EPS_SELF
        rarray = np.asarray(rarray)
        w = min(workers, max(1, len(rarray) // 200))      # not worth it for tiny grids
        if w <= 1:
            return orig(self, rarray, temperature, orientation)
        _EPS_SELF = self
        chunks = np.array_split(rarray, 4 * w)            # several chunks per worker: load balance
        try:
            with ctx.Pool(w) as pool:
                parts = pool.map(_eps_chunk, [(c, temperature, orientation) for c in chunks])
        finally:
            _EPS_SELF = None
        return np.concatenate(parts)

    GetEpsR._tomator_parallel = True
    System.GetEpsR = GetEpsR
    logger.info(f"dielectric tensor: {workers} worker processes")


# ----------------------------------------------------------------------------
# 1D meshes
# ----------------------------------------------------------------------------
def build_mesh(nodes, points=None):
    """
    1D NGSolve mesh on `nodes`: walls "l" (HFS) and "r" (LFS), plus a 0D region per entry
    of `points` ({name: R}), placed on the node nearest to R (insert that node first).
    """
    import ngsolve as ngs
    from netgen.meshing import Mesh, MeshPoint, Pnt, Element0D, Element1D

    ngmesh = Mesh(dim=1)
    pnums = [ngmesh.Add(MeshPoint(Pnt(r, 0, 0))) for r in nodes]
    idx = ngmesh.AddRegion("plasma", dim=1)
    for i in range(len(pnums) - 1):
        ngmesh.Add(Element1D([pnums[i], pnums[i + 1]], index=idx))
    idl = ngmesh.AddRegion("l", dim=0)
    idr = ngmesh.AddRegion("r", dim=0)
    ngmesh.Add(Element0D(pnums[0], index=idl))
    ngmesh.Add(Element0D(pnums[-1], index=idr))
    for name, r in (points or {}).items():
        i = int(np.argmin(np.abs(nodes - r)))
        ngmesh.Add(Element0D(pnums[i], index=ngmesh.AddRegion(name, dim=0)))
    return ngs.Mesh(ngmesh)


def graded_nodes(a, b, hmax, hfine, width, growth, centers):
    """h = hfine within `width` of a centre, growing linearly (rate `growth`) to hmax."""
    centers = np.asarray(centers, dtype=float)

    def h(r):
        if centers.size == 0:
            return hmax
        d = np.min(np.abs(r - centers))
        return min(hmax, hfine + growth * max(0.0, d - width))

    nodes = [a]
    while nodes[-1] < b:
        nodes.append(nodes[-1] + h(nodes[-1]))
    nodes = np.array(nodes)
    return a + (nodes - a) * (b - a) / (nodes[-1] - a)


def insert_node(nodes, r):
    """Add a node at r (if not already within 1e-9 m of one)."""
    if np.min(np.abs(nodes - r)) < 1e-9:
        return nodes
    return np.sort(np.append(nodes, r))


def gauss_points(nodes, nq):
    """Gauss points and weights per element, flattened (element-major)."""
    xi, wq = L.leggauss(nq)
    a, b = nodes[:-1, None], nodes[1:, None]
    Rq = (0.5 * (a + b) + 0.5 * (b - a) * xi).ravel()
    Wq = (0.5 * (b - a) * wq).ravel()
    return Rq, Wq


# ----------------------------------------------------------------------------
# Layers (cold plasma, real parts)
# ----------------------------------------------------------------------------
def crossings(R, f):
    """R positions where f changes sign, by linear interpolation."""
    out = []
    for i in range(len(R) - 1):
        a, b = f[i], f[i + 1]
        if np.isfinite(a) and np.isfinite(b) and a * b < 0:
            out.append(R[i] - a * (R[i + 1] - R[i]) / (b - a))
    return out


def stix(eps_cf, pts):
    """S, D, P (complex) of a Stix-frame tensor CoefficientFunction at mesh points."""
    e = eps_cf(pts)                    # (N, 9), row-major 3x3; eps_xy = -iD
    return e[:, 0], 1j * e[:, 1], e[:, 8]


def species_XY(eps_species_cf, pts):
    """X = wp^2/w^2 and Y = |wc|/w of one species, from a tensor with only that species."""
    S, D, P = stix(eps_species_cf, pts)
    X = (1 - P).real
    with np.errstate(divide="ignore", invalid="ignore"):
        Y = np.abs((D / (1 - S)).real)
    return X, Y


def log_layers(layers, title):
    logger.info(f"{title}: " + ("none" if not layers else
                ", ".join(f"{name} at R = {r:.4f} m" for r, name, kind in layers)))


# ----------------------------------------------------------------------------
# Power per Tomator cell, output
# ----------------------------------------------------------------------------
def cell_power(nodes, Rq, Wq, p, R_cells, nq):
    """
    Power in each Tomator cell [R_i, R_i+1] (last cell 0) from a power density p at the Gauss
    points: dP/dR ~ R p, integrated per element, accumulated, and interpolated at the cell edges.
    The total is conserved however narrow the deposition peak is.
    """
    el = np.sum((Wq * Rq * p).reshape(-1, nq), axis=1)
    F = np.concatenate([[0.0], np.cumsum(el)])
    Fc = np.interp(R_cells, nodes, F)
    out = np.zeros_like(R_cells)
    out[:-1] = np.diff(Fc)
    return out


def write_power(workdir, power, P_tot, P_e, P_i):
    """Scale so the total deposited power equals `power` (W) and write PowerDeposition.csv."""
    total = P_tot.sum()
    if not np.isfinite(total) or total <= 0:
        raise RuntimeError(f"total deposited power is {total}; cannot normalise")
    scale = power / total
    eP, HP = P_e * scale, P_i * scale
    logger.info(f"power fractions: electrons {eP.sum() / power:.4f}, ions {HP.sum() / power:.4f}")
    path = os.path.join(workdir, "PowerDeposition.csv")
    with open(path, "w") as f:
        f.write("eP,HP\n")
        for a, b in zip(eP, HP):
            f.write(f"{a:.10e},{b:.10e}\n")
    logger.info(f"wrote {path}")
