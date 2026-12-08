#!/usr/bin/env python3
"""
Build a Tomator restart file (for "bfinput": true) that starts from a measured profile.

A restart file is a full Tomator results file: every species with its energy and gradient
columns on Tomator's grid. A measurement only gives ne (and Te), so the rest comes from a
template: an existing Tomator results file made with the same nmeshp (its last saved time
slice is used).

What is set (inside the measured range, optionally limited by --window):
  electrons  ne = measured density, Ee = 1.5 ne Te with Te measured (or the template Te
             with --keep-te)
  ions       every ion density (H+, H2+, H3+, He+, He2+, C+ .. C4+) multiplied by
             f = ne_measured / ne_template: the template's ion mix is kept and the plasma
             stays exactly quasi-neutral; ion energies scale with their densities, so the
             ion temperatures are those of the template
  neutrals   unchanged (template)
Outside that range the template values are kept. All gradient columns are recomputed by
central differences (one-sided at the ends), as Tomator does after each time step.
tmain is set to 0.

The measured profile can be smoothed first (--smooth N: moving average over N measured
points). Noise in the starting profile relaxes faster for larger D, so an unsmoothed noisy
profile makes the initial rate of change depend on the noise, which biases a (D, V) ranking
towards small D.

Example (measured "POS,T,N" file, POS in mm from the centre, positive towards the HFS):
  python tools/make_restart.py --template Res_20261208_120000.csv --profile 11.44Mhz.csv \\
      --r-col POS --r-offset 78 --r-scale -0.1 --ne-col N --ne-scale 1e-6 --te-col T \\
      --smooth 3 -o restart_11.44MHz.csv

Only the Python standard library is needed.
"""
import argparse
import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from transient_check import read_target, interp   # noqa: E402

ION_DENSITIES = {  # density column: (energy column or None, charge)
    "nHi": ("EHi", 1), "nH2i": ("EH2i", 1), "nH3i": ("EH3i", 1),
    "nHeII": ("EHeII", 1), "nHeIII": ("EHeIII", 2),
    "nCII": (None, 1), "nCIII": (None, 2), "nCIV": (None, 3), "nCV": (None, 4),
}
# value column -> gradient column, as written by Tomator
GRADIENTS = {
    "ne": "dne", "Ee": "dEe", "nH": "dnH", "EH": "dEH", "nH2": "dnH2", "EH2": "dEH2",
    "nHi": "dnHi", "EHi": "dEHi", "nH2i": "dnH2i", "EH2i": "dEH2i", "nH3i": "dnH3i", "EH3i": "dEH3i",
    "nHeI": "dnHeI", "EHeI": "dEHeI", "nHeII": "dnHeII", "EHeII": "dEHeII",
    "nHeIII": "dnHeIII", "EHeIII": "dEHeIII",
    "nCI": "xnCI", "nCII": "xnCII", "nCIII": "xnCIII", "nCIV": "xnCIV", "nCV": "xnCV",
}


def read_last_slice(path):
    with open(path, newline="") as f:
        reader = csv.reader(f)
        header = [h.strip() for h in next(reader)]
        rows = [[v.strip() for v in row] for row in reader if len(row) >= len(header)]
    if "tmain" not in header or "RadialPositions" not in header:
        sys.exit(f"{path}: not a Tomator results file (no tmain / RadialPositions column)")
    it = header.index("tmain")
    times = {}
    for row in rows:
        try:
            times.setdefault(float(row[it]), []).append(row)
        except ValueError:
            continue
    t = max(times)
    block = times[t]
    ir = header.index("RadialPositions")
    n_unique = len({row[ir] for row in block})
    block = sorted(block[-n_unique:], key=lambda row: float(row[ir]))
    data = {name: [float(row[i]) for row in block] for i, name in enumerate(header)}
    return header, data, t


def smooth(xs, ys, n):
    if n <= 1:
        return ys
    h = n // 2
    out = []
    for i in range(len(ys)):
        lo, hi = max(0, i - h), min(len(ys), i + h + 1)
        out.append(sum(ys[lo:hi]) / (hi - lo))
    return out


def gradient(R, y):
    n = len(R)
    g = [0.0] * n
    for i in range(1, n - 1):
        g[i] = (y[i + 1] - y[i - 1]) / (R[i + 1] - R[i - 1])
    g[0] = (y[1] - y[0]) / (R[1] - R[0])
    g[-1] = (y[-1] - y[-2]) / (R[-1] - R[-2])
    return g


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--template", required=True, help="Tomator results file with the same nmeshp (last slice used)")
    ap.add_argument("--profile", required=True, help="measured profile (columns picked with --r-col/--ne-col/--te-col)")
    ap.add_argument("--r-col", default="0", help="R column (index or header name)")
    ap.add_argument("--r-offset", type=float, default=0.0, help="R (cm) = offset + scale * column")
    ap.add_argument("--r-scale", type=float, default=1.0)
    ap.add_argument("--ne-col", required=True, help="density column")
    ap.add_argument("--ne-scale", type=float, default=1.0, help="to cm^-3 (1e-6 for m^-3)")
    ap.add_argument("--te-col", help="electron temperature column (eV); omit or --keep-te to keep the template Te")
    ap.add_argument("--te-scale", type=float, default=1.0)
    ap.add_argument("--keep-te", action="store_true", help="keep the template electron temperature")
    ap.add_argument("--window", nargs=2, type=float, metavar=("RMIN", "RMAX"),
                    help="only replace inside this R range (cm); default: the whole measured range")
    ap.add_argument("--smooth", type=int, default=1, help="moving average over N measured points (1 = none)")
    ap.add_argument("-o", "--output", required=True, help="restart file to write")
    args = ap.parse_args()

    header, d, t_template = read_last_slice(args.template)
    R = d["RadialPositions"]
    MR, Mn = read_target(args.profile, args.r_scale, args.ne_scale, args.r_col, args.ne_col, r_offset=args.r_offset)
    Mn = smooth(MR, Mn, args.smooth)
    use_te = args.te_col and not args.keep_te
    if use_te:
        TR, MT = read_target(args.profile, args.r_scale, args.te_scale, args.r_col, args.te_col, r_offset=args.r_offset)
        MT = smooth(TR, MT, args.smooth)

    lo, hi = MR[0], MR[-1]
    if args.window:
        lo, hi = max(lo, args.window[0]), min(hi, args.window[1])
    inside = [lo <= r <= hi for r in R]
    if not any(inside):
        sys.exit(f"no Tomator grid points inside {lo:g}..{hi:g} cm")

    n_changed = 0
    for i, r in enumerate(R):
        if not inside[i]:
            continue
        ne_old = d["ne"][i]
        ne_new = interp(r, MR, Mn)
        if not (ne_new > 0 and ne_old > 0):
            continue
        Te = interp(r, TR, MT) if use_te else d["Ee"][i] / (1.5 * ne_old)
        f = ne_new / ne_old
        d["ne"][i] = ne_new
        d["Ee"][i] = 1.5 * ne_new * Te
        for nk, (ek, _) in ION_DENSITIES.items():
            if nk in d:
                d[nk][i] *= f
                if ek and ek in d:
                    d[ek][i] *= f
        n_changed += 1

    # quasi-neutrality check (only where Tomator's own ne was quasi-neutral to begin with)
    worst = 0.0
    for i in range(len(R)):
        if inside[i]:
            q = sum(z * d[nk][i] for nk, (_, z) in ION_DENSITIES.items() if nk in d)
            worst = max(worst, abs(q - d["ne"][i]) / d["ne"][i])

    for col, gcol in GRADIENTS.items():
        if col in d and gcol in d:
            d[gcol] = gradient(R, d[col])
    d["tmain"] = [0.0] * len(R)

    with open(args.output, "w", newline="") as f:
        f.write(",".join(header) + "\n")
        for i in range(len(R)):
            f.write(",".join(f"{d[name][i]:.10e}" for name in header) + "\n")

    print(f"template {args.template} (t = {t_template:.4g} s), {len(R)} grid points, {R[0]:g}..{R[-1]:g} cm")
    print(f"replaced ne{', Te' if use_te else ''} and scaled the ions at {n_changed} points in {lo:g}..{hi:g} cm"
          f"{f' (measurement smoothed over {args.smooth} points)' if args.smooth > 1 else ''}")
    print(f"quasi-neutrality there: max |sum Z n_i - ne| / ne = {worst:.2e} "
          f"(as in the template; the ions were scaled by the same factor as ne)")
    print(f"wrote {args.output} (tmain = 0)")


if __name__ == "__main__":
    main()
