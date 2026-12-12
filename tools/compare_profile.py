#!/usr/bin/env python3
"""
Compare a Tomator profile with a measured one: overlay and error.

For every quantity (default ne and Te) one column with
  top     the simulated profile at the chosen time (default: the last saved one; with
          --start also the first saved one, dashed) on top of the measurement (black dots)
  bottom  the relative error (simulated - measured) / measured in %, at the measured
          points, with the RMS and mean error inside --window written in the legend
The window (e.g. in front of the antenna) is shaded, the antenna (--rant) is a vertical line.
The same numbers are printed as a table.

--scale-fit [Q ...] compares the shape only: the simulated profile is multiplied by the one
factor c that minimises the RMS relative error inside the window (or the shown range),
  c = sum(s_i/m_i) / sum((s_i/m_i)^2)      (s simulated, m measured, at the measured points)
for all quantities, or only for the ones named (e.g. --scale-fit ne). The factor is shown in
the legend and the table: c > 1 means Tomator is too low by that factor.

Examples:
  python tools/compare_profile.py Res_20261212_001828.csv --profile tools/profiles/11.44Mhz.csv \\
      --r-col POS --r-offset 78 --r-scale -0.1 --window 95 100 --rant 100 -o compare.png
  # several runs in one figure, at t = 1 ms
  python tools/compare_profile.py scan_11.44Mhz/D*_V*/restart.csv --profile ... --time 1e-3

Quantities: --q QUANTITY:COLUMN:SCALE, default  ne:N:1e-6 Te:T:1  (Tomator column or a
temperature T<species> = E<species>/(1.5 n<species>) : column of the measured file : factor
from the measured units to Tomator's, cm^-3 and eV).

Needs matplotlib for the figure (the table is printed without it).
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from transient_check import display_names, interp, read_results, read_target  # noqa: E402

LABELS = {"ne": ("n$_e$", "cm$^{-3}$"), "Te": ("T$_e$", "eV")}


def pick(slices, t):
    """Slice closest to time t (None: the last one)."""
    if t is None:
        return slices[-1]
    return min(slices, key=lambda s: abs(s[0] - t))


def errors(R, q, MR, MV, rng):
    """Relative error (%) of q (on grid R) at the measured points MR inside rng."""
    out = []
    for r, m in zip(MR, MV):
        if rng[0] <= r <= rng[1] and R[0] <= r <= R[-1] and m != 0 and math.isfinite(m):
            out.append((r, 100.0 * (interp(r, R, q) - m) / abs(m)))
    return out


def fit_factor(R, q, MR, MV, region):
    """Factor c minimising sum(((c s - m) / m)^2) over the measured points in region."""
    ratios = [interp(r, R, q) / m for r, m in zip(MR, MV)
              if region[0] <= r <= region[1] and R[0] <= r <= R[-1] and m != 0 and math.isfinite(m)]
    ratios = [x for x in ratios if math.isfinite(x)]
    den = sum(x * x for x in ratios)
    return sum(ratios) / den if den > 0 else 1.0


def stats(err, window):
    vals = [e for r, e in err if window is None or window[0] <= r <= window[1]]
    vals = [v for v in vals if math.isfinite(v)]
    if not vals:
        return float("nan"), float("nan")
    return math.sqrt(sum(v * v for v in vals) / len(vals)), sum(vals) / len(vals)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="+", help="Tomator results file(s)")
    ap.add_argument("--profile", required=True, help="measured profile (CSV with a header)")
    ap.add_argument("--r-col", default="POS", help="R column of the measured file (index or name, default POS)")
    ap.add_argument("--r-offset", type=float, default=78.0, help="R (cm) = offset + scale * column (default 78)")
    ap.add_argument("--r-scale", type=float, default=-0.1, help="(default -0.1: POS in mm, positive towards the HFS)")
    ap.add_argument("--q", nargs="+", default=["ne:N:1e-6", "Te:T:1"], metavar="Q:COL:SCALE",
                    help="quantities to compare (default ne:N:1e-6 Te:T:1)")
    ap.add_argument("--time", type=float, help="time to compare (s; the closest saved one; default the last)")
    ap.add_argument("--start", action="store_true", help="also show the first saved profile (dashed)")
    ap.add_argument("--window", nargs=2, type=float, metavar=("RMIN", "RMAX"),
                    help="region for the RMS / mean error, shaded in the figure (cm)")
    ap.add_argument("--range", nargs=2, type=float, metavar=("RMIN", "RMAX"),
                    help="R range shown (cm; default: the measured range)")
    ap.add_argument("--rant", type=float, help="antenna position (cm), drawn as a vertical line")
    ap.add_argument("--log", action="store_true", help="logarithmic axis for the densities")
    ap.add_argument("--scale-fit", nargs="*", metavar="Q",
                    help="compare shapes: scale the simulated profile by the best-fit factor (all quantities, "
                         "or only those named)")
    ap.add_argument("-o", "--output", default="compare.png", help="figure to write (default compare.png)")
    args = ap.parse_args()

    terms = []
    for spec in args.q:
        parts = spec.split(":")
        if len(parts) not in (2, 3):
            sys.exit(f"--q {spec}: use QUANTITY:COLUMN[:SCALE]")
        scale = float(parts[2]) if len(parts) == 3 else 1.0
        MR, MV = read_target(args.profile, args.r_scale, scale, args.r_col, parts[1], r_offset=args.r_offset)
        terms.append(dict(q=parts[0], MR=MR, MV=MV))
    quantities = [t["q"] for t in terms]
    rng = tuple(args.range) if args.range else (min(terms[0]["MR"]), max(terms[0]["MR"]))
    window = tuple(args.window) if args.window else None

    names = display_names(args.results)
    runs = []
    for path in args.results:
        slices = read_results(path, quantities)
        runs.append((names[path], pick(slices, args.time), slices[0]))

    # best-fit factors per run and quantity (1 without --scale-fit)
    scaled = set() if args.scale_fit is None else set(args.scale_fit or quantities)
    unknown = scaled - set(quantities)
    if unknown:
        sys.exit(f"--scale-fit {' '.join(sorted(unknown))}: not among the compared quantities {quantities}")
    region = window or rng
    for k, (name, (t, R, qd), first) in enumerate(runs):
        fac = {term["q"]: (fit_factor(R, qd[term["q"]], term["MR"], term["MV"], region) if term["q"] in scaled else 1.0)
               for term in terms}
        qs = {q: [fac[q] * v for v in qd[q]] for q in quantities}
        runs[k] = (name, (t, R, qs), first, fac)

    # ---- table
    where = f"R = {window[0]:g}..{window[1]:g} cm" if window else f"R = {rng[0]:g}..{rng[1]:g} cm"
    print(f"relative error (simulated - measured) / measured, {where}"
          + (f"; scaled to fit: {', '.join(q for q in quantities if q in scaled)}" if scaled else ""))
    print(f"  {'file':<36} {'t [s]':>10}" + "".join(f" {'RMS ' + q:>10} {'mean ' + q:>10}"
                                                  + (f" {'factor ' + q:>10}" if q in scaled else "") for q in quantities))
    for name, (t, R, qd), _, fac in runs:
        line = f"  {name[:36]:<36} {t:10.4g}"
        for term in terms:
            rms_e, mean_e = stats(errors(R, qd[term["q"]], term["MR"], term["MV"], rng), window)
            line += f" {rms_e:9.1f}% {mean_e:9.1f}%" + (f" {fac[term['q']]:10.3g}" if term["q"] in scaled else "")
        print(line)

    # ---- figure
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available: no figure written", file=sys.stderr)
        return
    n = len(terms)
    fig, axes = plt.subplots(2, n, figsize=(6 * n, 6.5), sharex=True, squeeze=False,
                             gridspec_kw=dict(height_ratios=[2.2, 1]))
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for j, term in enumerate(terms):
        top, bot = axes[0][j], axes[1][j]
        q = term["q"]
        sym, unit = LABELS.get(q, (q, ""))
        sel = [(r, v) for r, v in zip(term["MR"], term["MV"]) if rng[0] <= r <= rng[1]]
        top.plot([r for r, _ in sel], [v for _, v in sel], "o-", color="k", ms=3.5, lw=0.8,
                 label="measured", zorder=5)
        for k, (name, (t, R, qd), (t0, R0, qd0), fac) in enumerate(runs):
            c = colors[k % len(colors)]
            idx = [i for i, r in enumerate(R) if rng[0] <= r <= rng[1]]
            tag = name if len(runs) > 1 else "Tomator"
            top.plot([R[i] for i in idx], [qd[q][i] for i in idx], "-", color=c, lw=2, label=f"{tag}, t = {t:.3g} s" + (f" (x {fac[q]:.3g})" if q in scaled else ""))
            if args.start:
                idx0 = [i for i, r in enumerate(R0) if rng[0] <= r <= rng[1]]
                top.plot([R0[i] for i in idx0], [qd0[q][i] for i in idx0], "--", color=c, lw=1,
                         label=f"{tag}, t = {t0:.3g} s (start, not scaled)")
            err = errors(R, qd[q], term["MR"], term["MV"], rng)
            rms_e, mean_e = stats(err, window)
            bot.plot([r for r, _ in err], [e for _, e in err], "o-", color=c, ms=3, lw=1.2,
                     label=f"{'in window: ' if window else ''}RMS {rms_e:.1f} %, mean {mean_e:+.1f} %")
        bot.axhline(0, color="k", lw=0.8)
        for a in (top, bot):
            if window:
                a.axvspan(window[0], window[1], color="0.85", alpha=0.6, lw=0, zorder=0)
            if args.rant is not None:
                a.axvline(args.rant, color="tab:red", ls=":", lw=1.5)
            a.grid(alpha=0.3)
        if args.rant is not None:
            top.text(args.rant, 1.0, " antenna", color="tab:red", va="top", ha="left", fontsize=8,
                     transform=top.get_xaxis_transform())
        if args.log and q.startswith("n"):
            top.set_yscale("log")
        top.set_ylabel(f"{sym} ({unit})" if unit else sym)
        top.set_title(f"{sym}: Tomator vs measurement" + (" (shape: Tomator scaled to fit)" if q in scaled else ""))
        top.legend(fontsize=8)
        bot.set_ylabel("error (%)")
        bot.set_xlabel("R (cm)")
        bot.legend(fontsize=8)
        bot.set_xlim(rng)
    fig.tight_layout()
    fig.savefig(args.output, dpi=130)
    print(f"figure written to {args.output}")


if __name__ == "__main__":
    main()
