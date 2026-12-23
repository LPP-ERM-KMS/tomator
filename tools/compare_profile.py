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

--shift-fit [Q ...] also moves the simulated profiles to the left (to smaller R) by one
common shift dR (cm, 0 >= dR >= -max-shift) for all quantities named (default: all).
How dR is chosen (--shift-on):
  peak  (default) line up the peak of --peak-of (default Te): the dR that best matches that
        quantity (after its best factor with --scale-fit) at the measured points within
        +-peak-width (default 1.5 cm) of the measured peak; the measured peak is searched in
        the window widened by --max-shift on both sides
  fit   the dR that gives the smallest mean squared RMS relative error over the shifted
        quantities in the window
With --scale-fit every quantity gets its own best factor (after the shift), so
--scale-fit --shift-fit gives a factor per quantity and one shift for both ne and Te.
dR = -1 means Tomator's profiles lie 1 cm too far outwards. The shifted position of the
limiter, --limiter + dR (default: --rant + dR), is drawn as a dashed vertical line labelled
"shift to limiter".

--scale-on peak takes the factor of --peak-of (default Te) from the band +-peak-width around
the measured peak instead of the whole window, so the peak heights match (the other
quantities keep their window-wide factor). Use it when the peak is narrow: over the whole
window a single factor is set mostly by the flat part around the peak. A peak that would need a shift to
the right gives dR = 0 (and a note).

--best-time looks at every saved time (or those in --time-range) instead of one, applies the
same scaling / shifting to each, and uses the one with the smallest error: the mean over the
quantities of the squared RMS relative error in the window. The 5 best times are listed.

Set by hand (--factor, --offset): a fixed factor and / or a fixed R offset (cm, positive =
outwards) per quantity, e.g. --factor Te=1.2 ne=0.7 --offset Te=-0.8 ne=-0.5. A value set by
hand replaces the fitted one for that quantity only; with --scale-fit a factor that is not set
by hand is fitted after the offset has been applied.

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

PEAK_TOL = 0.25      # cm: peaks closer than this (half the measured spacing) count as lined up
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


def best_shift(R, items, region, max_shift, step):
    """
    One common shift to the left (0 >= d >= -max_shift) for all items (q, profile, MR, MV, scale):
    the d with the smallest mean of the squared RMS relative errors. Returns (d, {q: factor}).
    """
    n0 = {q: len(errors(R, v, MR, MV, region)) for q, v, MR, MV, _ in items}
    best = (float("inf"), 0.0, {q: 1.0 for q, *_ in items})
    for k in range(int(round(max_shift / step)) + 1):
        d = -k * step
        Rs = [r + d for r in R]
        total, facs = 0.0, {}
        for q, v, MR, MV, scale in items:
            c = fit_factor(Rs, v, MR, MV, region) if scale else 1.0
            err = errors(Rs, [c * x for x in v], MR, MV, region)
            if len(err) < n0[q] or not err:             # shifted off the measured points: not comparable
                total = float("inf")
                break
            total += sum(e * e for _, e in err) / len(err)
            facs[q] = c
        if total < best[0] - 1e-12:                     # ties: the smaller shift (found first) wins
            best = (total, d, facs)
    return best[1], best[2]


def peak_position(R, q, region):
    """R of the maximum of q inside region, refined with a parabola through the top 3 points."""
    idx = [i for i, r in enumerate(R) if region[0] <= r <= region[1] and math.isfinite(q[i])]
    if not idx:
        return None
    i = max(idx, key=lambda k: q[k])
    if 0 < i < len(R) - 1 and (i - 1) in idx and (i + 1) in idx:
        (x0, x1, x2), (y0, y1, y2) = R[i - 1:i + 2], q[i - 1:i + 2]
        den = (x0 - x1) * (x0 - x2) * (x1 - x2)
        a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den if den else 0.0
        b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den if den else 0.0
        if a < 0:
            return min(max(-b / (2 * a), x0), x2)
    return R[i]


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
    ap.add_argument("--best-time", action="store_true",
                    help="use the saved time that matches best (after the scaling / shifting chosen), per run")
    ap.add_argument("--time-range", nargs=2, type=float, metavar=("TMIN", "TMAX"),
                    help="with --best-time: only look at saved times in this range (s)")
    ap.add_argument("--start", action="store_true", help="also show the first saved profile (dashed)")
    ap.add_argument("--window", nargs=2, type=float, metavar=("RMIN", "RMAX"),
                    help="region for the RMS / mean error, shaded in the figure (cm)")
    ap.add_argument("--range", nargs=2, type=float, metavar=("RMIN", "RMAX"),
                    help="R range shown (cm; default: the measured range)")
    ap.add_argument("--factor", nargs="+", default=[], metavar="Q=VALUE",
                    help="multiply the simulated quantity by this (e.g. Te=1.2 ne=0.7); overrides --scale-fit for it")
    ap.add_argument("--offset", nargs="+", default=[], metavar="Q=CM",
                    help="move the simulated quantity by this along R (cm, + = outwards; e.g. Te=-0.8 ne=-0.5); "
                         "overrides --shift-fit for it")
    ap.add_argument("--rant", type=float, help="antenna position (cm), drawn as a vertical line")
    ap.add_argument("--limiter", type=float,
                    help="limiter position (cm) for the 'shift to limiter' line at limiter + dR (default: --rant)")
    ap.add_argument("--log", action="store_true", help="logarithmic axis for the densities")
    ap.add_argument("--scale-fit", nargs="*", metavar="Q",
                    help="compare shapes: scale the simulated profile by the best-fit factor (all quantities, "
                         "or only those named)")
    ap.add_argument("--shift-fit", nargs="*", metavar="Q",
                    help="also move the simulated profiles to the left (smaller R) by one common shift to fit "
                         "(all quantities, or only those named)")
    ap.add_argument("--max-shift", type=float, default=3.0, help="largest shift to the left tried (cm, default 3)")
    ap.add_argument("--shift-step", type=float, default=0.05, help="shift resolution for --shift-on fit (cm, default 0.05)")
    ap.add_argument("--shift-on", choices=["peak", "fit"], default="peak",
                    help="choose the shift by lining up the peak of --peak-of (default) or by the smallest error")
    ap.add_argument("--peak-of", default="Te", help="quantity whose peak is lined up (default Te)")
    ap.add_argument("--scale-on", choices=["window", "peak"], default="window",
                    help="fit the factor of --peak-of over the whole window (default) or the band around its peak")
    ap.add_argument("--peak-width", type=float, default=1.5,
                    help="half width (cm) of the band around the measured peak that is matched (default 1.5)")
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
    all_slices = {}
    for path in args.results:
        slices = read_results(path, quantities)
        all_slices[names[path]] = slices
        runs.append((names[path], pick(slices, args.time), slices[0]))

    # best-fit factor and shift per run and quantity (1 and 0 without --scale-fit / --shift-fit)
    def chosen(opt, flag):
        sel = set() if opt is None else set(opt or quantities)
        if sel - set(quantities):
            sys.exit(f"{flag} {' '.join(sorted(sel - set(quantities)))}: not among the compared quantities {quantities}")
        return sel
    scaled, shifted = chosen(args.scale_fit, "--scale-fit"), chosen(args.shift_fit, "--shift-fit")
    if args.shift_step <= 0 or args.max_shift < 0:
        sys.exit("--shift-step must be > 0 and --max-shift >= 0")
    def by_hand(items, flag):
        out = {}
        for item in items:
            q, sep, val = item.partition("=")
            if not sep or q not in quantities:
                sys.exit(f"{flag} {item}: use Q=VALUE with Q one of {quantities}")
            try:
                out[q] = float(val)
            except ValueError:
                sys.exit(f"{flag} {item}: {val} is not a number")
        return out
    man_fac, man_off = by_hand(args.factor, "--factor"), by_hand(args.offset, "--offset")
    has_fac, has_sh = scaled | set(man_fac), shifted | set(man_off)
    if ((shifted and args.shift_on == "peak") or (args.scale_on == "peak" and scaled)) and args.peak_of not in quantities:
        sys.exit(f"--peak-of {args.peak_of}: not among the compared quantities {quantities}")
    if args.scale_on == "peak" and args.peak_of not in scaled:
        print(f"note: --scale-on peak has no effect: {args.peak_of} is not scaled (use --scale-fit)", flush=True)
    region = window or rng
    def adapt(name, sl, verbose=True):
        """Factors and shifts for one saved slice: ((t, R per quantity, scaled values), factors, shifts)."""
        t, R, qd = sl
        say = print if verbose else (lambda *a, **k: None)
        fac, sh, Rq, qs = {}, {}, {}, {}
        peak_scaling = args.scale_on == "peak" and args.peak_of in scaled
        if (shifted and args.shift_on == "peak") or peak_scaling:
            pterm = next(term for term in terms if term["q"] == args.peak_of)
            search = (region[0] - args.max_shift, region[1] + args.max_shift)
            p_meas = peak_position(pterm["MR"], pterm["MV"], search)
            p_sim = peak_position(R, qd[args.peak_of], search)
            if p_meas is None or p_sim is None:
                sys.exit(f"no {args.peak_of} peak found in R = {search[0]:g}..{search[1]:g} cm")
            band = (p_meas - args.peak_width, p_meas + args.peak_width)
        if shifted and args.shift_on == "peak":
            # only to the left, and not much further than the distance between the peaks
            limit = min(args.max_shift, max(0.0, p_sim - p_meas + args.peak_width / 2))
            further_in = p_sim < p_meas - PEAK_TOL          # clearly further in: a left shift cannot help
            if further_in:
                d = 0.0
            else:
                d, _ = best_shift(R, [(args.peak_of, qd[args.peak_of], pterm["MR"], pterm["MV"], args.peak_of in scaled)],
                                  band, limit, args.shift_step)
            say(f"{name}: {args.peak_of} peak measured at R ~ {p_meas:.2f} cm, Tomator at ~ {p_sim:.2f} cm; "
                  f"matching R = {band[0]:.2f}..{band[1]:.2f} cm gives dR = {d:+.2f} cm", flush=True)
            if further_in:
                say("  note: Tomator's peak already lies further in than the measured one and only shifts to the "
                      "left are allowed: not shifted", flush=True)
            elif d <= -args.max_shift + 1e-9:
                say(f"  note: the shift reached --max-shift ({args.max_shift:g} cm)", flush=True)
            Rs = [r + d for r in R]
            fac_shifted = {term["q"]: (fit_factor(Rs, qd[term["q"]], term["MR"], term["MV"], region)
                                       if term["q"] in scaled else 1.0) for term in terms if term["q"] in shifted}
        elif shifted:
            d, fac_shifted = best_shift(R, [(term["q"], qd[term["q"]], term["MR"], term["MV"], term["q"] in scaled)
                                            for term in terms if term["q"] in shifted],
                                        region, args.max_shift, args.shift_step)
        else:
            d, fac_shifted = 0.0, {}
        for term in terms:
            q = term["q"]
            sh[q] = man_off.get(q, d if q in shifted else 0.0)
            Rq[q] = [r + sh[q] for r in R]
            if q in man_fac:
                fac[q] = man_fac[q]
            elif q in shifted and q not in man_off:
                fac[q] = fac_shifted[q]
            else:                                           # fitted at the final offset (or 1)
                fac[q] = fit_factor(Rq[q], qd[q], term["MR"], term["MV"], region) if q in scaled else 1.0
            if peak_scaling and q == args.peak_of and q not in man_fac:   # factor from the band around the peak
                fac[q] = fit_factor(Rq[q], qd[q], term["MR"], term["MV"], band)
                say(f"{name}: {q} factor {fac[q]:.3g} from R = {band[0]:.2f}..{band[1]:.2f} cm around the measured "
                      "peak", flush=True)
            qs[q] = [fac[q] * v for v in qd[q]]
        return (t, Rq, qs), fac, sh

    def score(adapted):
        """Mean over the quantities of the squared RMS relative error (%) in the window."""
        (t, Rq, qs), _, _ = adapted
        total = 0.0
        for term in terms:
            rms_e, _ = stats(errors(Rq[term["q"]], qs[term["q"]], term["MR"], term["MV"], rng), window)
            if not math.isfinite(rms_e):
                return float("inf")
            total += rms_e * rms_e
        return total / len(terms)

    for k, (name, sl, first) in enumerate(runs):
        if args.best_time:
            t_lo, t_hi = args.time_range if args.time_range else (-math.inf, math.inf)
            cands = [x for x in all_slices[name] if t_lo <= x[0] <= t_hi]
            if not cands:
                sys.exit(f"{name}: no saved times in --time-range {t_lo:g}..{t_hi:g} s")
            ranked = sorted(((score(adapt(name, x, verbose=False)), x) for x in cands), key=lambda p: p[0])
            print(f"{name}: best match over {len(cands)} saved times (mean squared RMS error over "
                  f"{', '.join(quantities)}):", flush=True)
            for sc, x in ranked[:5]:
                print(f"    t = {x[0]:.4g} s   RMS {math.sqrt(sc):.1f} %", flush=True)
            sl = ranked[0][1]
        adapted, fac, sh = adapt(name, sl)
        runs[k] = (name, adapted, first, fac, sh)

    def adjust(q, fac, sh):
        """Legend text for the applied factor / shift."""
        parts = ([f"x {fac[q]:.3g}"] if q in has_fac else []) + ([f"dR {sh[q]:+.2f} cm"] if q in has_sh else [])
        return f" ({', '.join(parts)})" if parts else ""

    # ---- table
    where = f"R = {window[0]:g}..{window[1]:g} cm" if window else f"R = {rng[0]:g}..{rng[1]:g} cm"
    print(f"relative error (simulated - measured) / measured, {where}"
          + (f"; scaled to fit: {', '.join(q for q in quantities if q in scaled and q not in man_fac)}"
             if scaled - set(man_fac) else "")
          + (f"; shifted to the left together: {', '.join(q for q in quantities if q in shifted and q not in man_off)}"
             if shifted - set(man_off) else "")
          + (f"; set by hand: {', '.join([f'factor {x}' for x in args.factor] + [f'offset {x} cm' for x in args.offset])}"
             if man_fac or man_off else ""))
    print(f"  {'file':<36} {'t [s]':>10}" + "".join(f" {'RMS ' + q:>10} {'mean ' + q:>10}"
                                                  + (f" {'factor ' + q:>10}" if q in has_fac else "")
                                                  + (f" {'dR ' + q + ' cm':>11}" if q in has_sh else "")
                                                  for q in quantities))
    ref = args.limiter if args.limiter is not None else args.rant
    for name, (t, Rq, qd), _, fac, sh in runs:
        line = f"  {name[:36]:<36} {t:10.4g}"
        for term in terms:
            q = term["q"]
            rms_e, mean_e = stats(errors(Rq[q], qd[q], term["MR"], term["MV"], rng), window)
            line += (f" {rms_e:9.1f}% {mean_e:9.1f}%" + (f" {fac[q]:10.3g}" if q in has_fac else "")
                     + (f" {sh[q]:+11.2f}" if q in has_sh else ""))
        print(line)
    if has_sh and ref is not None:
        for name, _, _, _, sh in runs:
            for q in quantities:
                if q in has_sh:
                    print(f"  shift to limiter ({q}): {ref:g} {sh[q]:+.2f} = {ref + sh[q]:.2f} cm"
                          + (f"  ({name})" if len(runs) > 1 else ""))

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
        for k, (name, (t, Rq, qd), (t0, R0, qd0), fac, sh) in enumerate(runs):
            c = colors[k % len(colors)]
            R = Rq[q]
            idx = [i for i, r in enumerate(R) if rng[0] <= r <= rng[1]]
            tag = name if len(runs) > 1 else "Tomator"
            top.plot([R[i] for i in idx], [qd[q][i] for i in idx], "-", color=c, lw=2, label=f"{tag}, t = {t:.3g} s" + adjust(q, fac, sh))
            if args.start:
                idx0 = [i for i, r in enumerate(R0) if rng[0] <= r <= rng[1]]
                top.plot([R0[i] for i in idx0], [qd0[q][i] for i in idx0], "--", color=c, lw=1,
                         label=f"{tag}, t = {t0:.3g} s (start" + (", as saved)" if q in has_fac | has_sh else ")"))
            err = errors(R, qd[q], term["MR"], term["MV"], rng)
            rms_e, mean_e = stats(err, window)
            bot.plot([r for r, _ in err], [e for _, e in err], "o-", color=c, ms=3, lw=1.2,
                     label=f"{'in window: ' if window else ''}RMS {rms_e:.1f} %, mean {mean_e:+.1f} %")
            ref = args.limiter if args.limiter is not None else args.rant
            if q in has_sh and ref is not None:
                x = ref + sh[q]
                top.axvline(x, color=c, ls="--", lw=1.3, label=f"shift to limiter (R = {x:.2f} cm)")
                bot.axvline(x, color=c, ls="--", lw=1.3)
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
        fitted = " and ".join(w for w, on in (("scaled", q in has_fac), ("shifted", q in has_sh)) if on)
        top.set_title(f"{sym}: Tomator vs measurement" + (f" (Tomator {fitted})" if fitted else ""))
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
