#!/usr/bin/env python3
"""
Transient / steady-state checker for Tomator results files.

For every saved time slice it measures how fast a profile is still changing, optionally
inside a radial window (e.g. in front of the antenna), and how far it is from a target
profile. Use it to tune the transport coefficients (Dfix, Vfix):

  * Run to steady state: the run counts as steady once the rate of change stays below
    --max-rate (1/s) for --consecutive saves; then compare the profile with the target.
    The rate does not depend on how often you save (dtsave), the change per save does.
  * Faster, start from the target profile (restart file, "bfinput": true): the change
    rate in the first saves then measures how far the target is from being a steady state
    for those D and V. Short runs are enough to rank (D, V) pairs; the pair whose target
    profile changes the least is the closest match.

Pass several results files (e.g. a scan over Dfix/Vfix) to get one summary line each.

Several quantities at once (--fit): each gets its own target column, unit scale and weight,
and the rate and mismatch are combined as a weighted RMS,
  combined = sqrt( sum_i w_i m_i^2 / sum_i w_i ),
so the ranking finds the (D, V) that matches e.g. density and temperature together.

Metrics per slice k (inside the window, values below --floor x max|q| are floored):
  rate      RMS of (q_k - q_k-1) / (|q_k| dt)           [1/s]; tau = 1/rate is the
            time scale on which the profile is still changing
  dq        RMS relative change since the previous save   (= rate x dt)
  mismatch  RMS of (q_k - target) / |target|              (only with --target)

Quantities: any column of the results file (ne, nHi, nH, ...), or a temperature
T<species> = E<species> / (1.5 n<species>), e.g. Te, THi, or n<species>*sqrt(T<species>),
e.g. "ne*sqrt(Te)". Langmuir probes usually get ne from the ion saturation current and Te
(ne ~ I / sqrt(Te)), so an error in Te also enters ne; ne*sqrt(Te) follows the measured
current and is free of it. The matching target column is written the same way, "N*sqrt(T)".

--skip R1 R2 leaves a range inside the window out of the rate and the mismatch, e.g. where the
measurement is not trusted; more ranges: --skip R1 R2 R3 R4. Measured points inside it are not
used at all, so the mismatch also leaves out the gap up to the nearest measured point outside it.

Examples:
  python tools/transient_check.py Res_20261207_101500.csv --window 95 104
  python tools/transient_check.py run_*.csv --target measured_ne.csv --window 95 104 --plot check.png
  # measured "POS,T,N" profile (POS in mm from the centre, positive towards the HFS; N in m^-3):
  python tools/transient_check.py run_*.csv --window 95 104 --target 11.44Mhz.csv \
      --target-cols POS N --target-r-offset 78 --target-r-scale -0.1 --target-scale 1e-6
  # density and temperature together, equal weights (quantity:column:scale:weight):
  python tools/transient_check.py run_*.csv --window 95 104 --target 11.44Mhz.csv \
      --target-r-col POS --target-r-offset 78 --target-r-scale -0.1 --fit ne:N:1e-6:1 Te:T:1:1
  # probe current and temperature, without 95..97.5 cm (quote the specs, they contain * and brackets):
  python tools/transient_check.py run_*.csv --window 85 98.5 --skip 95 97.5 --target 11.44Mhz.csv \
      --target-r-col POS --target-r-offset 78 --target-r-scale -0.1 \
      --fit "ne*sqrt(Te):N*sqrt(T):1e-6:1" Te:T:1:1

Target file: columns of R and value, comma- or whitespace-separated, an optional header
line. By default R is column 0 and the value column 1; pick others by index or header name
with --target-cols, e.g. --target-cols R n for a measured "R,T,n" profile. Use
--target-r-scale 100 if R is in m, and --target-scale to convert units (Tomator densities
are in cm^-3, temperatures in eV; 1e-6 converts m^-3 to cm^-3).

Only the Python standard library is needed; --plot also needs matplotlib.
"""
import argparse
import bisect
import csv
import json
import math
import os
import re
import sys


# ----------------------------------------------------------------------------
# Reading
# ----------------------------------------------------------------------------
def split_product(spec):
    """("A", "B") for "A*sqrt(B)", else None."""
    m = re.fullmatch(r"\s*([^*()]+?)\s*\*\s*sqrt\(\s*([^*()]+?)\s*\)\s*", spec)
    return m.groups() if m else None


def read_results(path, quantities):
    """Return a sorted list of (t, R[], {quantity: q[]}) from a Tomator results file."""
    with open(path, newline="") as f:
        reader = csv.reader(f)
        header = [h.strip() for h in next(reader)]
        col = {name: i for i, name in enumerate(header)}

        def need(name):
            if name not in col:
                sys.exit(f"{path}: no column '{name}' (have: {', '.join(header)})")
            return col[name]

        it, ir = need("tmain"), need("RadialPositions")
        cols = []                                       # (column, energy column or None, times sqrt(T)?) per quantity
        for quantity in quantities:
            prod = split_product(quantity)
            if prod:
                n, T = prod
                if not (n[:1] == "n" and T == "T" + n[1:] and n in col and "E" + n[1:] in col):
                    sys.exit(f"{path}: quantity '{quantity}': use n<species>*sqrt(T<species>), e.g. ne*sqrt(Te)")
                cols.append((col[n], col["E" + n[1:]], True))
            elif quantity in col:
                cols.append((col[quantity], None, False))
            elif quantity.startswith("T") and ("E" + quantity[1:]) in col and ("n" + quantity[1:]) in col:
                cols.append((col["n" + quantity[1:]], col["E" + quantity[1:]], False))   # T = E / (1.5 n)
            else:
                sys.exit(f"{path}: unknown quantity '{quantity}'")

        slices = {}
        for row in reader:
            if len(row) < len(header) - 1:
                continue
            try:
                t = float(row[it]); r = float(row[ir])
                vals = []
                for iq, iE, times_sqrt in cols:
                    v = float(row[iq])
                    if iE is not None:
                        T = float(row[iE]) / (1.5 * v) if v != 0 else float("nan")
                        v = v * math.sqrt(max(T, 0.0)) if times_sqrt else T
                    vals.append(v)
            except ValueError:
                continue
            slices.setdefault(t, []).append((r, vals))   # a repeated time (restart) is merged below

    out = []
    for t in sorted(slices):
        pts = slices[t]
        # keep the last block if a time was written twice (restarts append to the same file)
        n_unique = len({r for r, _ in pts})
        pts = pts[-n_unique:]
        pts.sort(key=lambda p: p[0])
        out.append((t, [p[0] for p in pts],
                    {q: [p[1][j] for p in pts] for j, q in enumerate(quantities)}))
    if len(out) < 2:
        sys.exit(f"{path}: need at least two saved time slices, found {len(out)}")
    return out


def read_target(path, r_scale, v_scale, r_col="0", v_col="1", r_offset=0.0):
    """
    Target profile from a text/CSV file. r_col / v_col select the R and value columns by
    0-based index or by header name (e.g. "R" and "n" in a measured R,T,n profile);
    v_col may also be "A*sqrt(B)" with two columns (T in eV).
    R (cm) = r_offset + r_scale * (value in the R column).
    """
    pts = []
    header = None

    def index(spec):
        if spec.lstrip("-").isdigit():
            return int(spec)
        if header is None or spec not in header:
            sys.exit(f"{path}: no column '{spec}' (header: {header})")
        return header.index(spec)

    with open(path) as f:
        for line in f:
            parts = line.replace(",", " ").split()
            if len(parts) < 2:
                continue
            try:
                vals = [float(x) for x in parts]
            except ValueError:
                if header is None and not pts:
                    header = parts                      # first non-numeric line: header
                continue                                # header or comment line
            prod = split_product(v_col)
            ir, iv = index(r_col), [index(c) for c in (prod or (v_col,))]
            if max(ir, *iv) >= len(vals):
                continue
            v = vals[iv[0]] * (math.sqrt(max(vals[iv[1]], 0.0)) if prod else 1.0)
            pts.append((r_offset + vals[ir] * r_scale, v * v_scale))
    if len(pts) < 2:
        sys.exit(f"{path}: need at least two (R, value) points")
    pts.sort()
    return [p[0] for p in pts], [p[1] for p in pts]


def interp(x, xs, ys):
    """Linear interpolation (clamped at the ends)."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    j = bisect.bisect_right(xs, x)
    x0, x1, y0, y1 = xs[j - 1], xs[j], ys[j - 1], ys[j]
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


# ----------------------------------------------------------------------------
# Metrics
# ----------------------------------------------------------------------------
def rms(values):
    values = [v for v in values if math.isfinite(v)]
    return math.sqrt(sum(v * v for v in values) / len(values)) if values else float("nan")


def skipped(r, skip):
    return any(lo <= r <= hi for lo, hi in skip)


def uses_skipped(r, xs, skip):
    """True if interpolating the target at r would use a target point inside a skipped range."""
    j = bisect.bisect_left(xs, r)
    if j < len(xs) and xs[j] == r:
        near = xs[j:j + 1]
    else:
        near = xs[max(0, j - 1):j + 1]
    return any(skipped(x, skip) for x in near)


def analyse(slices, window, floor_frac, target, skip=()):
    rows = []
    prev = None
    for t, R, q in slices:
        idx = [i for i, r in enumerate(R) if window[0] <= r <= window[1] and not skipped(r, skip)]
        if not idx:
            sys.exit(f"no grid points inside the window {window[0]}..{window[1]} cm"
                     + (" outside the skipped ranges" if skip else ""))
        qmax = max(abs(q[i]) for i in idx if math.isfinite(q[i]))
        floor = floor_frac * qmax if qmax > 0 else 1.0
        row = dict(t=t, rate=float("nan"), dq=float("nan"), mismatch=float("nan"))
        if prev is not None:
            tp, Rp, qp = prev
            dt = t - tp
            if len(Rp) != len(R):
                sys.exit(f"grid changed between t = {tp} and t = {t}")
            rel = [(q[i] - qp[i]) / max(abs(q[i]), floor) for i in idx]
            row["dq"] = rms(rel)
            row["rate"] = row["dq"] / dt if dt > 0 else float("nan")
        if target is not None:
            TR, TV = target
            tmax = max(abs(v) for v in TV)
            mis = []
            for i in idx:
                if skip and uses_skipped(R[i], TR, skip):
                    continue                            # between a trusted and a skipped measured point
                tv = interp(R[i], TR, TV)
                mis.append((q[i] - tv) / max(abs(tv), floor_frac * tmax))
            row["mismatch"] = rms(mis)
        rows.append(row)
        prev = (t, R, q)
    return rows


def combine(term_rows, weights):
    """Weighted RMS of rate, dq and mismatch over the terms, slice by slice."""
    wsum = sum(weights)
    out = []
    for k in range(len(term_rows[0])):
        row = dict(t=term_rows[0][k]["t"])
        for key in ("rate", "dq", "mismatch"):
            vals = [r[k][key] for r in term_rows]
            row[key] = (math.sqrt(sum(w * v * v for w, v in zip(weights, vals)) / wsum)
                        if all(math.isfinite(v) for v in vals) else float("nan"))
        out.append(row)
    return out


def steady_time(rows, max_rate, consecutive):
    """First time from which rate < max_rate for `consecutive` saves in a row (None if never)."""
    run = 0
    for k, row in enumerate(rows[1:], start=1):
        run = run + 1 if (math.isfinite(row["rate"]) and row["rate"] < max_rate) else 0
        if run >= consecutive:
            return rows[k - consecutive + 1]["t"]
    return None


def fmt(x, spec=".3e"):
    return "-" if x is None or not math.isfinite(x) else format(x, spec)


# ----------------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------------
def print_table(rows, every):
    has_target = any(math.isfinite(r["mismatch"]) for r in rows)
    print(f"  {'t [s]':>11} {'rate [1/s]':>11} {'tau [s]':>11} {'dq/save':>10}" + (f" {'mismatch':>10}" if has_target else ""))
    shown = list(range(1, len(rows), every))
    if shown[-1] != len(rows) - 1:
        shown.append(len(rows) - 1)
    for k in ([0] if has_target else []) + shown:
        r = rows[k]
        tau = 1 / r["rate"] if math.isfinite(r["rate"]) and r["rate"] > 0 else float("nan")
        print(f"  {r['t']:11.4e} {fmt(r['rate']):>11} {fmt(tau):>11} {fmt(r['dq']):>10}"
              + (f" {fmt(r['mismatch']):>10}" if has_target else ""))


def display_names(paths):
    """File names for the tables; the parent folder is added when names repeat (scan/D*/restart.csv)."""
    base = [os.path.basename(p) for p in paths]
    if len(set(base)) == len(base):
        return dict(zip(paths, base))
    return {p: os.path.join(os.path.basename(os.path.dirname(os.path.abspath(p))), os.path.basename(p)) for p in paths}


def summary(path, rows, max_rate, consecutive, term_rows=None, labels=None):
    valid = [r for r in rows[1:] if math.isfinite(r["rate"])]
    best = min(valid, key=lambda r: r["rate"]) if valid else None
    first = rows[1]
    last = rows[-1]
    ts = steady_time(rows, max_rate, consecutive)
    out = dict(file=os.path.basename(path), path=os.path.abspath(path), t_end=last["t"], rate_first=first["rate"],
               rate_end=last["rate"], rate_mean=(sum(r["rate"] for r in valid) / len(valid)) if valid else float("nan"), rate_min=best["rate"] if best else float("nan"),
               t_rate_min=best["t"] if best else float("nan"), t_steady=ts,
               mismatch_start=rows[0]["mismatch"], mismatch_end=last["mismatch"])
    if term_rows:
        out["terms_end"] = {lab: tr[-1]["mismatch"] for lab, tr in zip(labels, term_rows)}
    return out


def plot(results, terms, window, path_png, skip=()):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available: no plot written", file=sys.stderr)
        return
    has_target = any(term["target"] is not None for term in terms)
    nprof = len(terms)
    ncol = (2 if has_target else 1) + nprof
    fig, ax = plt.subplots(1, ncol, figsize=(5 * ncol, 4))
    combined = " (weighted)" if len(terms) > 1 else ""
    names = display_names([r[0] for r in results])
    for path, slices, rows in results:
        name = names[path]
        ax[0].semilogy([r["t"] for r in rows[1:]], [r["rate"] for r in rows[1:]], label=name)
        if has_target:
            ax[1].plot([r["t"] for r in rows], [r["mismatch"] for r in rows], label=name)
        t, R, qd = slices[-1]
        idx = [i for i, r in enumerate(R) if window[0] <= r <= window[1]]
        for j, term in enumerate(terms):
            a = ax[ncol - nprof + j]
            a.plot([R[i] for i in idx], [qd[term["quantity"]][i] for i in idx], label=f"{name}, t = {t:.3g} s")
    ax[0].set_xlabel("t (s)"); ax[0].set_ylabel("rate of change (1/s)"); ax[0].set_title("how fast the profile changes" + combined)
    if has_target:
        ax[1].set_xlabel("t (s)"); ax[1].set_ylabel("RMS relative mismatch"); ax[1].set_title("distance to target" + combined)
    for j, term in enumerate(terms):
        a = ax[ncol - nprof + j]
        if term["target"] is not None:
            TR, TV = term["target"]
            sel = [i for i, r in enumerate(TR) if window[0] <= r <= window[1]] or range(len(TR))
            a.plot([TR[i] for i in sel], [TV[i] for i in sel], "k--", lw=2, label="target")
        for lo, hi in skip:
            a.axvspan(max(lo, window[0]), min(hi, window[1]), color="0.85", label="not compared")
        a.set_xlabel("R (cm)"); a.set_ylabel(term["quantity"]); a.set_title(f"last saved {term['quantity']}")
    for a in ax:
        a.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path_png, dpi=120)
    print(f"plot written to {path_png}")


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="+", help="Tomator results file(s)")
    ap.add_argument("--quantity", default="ne", help="column (ne, nHi, ...) or temperature (Te, THi, ...)")
    ap.add_argument("--window", nargs=2, type=float, metavar=("RMIN", "RMAX"), help="radial window in cm (default: whole grid)")
    ap.add_argument("--skip", nargs="+", type=float, default=[], metavar="R",
                    help="range(s) in cm to leave out of the comparison, in pairs: RMIN RMAX [RMIN RMAX ...]")
    ap.add_argument("--target", help="target profile: R (cm) and value per line")
    ap.add_argument("--target-cols", nargs=2, default=None, metavar=("RCOL", "VCOL"),
                    help="R and value columns of the target file, by 0-based index or header name (default 0 1)")
    ap.add_argument("--target-r-col", default=None, help="R column of the target file for --fit (default: 0)")
    ap.add_argument("--fit", nargs="+", metavar="Q:COL[:SCALE[:WEIGHT]]",
                    help="several quantities at once, e.g. ne:N:1e-6:1 Te:T:1:1 (quantity : target column : unit "
                         "scale : weight); rate and mismatch are combined as a weighted RMS")
    ap.add_argument("--target-r-scale", type=float, default=1.0, help="multiply target R by this (100 if R is in m)")
    ap.add_argument("--target-r-offset", type=float, default=0.0,
                    help="add this (cm) to target R: R = offset + scale * column, e.g. offset 78, scale -0.1 for a "
                         "position in mm from the centre, positive towards the HFS")
    ap.add_argument("--target-scale", type=float, default=1.0, help="multiply target values by this (e.g. 1e-6 for m^-3 -> cm^-3)")
    ap.add_argument("--max-rate", type=float, default=10.0,
                    help="steady when the rate of change is below this (1/s; default 10 = less than 1%% per ms)")
    ap.add_argument("--consecutive", type=int, default=3, help="... for this many saves in a row")
    ap.add_argument("--floor", type=float, default=1e-3, help="relative floor (x max) for near-zero values")
    ap.add_argument("--every", type=int, default=1, help="print every N-th slice in the table")
    ap.add_argument("--summary-only", action="store_true", help="only the summary lines")
    ap.add_argument("--plot", help="write a PNG with rate, mismatch and profiles")
    ap.add_argument("--json", help="also write the summary lines to this JSON file (used by tools/dv_scan.py)")
    args = ap.parse_args()

    if len(args.skip) % 2 or any(lo >= hi for lo, hi in zip(args.skip[::2], args.skip[1::2])):
        sys.exit("--skip: give pairs RMIN RMAX with RMIN < RMAX")
    skip = list(zip(args.skip[::2], args.skip[1::2]))

    # terms: (quantity, target, weight)
    terms = []
    if args.fit:
        if not args.target:
            sys.exit("--fit needs --target")
        rcol = args.target_r_col or (args.target_cols[0] if args.target_cols else "0")
        for spec in args.fit:
            parts = spec.split(":")
            if len(parts) < 2 or len(parts) > 4:
                sys.exit(f"--fit {spec}: use QUANTITY:COLUMN[:SCALE[:WEIGHT]]")
            scale = float(parts[2]) if len(parts) > 2 and parts[2] else 1.0
            weight = float(parts[3]) if len(parts) > 3 and parts[3] else 1.0
            if weight <= 0:
                sys.exit(f"--fit {spec}: weight must be positive")
            terms.append(dict(quantity=parts[0], weight=weight, label=f"{parts[0]} (w={weight:g})",
                              target=read_target(args.target, args.target_r_scale, scale, rcol, parts[1],
                                                 r_offset=args.target_r_offset)))
    else:
        tcols = args.target_cols or ["0", "1"]
        target = (read_target(args.target, args.target_r_scale, args.target_scale, *tcols,
                              r_offset=args.target_r_offset) if args.target else None)
        terms.append(dict(quantity=args.quantity, weight=1.0, label=args.quantity, target=target))
    target = terms[0]["target"] if len(terms) == 1 else None
    quantities = [term["quantity"] for term in terms]
    weights = [term["weight"] for term in terms]
    labels = [term["label"] for term in terms]
    what = " + ".join(labels) if len(terms) > 1 else quantities[0]

    results, summaries = [], []
    names = display_names(args.results)
    for path in args.results:
        slices = read_results(path, quantities)
        window = args.window or (slices[0][1][0], slices[0][1][-1])
        term_rows = [analyse([(t, R, qd[term["quantity"]]) for t, R, qd in slices], window, args.floor, term["target"], skip)
                     for term in terms]
        rows = term_rows[0] if len(terms) == 1 else combine(term_rows, weights)
        results.append((path, slices, rows))
        s = summary(path, rows, args.max_rate, args.consecutive,
                    term_rows if len(terms) > 1 else None, labels)
        s["file"] = names[path]
        summaries.append(s)
        if not args.summary_only:
            print(f"\n{path}: {what}, R = {window[0]:g}..{window[1]:g} cm, {len(slices)} slices"
                  + (" (weighted RMS over the quantities)" if len(terms) > 1 else ""))
            print_table(rows, max(1, args.every))
            st = s["t_steady"]
            print(f"  -> steady (rate < {args.max_rate:g} /s for {args.consecutive} saves) from t = {fmt(st)} s" if st is not None
                  else f"  -> not steady yet (rate < {args.max_rate:g} /s for {args.consecutive} saves never reached; "
                       f"last tau = {fmt(1 / rows[-1]['rate'] if rows[-1]['rate'] > 0 else float('nan'))} s)")

    print(f"\nSummary ({what}{', window ' + str(args.window[0]) + '..' + str(args.window[1]) + ' cm' if args.window else ''}"
          + "".join(f", without {lo:g}..{hi:g} cm" for lo, hi in skip) + "):")
    has_target = any(term["target"] is not None for term in terms)
    multi = len(terms) > 1
    print(f"  {'file':<32} {'t_end':>10} {'rate start':>11} {'rate end':>11} {'t_steady':>10}"
          + (f" {'mism start':>10} {'mism end':>10}" if has_target else "")
          + "".join(f" {('end ' + q)[:10]:>10}" for q in quantities if multi))
    for s in summaries:
        print(f"  {s['file'][:32]:<32} {fmt(s['t_end'], '.3g'):>10} {fmt(s['rate_first']):>11} {fmt(s['rate_end']):>11} "
              f"{fmt(s['t_steady'], '.3g'):>10}" + (f" {fmt(s['mismatch_start']):>10} {fmt(s['mismatch_end']):>10}" if has_target else "")
              + "".join(f" {fmt(s['terms_end'][lab]):>10}" for lab in labels if multi))
    if multi:
        print("  (rate and mism: weighted RMS over " + ", ".join(labels) + "; end <q>: mismatch of each quantity at the end)")
    if len(summaries) > 1:
        best_start = min(summaries, key=lambda s: s["rate_first"] if math.isfinite(s["rate_first"]) else float("inf"))
        print(f"  slowest initial change (closest to steady at the start): {best_start['file']}")
        if has_target:
            best_end = min(summaries, key=lambda s: s["mismatch_end"] if math.isfinite(s["mismatch_end"]) else float("inf"))
            print(f"  closest to the target at the end: {best_end['file']}")
    if args.json:
        clean = [{k: (v if not isinstance(v, float) or math.isfinite(v) else None) for k, v in s.items()}
                 for s in summaries]
        with open(args.json, "w") as f:
            json.dump(clean, f, indent=1)
    if args.plot:
        plot(results, terms, args.window or (results[0][1][0][1][0], results[0][1][0][1][-1]), args.plot, skip)


if __name__ == "__main__":
    main()
