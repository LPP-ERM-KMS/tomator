#!/usr/bin/env python3
"""
Scan the transport coefficients (Dfix, Vfix) starting every run from the same profile, and
let the script suggest (and optionally run) the next (D, V) pairs.

For each (D, V) pair this makes <outdir>/D<D>_V<V>/ with
  restart.csv    a copy of the restart file (Tomator appends its output to the file it
                 started from, so every run needs its own copy)
  in.json        the base input with bfinput = true, input_file_path = that copy,
                 Dfix/Vfix (bDfix/bVfix switched on), and the short tmainend / dtsave
  log.txt        Tomator's output
  scan_info.json written when the run has finished: D, V and the settings it ran with
runs Tomator in that folder, and then runs tools/transient_check.py on every finished run in
<outdir> that used the same settings (base input, restart file, tmainend, dtsave, --set).
Finished runs are never repeated: rerun with other pairs and the old ones are reused.

Comparison window: only the profile IN FRONT of the antenna (plasma side, R <= Rant) is
compared. The upper end of --window in --check is cut at general_ic.Rant from the base input;
without --window the window is R - a .. Rant. --skip R1 R2 in --check leaves out a range inside it.
Runs do not depend on --check: after changing --window, --skip or --fit the finished runs are
reused and only ranked again.

Objective (--objective), smaller is better:
  mismatch_end  distance to the target at the end of the run (default). For long enough
                runs this becomes the steady-state mismatch, which is what is wanted.
  rate_mean     average rate of change over the run
  rate_start    rate of change in the first save (fast, but sensitive to the first
                microseconds, e.g. species in the restart file not yet in balance)

Suggestions, in log10(D), log10(V), around the best pair so far (a pattern search):
  * the 8 neighbours of the best pair at the current step (so a valley along V ~ D is
    followed); steps outside the sampled range come first;
  * with 6 or more finished runs, a quadratic fit of log(objective) gives a predicted
    minimum, which is tried first (kept within two steps of the best pair);
  * the step starts at the spacing of the first grid and is halved after a round that
    found no better pair; it is kept in <outdir>/search_state.json.
The search has converged when the step in D and V is below --tol (relative, default 10%).

Build the restart file with tools/make_restart.py first. TOMATORSOURCE must be set.

Examples:
  # first grid, then 3 more rounds of 4 suggested pairs each
  python tools/dv_scan.py --base examples/InputFiles/TOMASIC.json --restart restart_11.44MHz.csv \\
      --D 2500 5000 10000 --V 250 500 1000 --tmainend 1e-5 --dtsave 1e-6 --jobs 4 \\
      --rounds 4 --suggest 4 \\
      --check "--window 90 100 --target 11.44Mhz.csv --target-r-col POS --target-r-offset 78 \\
               --target-r-scale -0.1 --fit ne:N:1e-6:1 Te:T:1:1"
  # only look at what is in scan/ and print the next suggested pairs (runs nothing)
  python tools/dv_scan.py ...same options... --suggest-only
  # run specific pairs
  python tools/dv_scan.py ...same options... --points 3000,1500 4000,2000

Only the Python standard library is needed.
"""
import argparse
import glob
import hashlib
import json
import math
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SAME = 0.004          # two values closer than this in log10 (~1 %) are the same point


def label(x):
    return f"{x:.4g}"


def nice(x):
    """Round to 3 significant digits (folder names stay readable)."""
    return float(f"{x:.3g}")


def sha1(path):
    h = hashlib.sha1()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------
# Comparison window: only in front of the antenna
# ----------------------------------------------------------------------------
def find_key(cfg, key):
    for group in cfg.values():
        if isinstance(group, dict) and key in group:
            return group[key]
    return None


def fix_window(check_args, cfg):
    """Cut the --window of the checker at Rant (or add one: R - a .. Rant)."""
    rant = find_key(cfg, "Rant")
    if rant is None:
        print("note: no Rant in the base input, the comparison window is left as given", flush=True)
        return check_args
    rant = float(rant)
    args = list(check_args)
    if "--window" in args:
        i = args.index("--window")
        rmin, rmax = float(args[i + 1]), float(args[i + 2])
        if rmin >= rant:
            sys.exit(f"--window {rmin:g} {rmax:g} lies behind the antenna (Rant = {rant:g} cm): "
                     "only the plasma in front of it (R < Rant) is compared")
        if rmax > rant:
            print(f"note: comparison window {rmin:g}..{rmax:g} cm goes behind the antenna (Rant = {rant:g} cm); "
                  f"using {rmin:g}..{rant:g} cm", flush=True)
            rmax = rant
        args[i + 1:i + 3] = [f"{rmin:g}", f"{rmax:g}"]
    else:
        R, a = find_key(cfg, "R"), find_key(cfg, "a")
        rmin = float(R) - float(a) if R is not None and a is not None else 0.0
        args += ["--window", f"{rmin:g}", f"{rant:g}"]
        print(f"note: no --window given, comparing in front of the antenna: {rmin:g}..{rant:g} cm", flush=True)
    return args


# ----------------------------------------------------------------------------
# Runs
# ----------------------------------------------------------------------------
def apply_set(cfg, items):
    for item in items:
        key, _, value = item.partition("=")
        group, _, name = key.partition(".")
        if not name:
            sys.exit(f"--set {item}: use GROUP.KEY=VALUE")
        try:
            value = json.loads(value)
        except json.JSONDecodeError:
            pass
        cfg.setdefault(group, {})[name] = value


def make_cfg(base, args, D, V, restart):
    cfg = json.loads(json.dumps(base))
    cfg.setdefault("input_file", {})["bfinput"] = True
    cfg["file_input"] = {"input_file_path": restart}
    cfg.setdefault("diffusion", {}).update(bDfix=True, Dfix=D)
    cfg.setdefault("convection", {}).update(bVfix=True, Vfix=V)
    cfg.setdefault("time_step", {})["tmainend"] = args.tmainend
    cfg.setdefault("output_parameters", {})["dtsave"] = args.dtsave
    apply_set(cfg, args.set)
    return cfg


def prepare(D, V, base, args):
    folder = os.path.abspath(os.path.join(args.outdir, f"D{label(D)}_V{label(V)}"))
    os.makedirs(folder, exist_ok=True)
    marker = os.path.join(folder, "scan_info.json")
    if os.path.exists(marker):
        os.remove(marker)                                # about to be overwritten: no longer "finished"
    restart = os.path.join(folder, "restart.csv")
    shutil.copyfile(args.restart, restart)              # fresh copy: earlier output is discarded
    cfg = make_cfg(base, args, D, V, restart)
    with open(os.path.join(folder, "in.json"), "w") as f:
        json.dump(cfg, f, indent=4)                      # one key per line (Tomator's parser needs that)
    return folder


def run_all(todo, base, args, settings, binary):
    cores = os.cpu_count() or 1
    threads = args.threads or max(1, cores // max(1, args.jobs))
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    env.setdefault("TOMATOR_RF_WORKERS", str(threads))
    pending = [(D, V, prepare(D, V, base, args)) for D, V in todo]
    running = []
    t0 = time.time()
    while pending or running:
        while pending and len(running) < max(1, args.jobs):
            D, V, folder = pending.pop(0)
            log = open(os.path.join(folder, "log.txt"), "w")
            p = subprocess.Popen([binary, "in.json"], cwd=folder, stdout=log, stderr=subprocess.STDOUT, env=env)
            running.append((p, log, D, V, folder))
            print(f"  started  D = {label(D)}, V = {label(V)}", flush=True)
        time.sleep(1)
        for item in running[:]:
            p, log, D, V, folder = item
            if p.poll() is None:
                continue
            log.close()
            running.remove(item)
            ok = p.returncode == 0
            with open(os.path.join(folder, "scan_info.json"), "w") as f:
                json.dump(dict(D=D, V=V, ok=ok, settings=settings), f, indent=1)
            status = "ok" if ok else f"FAILED (exit {p.returncode}, see {folder}/log.txt)"
            print(f"  finished D = {label(D)}, V = {label(V)}: {status}  [{time.time() - t0:.0f} s]", flush=True)


def last_time(path):
    """tmain of the last line of a results file (None if unreadable)."""
    try:
        with open(path) as f:
            header = [h.strip() for h in f.readline().split(",")]
            it = header.index("tmain")
            last = None
            for line in f:
                if line.strip():
                    last = line
        return float(last.split(",")[it]) if last else None
    except (OSError, ValueError, IndexError):
        return None


def cfg_diff(a, b, prefix=""):
    """Keys whose values differ between two input dicts (GROUP.KEY: old -> new)."""
    out = []
    for k in sorted(set(a) | set(b)):
        va, vb = a.get(k, "<missing>"), b.get(k, "<missing>")
        if isinstance(va, dict) and isinstance(vb, dict):
            out += cfg_diff(va, vb, f"{prefix}{k}.")
        elif va != vb:
            out.append(f"{prefix}{k}: {va} -> {vb}")
    return out


def adopt_old(outdir, base, args, settings):
    """
    Runs made before scan_info.json existed: take them over when their in.json is exactly what
    this scan would write and their results reach tmainend. (Whether they started from the same
    restart file cannot be checked any more.)
    """
    adopted, skipped = [], []
    for cfg_path in sorted(glob.glob(os.path.join(outdir, "*", "in.json"))):
        folder = os.path.dirname(os.path.abspath(cfg_path))
        if os.path.exists(os.path.join(folder, "scan_info.json")):
            continue
        try:
            with open(cfg_path) as f:
                cfg = json.load(f)
            D, V = float(cfg["diffusion"]["Dfix"]), float(cfg["convection"]["Vfix"])
        except (OSError, json.JSONDecodeError, KeyError, TypeError, ValueError):
            skipped.append((os.path.basename(folder), ["in.json unreadable or without Dfix/Vfix"]))
            continue
        restart = os.path.join(folder, "restart.csv")
        diff = cfg_diff(cfg, make_cfg(base, args, D, V, restart))
        if diff:
            skipped.append((os.path.basename(folder), ["input differs from this command (old -> new):"] + diff))
            continue
        t = last_time(restart)
        if t is None or t < 0.99 * args.tmainend:
            skipped.append((os.path.basename(folder), [f"results end at t = {t} s, before tmainend = {args.tmainend:g} s "
                                                       "(run unfinished or failed, see its log.txt)"]))
            continue
        with open(os.path.join(folder, "scan_info.json"), "w") as f:
            json.dump(dict(D=D, V=V, ok=True, settings=settings, adopted=True), f, indent=1)
        adopted.append(os.path.basename(folder))
    if adopted:
        print(f"note: {len(adopted)} earlier runs with the same input taken over ({', '.join(adopted)}); "
              "make sure they started from the same restart file", flush=True)
    for name, why in skipped[:3]:
        print(f"note: earlier run {name} not taken over: " + "\n      ".join(why[:12]), flush=True)
    if len(skipped) > 3:
        print(f"note: {len(skipped) - 3} more earlier runs not taken over (same kind of reason?)", flush=True)


def finished(outdir, settings):
    """All runs in outdir with these settings: list of dict(D, V, ok, folder)."""
    out = []
    for marker in sorted(glob.glob(os.path.join(outdir, "*", "scan_info.json"))):
        try:
            with open(marker) as f:
                info = json.load(f)
        except (OSError, json.JSONDecodeError):
            continue
        if info.get("settings") == settings:
            out.append(dict(D=float(info["D"]), V=float(info["V"]), ok=bool(info["ok"]),
                            folder=os.path.dirname(os.path.abspath(marker))))
    return out


def is_done(D, V, runs):
    return any(abs(math.log10(D / r["D"])) < SAME and abs(math.log10(V / r["V"])) < SAME for r in runs)


def evaluate(runs, check_args, objective):
    """Run transient_check on the finished runs and store the objective in r['f']."""
    ok = [r for r in runs if r["ok"]]
    if not ok:
        return
    files = [os.path.join(r["folder"], "restart.csv") for r in ok]
    with tempfile.TemporaryDirectory() as tmp:
        js = os.path.join(tmp, "summary.json")
        cmd = [sys.executable, os.path.join(HERE, "transient_check.py"), *files, "--summary-only",
               *check_args, "--json", js]
        print("\n" + " ".join(shlex.quote(c) for c in cmd), flush=True)
        res = subprocess.run(cmd)
        if res.returncode != 0 or not os.path.exists(js):
            sys.exit("transient_check.py failed")
        with open(js) as f:
            summaries = json.load(f)
    by_folder = {os.path.dirname(s["path"]): s for s in summaries}
    for r in ok:
        s = by_folder.get(r["folder"])
        v = s.get(objective) if s else None
        r["f"] = v if v is not None and v > 0 and math.isfinite(v) else None


# ----------------------------------------------------------------------------
# Suggestions
# ----------------------------------------------------------------------------
def solve(A, b):
    """Gaussian elimination with partial pivoting; None if singular."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        if abs(M[p][c]) < 1e-12:
            return None
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c:
                fac = M[r][c] / M[c][c]
                for k in range(c, n + 1):
                    M[r][k] -= fac * M[c][k]
    return [M[i][n] / M[i][i] for i in range(n)]


def quadratic_minimum(pts, best, hx, hy):
    """Fit log f = quadratic in (x, y) to the points nearest the best one; return (x, y, model) or None."""
    if len(pts) < 6:
        return None
    xb, yb = best
    near = sorted(pts, key=lambda p: ((p[0] - xb) / hx) ** 2 + ((p[1] - yb) / hy) ** 2)[:12]

    def basis(x, y):
        u, v = (x - xb) / hx, (y - yb) / hy
        return [1.0, u, v, u * u, u * v, v * v]

    A = [[0.0] * 6 for _ in range(6)]
    b = [0.0] * 6
    for x, y, f in near:
        phi = basis(x, y)
        for i in range(6):
            b[i] += phi[i] * math.log(f)
            for j in range(6):
                A[i][j] += phi[i] * phi[j]
    for i in range(1, 6):
        A[i][i] += 1e-6                                 # tiny ridge against near-singular sets
    c = solve(A, b)
    if c is None:
        return None
    h11, h12, h22 = 2 * c[3], c[4], 2 * c[5]
    det = h11 * h22 - h12 * h12
    if h11 <= 0 or det <= 0:
        return None                                     # no minimum (saddle or maximum)
    u = (-c[1] * h22 + c[2] * h12) / det
    v = (-c[2] * h11 + c[1] * h12) / det
    u, v = max(-2.0, min(2.0, u)), max(-2.0, min(2.0, v))   # trust region: two steps
    model = lambda x, y: math.exp(sum(ci * pi for ci, pi in zip(c, basis(x, y))))
    return xb + u * hx, yb + v * hy, model


def grid_step(values, default):
    """Smallest spacing between the sampled values along one axis (the first grid)."""
    vals = sorted(set(round(v, 4) for v in values))
    gaps = [b - a for a, b in zip(vals, vals[1:]) if b - a > SAME]
    return min(gaps) if gaps else default


def suggest(runs, n, tol, state, default_step=math.log10(2)):
    """
    Pattern search in log10(D), log10(V). The step per axis is kept in `state` (search_state.json):
    it starts at the spacing of the first grid and is halved after a round that found no better
    pair. Returns (suggestions, best run, converged); updates `state`.
    """
    good = [r for r in runs if r.get("f") is not None]
    if not good:
        return [], None, False
    best = min(good, key=lambda r: r["f"])
    pts = [(math.log10(r["D"]), math.log10(r["V"]), r["f"]) for r in good]
    xb, yb = math.log10(best["D"]), math.log10(best["V"])
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    lowx, highx = xb <= min(xs) + SAME, xb >= max(xs) - SAME
    lowy, highy = yb <= min(ys) + SAME, yb >= max(ys) - SAME
    edge = lowx or highx or lowy or highy

    if "hx" not in state:
        state.update(hx=grid_step(xs, default_step), hy=grid_step(ys, default_step))
    elif state.get("pending") and all(is_done(D, V, runs) for D, V in state["pending"]):
        # the previous suggestions have all been run: no better pair found -> smaller steps
        if is_done(best["D"], best["V"], [dict(D=state["best"][0], V=state["best"][1])]) and not edge:
            state["hx"] /= 2
            state["hy"] /= 2
    hx, hy = state["hx"], state["hy"]
    state["best"] = [best["D"], best["V"]]
    if not edge and hx < math.log10(1 + tol) and hy < math.log10(1 + tol):
        state["pending"] = []
        return [], best, True

    cands = []
    fit = quadratic_minimum(pts, (xb, yb), hx, hy)
    if fit:
        cands.append((fit[0], fit[1], "fit minimum"))
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            if dx or dy:
                outward = (dx and (lowx if dx < 0 else highx)) or (dy and (lowy if dy < 0 else highy))
                cands.append((xb + dx * hx, yb + dy * hy, "outwards" if outward else "around the best"))
    out = []
    for x, y, why in cands:
        D, V = nice(10 ** x), nice(10 ** y)
        if is_done(D, V, runs) or is_done(D, V, [dict(D=c[0], V=c[1]) for c in out]):
            continue
        out.append((D, V, why, fit[2](x, y) if fit else None))
    head = out[:1] if out and out[0][2] == "fit minimum" else []
    rest = out[len(head):]
    # outward steps first (the minimum is not enclosed yet), then by predicted value if there is a fit
    rest.sort(key=lambda c: (c[2] != "outwards", c[3] if c[3] is not None else 0.0))
    out = (head + rest)[:n]
    if not out:                                         # all neighbours done already: refine at once
        state["hx"] /= 2
        state["hy"] /= 2
        state["pending"] = []
        return suggest(runs, n, tol, state, default_step)
    state["pending"] = [[D, V] for D, V, _, _ in out]
    return out, best, False


def load_state(outdir, settings, objective, check):
    path = os.path.join(outdir, "search_state.json")
    try:
        with open(path) as f:
            state = json.load(f)
        if state.get("settings") == settings and state.get("objective") == objective \
                and state.get("check") == check:          # another comparison: start the search steps anew
            return state
    except (OSError, json.JSONDecodeError):
        pass
    return dict(settings=settings, objective=objective, check=check)


def save_state(outdir, state):
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "search_state.json"), "w") as f:
        json.dump(state, f, indent=1)


def report(runs, objective, sugg, best, converged, args):
    good = sorted([r for r in runs if r.get("f") is not None], key=lambda r: r["f"])
    print(f"\nRanking by {objective} ({len(good)} finished runs, smaller is better):")
    for r in good[:10]:
        print(f"  D = {label(r['D']):>8}  V = {label(r['V']):>8}  {objective} = {r['f']:.4e}")
    if len(good) > 10:
        print(f"  ... {len(good) - 10} more")
    failed = [r for r in runs if not r["ok"]]
    if failed:
        print("  failed: " + ", ".join(f"D{label(r['D'])}_V{label(r['V'])}" for r in failed))
    if best:
        print(f"best so far: D = {label(best['D'])} cm^2/s, V = {label(best['V'])} cm/s")
    if converged:
        print(f"converged: the step around the best pair is below {args.tol:.0%} in D and V")
    elif sugg:
        print("next suggested pairs:")
        for D, V, why, pred in sugg:
            print(f"  D = {label(D):>8}  V = {label(V):>8}  ({why}" +
                  (f", predicted {pred:.3e})" if pred is not None else ")"))
        print("run them with:  --points " + " ".join(f"{label(D)},{label(V)}" for D, V, _, _ in sugg), flush=True)


# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", required=True, help="base input file (JSON)")
    ap.add_argument("--restart", required=True, help="restart file to start every run from (tools/make_restart.py)")
    ap.add_argument("--D", nargs="+", type=float, default=[], help="Dfix values (cm^2/s), combined with every --V")
    ap.add_argument("--V", nargs="+", type=float, default=[], help="Vfix values (cm/s)")
    ap.add_argument("--points", nargs="+", default=[], metavar="D,V", help="single (D, V) pairs, e.g. 3000,1500")
    ap.add_argument("--tmainend", type=float, required=True, help="end time of each run (s)")
    ap.add_argument("--dtsave", type=float, required=True, help="save interval (s): several saves within tmainend")
    ap.add_argument("--outdir", default="scan", help="folder for the runs (default: scan)")
    ap.add_argument("--binary", default=os.path.join(HERE, "..", "src", "build", "Tomator1D"), help="Tomator executable")
    ap.add_argument("--jobs", type=int, default=1, help="runs at the same time")
    ap.add_argument("--threads", type=int, default=None, help="OpenMP threads per run (default: cores / jobs)")
    ap.add_argument("--set", nargs="*", default=[], metavar="GROUP.KEY=VALUE",
                    help="extra input changes, e.g. general_ic.rf_ic_solver=2D (value parsed as JSON if possible)")
    ap.add_argument("--check", default="", help="options for tools/transient_check.py (quoted)")
    ap.add_argument("--objective", default="mismatch_end", choices=["mismatch_end", "rate_mean", "rate_start"],
                    help="what to minimise (default mismatch_end, which needs --target in --check)")
    ap.add_argument("--rounds", type=int, default=1,
                    help="rounds in total: round 1 runs the given pairs, every later round the suggested ones "
                         "(default 1: only print the suggestions)")
    ap.add_argument("--suggest", type=int, default=4, help="pairs suggested per round (default 4)")
    ap.add_argument("--tol", type=float, default=0.1, help="stop when the spacing in D and V is below this (relative, default 0.1)")
    ap.add_argument("--suggest-only", action="store_true", help="run nothing: analyse the finished runs and print suggestions")
    ap.add_argument("--dry-run", action="store_true", help="only write the folders and inputs of the given pairs")
    args = ap.parse_args()

    with open(args.base) as f:
        base = json.load(f)
    if args.tmainend < 2 * args.dtsave:
        sys.exit("--tmainend should cover at least two saves (tmainend >= 2 dtsave)")
    check_args = fix_window(shlex.split(args.check), base)
    objective = {"rate_start": "rate_first"}.get(args.objective, args.objective)
    if args.objective == "mismatch_end" and "--target" not in check_args:
        sys.exit("--objective mismatch_end needs --target in --check (or use --objective rate_mean)")

    settings = dict(base=sha1(args.base), restart=sha1(args.restart), tmainend=args.tmainend,
                    dtsave=args.dtsave, set=sorted(args.set))
    given = [(D, V) for D in args.D for V in args.V]
    for p in args.points:
        try:
            D, V = (float(x) for x in p.split(","))
        except ValueError:
            sys.exit(f"--points {p}: use D,V")
        given.append((D, V))

    adopt_old(args.outdir, base, args, settings)
    runs = finished(args.outdir, settings)
    if not runs and not given:
        sys.exit(f"nothing to do: no finished runs with these settings in {os.path.abspath(args.outdir)} "
                 "and no --D/--V or --points given (see the notes above for earlier runs that were skipped)")
    if args.suggest_only:
        evaluate(runs, check_args, objective)
        state = load_state(args.outdir, settings, args.objective, check_args)
        report(runs, args.objective, *suggest(runs, args.suggest, args.tol, state), args)
        save_state(args.outdir, state)
        return
    if args.dry_run:
        for D, V in given:
            prepare(D, V, base, args)
        print(f"{len(given)} runs prepared in {os.path.abspath(args.outdir)}")
        return

    if not os.environ.get("TOMATORSOURCE"):
        sys.exit("TOMATORSOURCE is not set")
    binary = os.path.abspath(args.binary)
    if not os.access(binary, os.X_OK):
        sys.exit(f"Tomator executable not found: {binary} (use --binary)")

    todo = [(D, V) for D, V in given if not is_done(D, V, runs)]
    if len(todo) < len(given):
        print(f"{len(given) - len(todo)} of the given pairs already finished in {args.outdir}: reused", flush=True)
    for rnd in range(1, max(1, args.rounds) + 1):
        if todo:
            print(f"\n=== round {rnd}: {len(todo)} runs ===", flush=True)
            run_all(todo, base, args, settings, binary)
        runs = finished(args.outdir, settings)
        if not any(r["ok"] for r in runs):
            sys.exit("no finished runs to compare")
        evaluate(runs, check_args, objective)
        state = load_state(args.outdir, settings, args.objective, check_args)
        sugg, best, converged = suggest(runs, args.suggest, args.tol, state)
        save_state(args.outdir, state)
        report(runs, args.objective, sugg, best, converged, args)
        if not sugg or rnd >= args.rounds:
            break
        todo = [(D, V) for D, V, _, _ in sugg]


if __name__ == "__main__":
    main()
