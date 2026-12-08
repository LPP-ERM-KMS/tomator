#!/usr/bin/env python3
"""
Scan the transport coefficients (Dfix, Vfix) starting every run from the same profile.

For each (D, V) pair this makes scan/D<D>_V<V>/ with
  restart.csv  a copy of the restart file (Tomator appends its output to the file it
               started from, so every run needs its own copy)
  in.json      the base input with bfinput = true, input_file_path = that copy,
               Dfix/Vfix (bDfix/bVfix switched on), and the short tmainend / dtsave
  log.txt      Tomator's output
runs Tomator in that folder, and finally runs tools/transient_check.py on all
scan/*/restart.csv. The first saved slice of each file is the starting profile, so the
checker's "rate start" says how fast that profile moves away for each (D, V): the pair
with the slowest initial change is the closest to having that profile as its steady state.

Build the restart file with tools/make_restart.py first. TOMATORSOURCE must be set.

Example:
  python tools/dv_scan.py --base examples/InputFiles/TOMASIC.json --restart restart_11.44MHz.csv \\
      --D 2500 5000 10000 --V 250 500 1000 --tmainend 1e-4 --dtsave 1e-5 --jobs 3 \\
      --check "--window 95 104 --target 11.44Mhz.csv --target-r-col POS --target-r-offset 78 \\
               --target-r-scale -0.1 --fit ne:N:1e-6:1 Te:T:1:1"

Only the Python standard library is needed.
"""
import argparse
import json
import os
import shlex
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", required=True, help="base input file (JSON)")
    ap.add_argument("--restart", required=True, help="restart file to start every run from (tools/make_restart.py)")
    ap.add_argument("--D", nargs="+", type=float, required=True, help="Dfix values (cm^2/s)")
    ap.add_argument("--V", nargs="+", type=float, required=True, help="Vfix values (cm/s)")
    ap.add_argument("--tmainend", type=float, required=True, help="end time of each run (s): short, only the start matters")
    ap.add_argument("--dtsave", type=float, required=True, help="save interval (s): several saves within tmainend")
    ap.add_argument("--outdir", default="scan", help="folder for the runs (default: scan)")
    ap.add_argument("--binary", default=os.path.join(HERE, "..", "src", "build", "Tomator1D"), help="Tomator executable")
    ap.add_argument("--jobs", type=int, default=1, help="runs at the same time")
    ap.add_argument("--threads", type=int, default=None, help="OpenMP threads per run (default: cores / jobs)")
    ap.add_argument("--set", nargs="*", default=[], metavar="GROUP.KEY=VALUE",
                    help="extra input changes, e.g. general_ic.rf_ic_solver=2D (value parsed as JSON if possible)")
    ap.add_argument("--check", default="", help="options for tools/transient_check.py (quoted)")
    ap.add_argument("--dry-run", action="store_true", help="only write the folders and inputs")
    args = ap.parse_args()

    if not os.environ.get("TOMATORSOURCE") and not args.dry_run:
        sys.exit("TOMATORSOURCE is not set")
    binary = os.path.abspath(args.binary)
    if not args.dry_run and not os.access(binary, os.X_OK):
        sys.exit(f"Tomator executable not found: {binary} (use --binary)")
    with open(args.base) as f:
        base = json.load(f)
    if args.tmainend < 2 * args.dtsave:
        sys.exit("--tmainend should cover at least two saves (tmainend >= 2 dtsave)")

    def label(x):
        return f"{x:g}"

    runs = []
    for D in args.D:
        for V in args.V:
            folder = os.path.abspath(os.path.join(args.outdir, f"D{label(D)}_V{label(V)}"))
            os.makedirs(folder, exist_ok=True)
            restart = os.path.join(folder, "restart.csv")
            shutil.copyfile(args.restart, restart)          # fresh copy: earlier output is discarded
            cfg = json.loads(json.dumps(base))
            cfg.setdefault("input_file", {})["bfinput"] = True
            cfg["file_input"] = {"input_file_path": restart}
            cfg.setdefault("diffusion", {}).update(bDfix=True, Dfix=D)
            cfg.setdefault("convection", {}).update(bVfix=True, Vfix=V)
            cfg.setdefault("time_step", {})["tmainend"] = args.tmainend
            cfg.setdefault("output_parameters", {})["dtsave"] = args.dtsave
            for item in args.set:
                key, _, value = item.partition("=")
                group, _, name = key.partition(".")
                if not name:
                    sys.exit(f"--set {item}: use GROUP.KEY=VALUE")
                try:
                    value = json.loads(value)
                except json.JSONDecodeError:
                    pass
                cfg.setdefault(group, {})[name] = value
            with open(os.path.join(folder, "in.json"), "w") as f:
                json.dump(cfg, f, indent=4)                  # one key per line (Tomator's parser needs that)
            runs.append((D, V, folder))
    print(f"{len(runs)} runs prepared in {os.path.abspath(args.outdir)}", flush=True)
    if args.dry_run:
        return

    cores = os.cpu_count() or 1
    threads = args.threads or max(1, cores // max(1, args.jobs))
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    env.setdefault("TOMATOR_RF_WORKERS", str(threads))
    pending, running, failed = list(runs), [], []
    t0 = time.time()
    while pending or running:
        while pending and len(running) < max(1, args.jobs):
            D, V, folder = pending.pop(0)
            log = open(os.path.join(folder, "log.txt"), "w")
            p = subprocess.Popen([binary, "in.json"], cwd=folder, stdout=log, stderr=subprocess.STDOUT, env=env)
            running.append((p, log, D, V, folder))
            print(f"  started D = {label(D)}, V = {label(V)}", flush=True)
        time.sleep(1)
        for item in running[:]:
            p, log, D, V, folder = item
            if p.poll() is not None:
                log.close()
                running.remove(item)
                status = "ok" if p.returncode == 0 else f"FAILED (exit {p.returncode}, see {folder}/log.txt)"
                if p.returncode != 0:
                    failed.append(folder)
                print(f"  finished D = {label(D)}, V = {label(V)}: {status}  [{time.time() - t0:.0f} s]", flush=True)

    files = [os.path.join(folder, "restart.csv") for _, _, folder in runs if folder not in failed]
    if not files:
        sys.exit("all runs failed")
    cmd = [sys.executable, os.path.join(HERE, "transient_check.py"), *files, "--summary-only", *shlex.split(args.check)]
    print("\n" + " ".join(shlex.quote(c) for c in cmd), flush=True)
    subprocess.run(cmd)


if __name__ == "__main__":
    main()
