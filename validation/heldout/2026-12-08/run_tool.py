#!/usr/bin/env python3
"""Phase 2: run plink_fast on every call of calls.json (the fixed held-out set).

  run_tool.py TOOL OUTDIR [--threads N | --plain] [--only FILE] [--plink-files]

cwd = the directory of this script; each call's args as in calls.json with TOOL in place of
PLINK. Outputs of call <name> (files run/<name>.*) are moved to OUTDIR/<name>/, with
exit_status, stderr, stdout and cpu_seconds. --threads N replaces the value of --threads;
--plain adds --plain (and keeps --threads 1). --plink-files (batch calls only) adds
--plink-files run/<name>.pf and collects that directory too. Timeout 600 s per call.
"""
import json, os, shutil, subprocess, sys, time

H = os.path.dirname(os.path.abspath(__file__))
os.chdir(H)


def main():
    a = sys.argv[1:]
    tool, outdir = os.path.abspath(a[0]), a[1]
    threads = a[a.index("--threads") + 1] if "--threads" in a else None
    plain = "--plain" in a
    only = set(open(a[a.index("--only") + 1]).read().split()) if "--only" in a else None
    pf = "--plink-files" in a
    calls = json.load(open("calls.json"))
    if os.path.exists(outdir):
        sys.exit(f"{outdir} exists")
    os.makedirs(outdir)
    if os.path.exists("run"):
        shutil.rmtree("run")
    total = 0.0
    for c in calls:
        if only is not None and c["name"] not in only:
            continue
        if pf and c["kind"] != "batch":
            continue
        args = list(c["args"])
        if threads is not None:
            args[args.index("--threads") + 1] = threads
        if plain:
            args.append("--plain")
        if pf:
            args += ["--plink-files", f"run/{c['name']}.pf"]
        os.makedirs("run")
        r0 = os.times()
        t0 = time.time()
        try:
            p = subprocess.run([tool] + args, cwd=H, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=600)
            rc, out, err = p.returncode, p.stdout, p.stderr
        except subprocess.TimeoutExpired as e:
            rc, out, err = "timeout", e.stdout or b"", e.stderr or b""
        r1 = os.times()
        cpu = (r1.children_user - r0.children_user) + (r1.children_system - r0.children_system)
        total += cpu
        dest = os.path.join(outdir, c["name"])
        os.makedirs(dest)
        for fn in os.listdir("run"):
            shutil.move(os.path.join("run", fn), os.path.join(dest, fn))
        shutil.rmtree("run")
        if "--out" not in args:   # default prefix: plink.*
            for fn in os.listdir("."):
                if fn.startswith("plink.") and os.path.isfile(fn):
                    shutil.move(fn, os.path.join(dest, fn))
        open(os.path.join(dest, "exit_status"), "w").write(f"{rc}\n")
        open(os.path.join(dest, "stdout"), "wb").write(out)
        open(os.path.join(dest, "stderr"), "wb").write(err)
        open(os.path.join(dest, "cpu_seconds"), "w").write(f"{cpu:.3f}\n")
        print(c["name"], rc, f"{cpu:.2f}", f"{time.time() - t0:.2f}", flush=True)
    open(os.path.join(outdir, "TOTAL_CPU"), "w").write(f"{total:.2f}\n")
    print("total cpu", round(total, 2))


main()
