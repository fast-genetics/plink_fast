#!/usr/bin/env python3
"""Run plink_fast on every call of calls.tsv, four ways: as the user types it, with --plain,
with --threads 1 and with --threads 4. Outputs go to port_<way>/<id>/, the standard error to
stderr.txt there, the exit status to status.txt.

  PLINK_FAST=/path/to/plink_fast python3 run_port.py [jobs]
"""
import os, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.abspath(__file__))
EXE = os.environ["PLINK_FAST"]
WAYS = {"default": [], "plain": ["--plain"], "threads1": ["--threads", "1"], "threads4": ["--threads", "4"]}

def calls():
    rows = [l.rstrip("\n").split("\t") for l in open(f"{ROOT}/calls.tsv")][1:]
    return [(r[0], r[1], r[2].split(" ")) for r in rows]

def run(way, name, args):
    if way != "default" and "--threads" in args:
        return
    d = f"{ROOT}/port_{way}/{name}"
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    a = args + ([] if "--out" in args else ["--out", "out"]) + WAYS[way]
    try:
        r = subprocess.run([EXE] + a, cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=300)
        st, err = str(r.returncode), r.stderr
    except subprocess.TimeoutExpired:
        st, err = "timeout", b""
    open(f"{d}/stderr.txt", "wb").write(err)
    open(f"{d}/status.txt", "w").write(st + "\n")

if __name__ == "__main__":
    jobs = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    with ThreadPoolExecutor(jobs) as ex:
        for f in [ex.submit(run, w, n, a) for w in WAYS for n, _, a in calls()]:
            f.result()
