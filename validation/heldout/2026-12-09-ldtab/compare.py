#!/usr/bin/env python3
"""Runs plink_fast on every call of calls.tsv in three ways (--plain, --threads 1, --threads 4)
and compares it with PLINK's output in runs/orig (made by make_set.py).

  PLINK_FAST=<binary> python3 compare.py [call ...]

Compared per call and way: the exit status; the set of files (PLINK's without out.nosex, which
the documents say is not written); every file byte for byte; the log (the port's whole
PREFIX.log against PLINK's log as make_set.py normalises it; where PLINK writes no log, the
port must write none). A port run that ends with status 2 and a message starting 'plink_fast:'
is a refusal. Each call is then one of: identical; refused-as-documented; refused-but-ported
(failure); result-where-refusal-documented (failure, unless also identical: then it is
reported apart); differs (failure). Writes results.tsv and prints a summary."""
import os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
PF = os.environ["PLINK_FAST"]
MODES = {"plain": ["--plain"], "t1": ["--threads", "1"], "t4": ["--threads", "4"]}
SKIP_ORIG = {"out.nosex", "out.log", "out.log.norm", "status"}


def first_diff(a, b):
    n = min(len(a), len(b))
    i = next((k for k in range(n) if a[k] != b[k]), n)
    if i == n and len(a) == len(b):
        return None
    line = a[:i].count(b"\n") + 1
    la = a.split(b"\n")[line - 1] if line - 1 < len(a.split(b"\n")) else b""
    lb = b.split(b"\n")[line - 1] if line - 1 < len(b.split(b"\n")) else b""
    return f"byte {i} (line {line}; sizes {len(a)} vs {len(b)}): original {la[:160]!r} port {lb[:160]!r}"


def compare(nm, args, mode):
    o, d = f"runs/orig/{nm}", f"runs/{mode}/{nm}"
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    p = subprocess.run([PF] + args + MODES[mode], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=600)
    err = (p.stdout + p.stderr).decode(errors="replace")
    refused = p.returncode == 2 and any(l.startswith("plink_fast:") or l.startswith("Error: plink_fast:")
                                        for l in err.splitlines())
    diffs = []
    ost = int(open(f"{o}/status").read())
    if ost != p.returncode:
        diffs.append(f"status: original {ost} port {p.returncode}")
    ofiles = sorted(set(os.listdir(o)) - SKIP_ORIG)
    pfiles = sorted(set(os.listdir(d)) - {"out.log"})
    if ofiles != pfiles:
        diffs.append(f"files: original {ofiles} port {pfiles}")
    for fn in ofiles:
        if fn in pfiles:
            r = first_diff(open(f"{o}/{fn}", "rb").read(), open(f"{d}/{fn}", "rb").read())
            if r:
                diffs.append(f"{fn}: {r}")
    olog = os.path.exists(f"{o}/out.log")
    plog = os.path.exists(f"{d}/out.log")
    if olog != plog:
        diffs.append(f"log: original {'has' if olog else 'has no'} log, port {'has' if plog else 'has no'} log")
    elif olog:
        r = first_diff(open(f"{o}/out.log.norm", "rb").read(), open(f"{d}/out.log", "rb").read())
        if r:
            diffs.append(f"log: {r}")
    msg = next((l for l in err.splitlines() if "plink_fast:" in l), "")
    return refused, diffs, msg


def main():
    only = set(sys.argv[1:])
    calls = [l.rstrip("\n").split("\t") for l in open("calls.tsv")][1:]
    out = open("results.tsv" if not only else "results_partial.tsv", "w")
    out.write("name\texpect\tmode\tverdict\tdetail\n")
    count = {}
    for nm, expect, a in calls:
        if only and nm not in only:
            continue
        for mode in MODES:
            refused, diffs, msg = compare(nm, a.split(" "), mode)
            if refused:
                verdict = "refused_as_documented" if expect in ("refused", "either") else "FAIL_refused_but_ported"
                detail = msg
            elif expect == "refused":
                verdict = "FAIL_result_where_refusal_documented" + ("_but_identical" if not diffs else "")
                detail = " | ".join(diffs)
            else:
                verdict = "identical" if not diffs else "FAIL_differs"
                detail = " | ".join(diffs)
            count[verdict] = count.get(verdict, 0) + 1
            out.write(f"{nm}\t{expect}\t{mode}\t{verdict}\t{detail}\n")
            out.flush()
    for k, v in sorted(count.items()):
        print(f"{v}\t{k}")


main()
