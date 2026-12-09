#!/usr/bin/env python3
"""Runs the pinned PLINK 1.9 ($PLINK) on every call of calls.tsv twice, checks that the two
runs agree, and stores the expected output in expected/<name>/:
  status            PLINK's exit status
  files/<file>      every file PLINK wrote, but the log and the .nosex file
  log.filtered      the log under the rule of common.py (absent when PLINK wrote no log)
For a 'multi' call (plink_fast clump) PLINK is run once per trait on a file <id>.txt of its
rows (header SNP and P, tab-separated, the p-values as written), with the thresholds of the
call, and expected/<name>/traits/<id>/ holds the same three things.
"""
import os, shutil, sys
from common import *

PLINK = os.environ["PLINK"]
WORK = os.path.join(HERE, "runs")

def one_plink(args, d):
    fresh(d)
    st, _, _ = run([PLINK] + args + ["--out", "out"], d)
    return st

def collect(d, st, dest, prefix):
    os.makedirs(os.path.join(dest, "files"), exist_ok=True)
    with open(os.path.join(dest, "status"), "w") as f:
        f.write(f"{st}\n")
    for fn in sorted(os.listdir(d)):
        p = os.path.join(d, fn)
        if fn == "d" or os.path.isdir(p) or not fn.startswith(prefix + "."):
            continue
        if fn == prefix + ".log":
            with open(p, errors="surrogateescape") as f:
                text = f.read()
            with open(os.path.join(dest, "log.filtered"), "w", errors="surrogateescape") as g:
                g.write(filter_log(text))
        elif fn == prefix + ".nosex":
            continue
        else:
            shutil.copy(p, os.path.join(dest, "files", fn))

def same_dirs(a, b):
    fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
    if fa != fb:
        return False
    for x in fa:
        pa, pb = os.path.join(a, x), os.path.join(b, x)
        if os.path.isdir(pa):
            if not same_dirs(pa, pb): return False
        elif sha(pa) != sha(pb):
            return False
    return True

def main():
    only = set(sys.argv[1:])
    exp = os.path.join(HERE, "expected")
    for name, kind, args in read_calls():
        if only and name not in only:
            continue
        outs = []
        for rep in (1, 2):
            dest = os.path.join(WORK, f"orig{rep}", name, "result")
            if os.path.exists(os.path.dirname(dest)):
                shutil.rmtree(os.path.dirname(dest))
            if kind == "plink":
                d = os.path.join(WORK, f"orig{rep}", name, "run")
                st = one_plink(args, d)
                collect(d, st, dest, "out")
            else:
                o = multi_parse(args)
                order, rows = traits_of(os.path.join(HERE, o["in"].replace("d/", "data/", 1)), o)
                d = os.path.join(WORK, f"orig{rep}", name, "run")
                fresh(d)
                for t in order:
                    with open(os.path.join(d, t + ".txt"), "w") as f:
                        f.write("SNP\tP\n")
                        for s, p in rows[t]:
                            f.write(f"{s}\t{p}\n")
                    st, _, _ = run([PLINK, "--bfile", o["bfile"], "--clump", t + ".txt"] + o["thr"] + ["--out", t], d)
                    collect(d, st, os.path.join(dest, "traits", t), t)
                with open(os.path.join(dest, "order"), "w") as f:
                    f.write("\n".join(order) + "\n")
            outs.append(dest)
        if not same_dirs(outs[0], outs[1]):
            print(f"NOT REPRODUCED: {name}")
        e = os.path.join(exp, name)
        if os.path.exists(e):
            shutil.rmtree(e)
        shutil.copytree(outs[0], e)
        print(name, open(os.path.join(e, "status")).read().strip() if kind == "plink" else "multi", flush=True)

main()
