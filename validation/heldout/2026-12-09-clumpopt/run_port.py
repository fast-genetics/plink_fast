#!/usr/bin/env python3
"""Runs plink_fast ($PLINK_FAST) on every call of calls.tsv in three ways (--threads 4,
--threads 1, --plain), each in a fresh directory runs/port_<mode>/<name>/, and records the
exit status, standard error and every file written."""
import os, sys
from common import *

PF = os.environ["PLINK_FAST"]
MODES = {"t4": ["--threads", "4"], "t1": ["--threads", "1"], "plain": ["--plain"]}

def main():
    only = set(sys.argv[1:])
    for name, kind, args in read_calls():
        if only and name not in only:
            continue
        for mode, extra in MODES.items():
            d = os.path.join(HERE, "runs", f"port_{mode}", name)
            fresh(d)
            if kind == "plink":
                cmd = [PF] + args + extra + ["--out", "out"]
            else:
                cmd = [PF, "clump"] + args + extra + ["--out", "out"]
            st, out, err = run(cmd, d)
            with open(os.path.join(d, "_status"), "w") as f:
                f.write(f"{st}\n")
            with open(os.path.join(d, "_stderr"), "wb") as f:
                f.write(err)
            with open(os.path.join(d, "_stdout"), "wb") as f:
                f.write(out)
        print(name, flush=True)

main()
