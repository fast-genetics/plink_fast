#!/usr/bin/env python3
"""Writes manifest.tsv: the scripts, every input, every call and every expected output, each
with its SHA-256. Its own SHA-256 fixes the set."""
import os
from common import *

rows = []
for s in ("make_set.py", "common.py", "run_orig.py", "run_port.py", "compare.py", "make_manifest.py", "calls.tsv"):
    rows.append(("script", s, sha(os.path.join(HERE, s))))
for fn in sorted(os.listdir(DATA)):
    rows.append(("input", "data/" + fn, sha(os.path.join(DATA, fn))))
exp = os.path.join(HERE, "expected")
for name, kind, args in read_calls():
    rows.append(("call", name, kind + " " + " ".join(args)))
    base = os.path.join(exp, name)
    for root, _, files in sorted(os.walk(base)):
        for fn in sorted(files):
            p = os.path.join(root, fn)
            rows.append(("expected", os.path.relpath(p, HERE), sha(p)))
with open(os.path.join(HERE, "manifest.tsv"), "w") as f:
    f.write("kind\tpath_or_name\tsha256_or_call\n")
    for r in rows:
        f.write("\t".join(r) + "\n")
print(sha(os.path.join(HERE, "manifest.tsv")))
