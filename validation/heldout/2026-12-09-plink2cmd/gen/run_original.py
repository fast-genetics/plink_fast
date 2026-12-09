#!/usr/bin/env python3
"""Runs the original (plink2 2.0.0-b.1.4) on every call of calls.tsv and writes the manifest.

  PLINK2=plink2 EUR=path/to/EUR python3 gen/run_original.py OUTDIR THREADS [ID ...]

Single calls: OUTDIR/<id>/ holds plink2's files (prefix o, or plink2 where the call has no
--out). `ld` calls: every region is run as plink2 runs one window,
  --bfile B --chr C --from-bp START --to-bp END [--maf M] [--extract F... --force-intersect]
  --r-unphased square bin4 ref-based
in OUTDIR/<id>/<region_id>/. Writes OUTDIR/expected.tsv: id, region (or '.'), the exit
status, and the sha256 of the matrix and of the list of variants ('-' where not written).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import calls, expand, regions, ld_parts, outputs, run

PLINK2 = os.environ["PLINK2"]
EUR = os.environ["EUR"]
DATA = os.path.abspath("data")
out = os.path.abspath(sys.argv[1])
threads = sys.argv[2]
only = set(sys.argv[3:])
os.makedirs(out, exist_ok=True)
rows = []
for cid, kind, args in calls():
    if only and cid not in only:
        continue
    d = os.path.join(out, cid)
    os.makedirs(d, exist_ok=True)
    a = expand(args, DATA, EUR)
    if kind == "single":
        noout = "NOOUT" in a
        a = [x for x in a if x != "NOOUT"]
        st, _ = run([PLINK2] + a + ([] if noout else ["--out", "o"]) + ["--threads", threads], d)
        rows.append((cid, ".", st) + tuple(outputs(os.path.join(d, "plink2" if noout else "o"))))
        continue
    bfile, reg, maf, ext = ld_parts(a)
    for rid, c, s, e in regions(reg) or []:
        os.makedirs(os.path.join(d, rid), exist_ok=True)
        b = ["--bfile", bfile.replace("{chr}", c), "--chr", c, "--from-bp", s, "--to-bp", e]
        if maf is not None:
            b += ["--maf"] + maf
        if ext:
            b += ["--extract"] + ext + ["--force-intersect"]
        st, _ = run([PLINK2] + b + ["--r-unphased", "square", "bin4", "ref-based", "--out", rid + "/o",
                     "--threads", threads], d)
        rows.append((cid, rid, st) + tuple(outputs(os.path.join(d, rid, "o"))))
with open(os.path.join(out, "expected.tsv"), "w") as f:
    f.write("id\tregion\tstatus\tmatrix_sha256\tvars_sha256\n")
    for r in rows:
        f.write("\t".join(str(x) for x in r) + "\n")
print(len(rows), "rows")
