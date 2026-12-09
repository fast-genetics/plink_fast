#!/usr/bin/env python3
"""Writes manifest.tsv: the original's executable, every input with its sha256, every call
with what the documents say the port does on it, and the original's result.

  PLINK2_EXE=path/to/plink2/binary EUR=path/to/EUR python3 gen/make_manifest.py expected

`doc` is `same` (the documents say the port gives plink2's files and status) or `refuse`
(the documents say the port stops with status 2 and a `plink_fast:` line). For `ld` calls
`refuse` on the call means the whole table is refused (status 2); `refuse` on a region means
that region's status is 2.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import calls, sha

exp = sys.argv[1]
REFUSE = {
    # documented as not ported ("Not here", "Things that go wrong")
    "bim5": "a .bim of five columns", "smajor": "a sample-major .bed", "hdr": "a .bim with a header line",
    "no_refbased": "--r-unphased without ref-based", "text_matrix": "plink2's text matrix",
    "zs_matrix": "zs", "geno_unported": "a filter not listed", "keep_unported": "--keep",
    "win_decimal": "--from-bp 1.5", "win_negative": "--from-bp -1", "maf_mode": "--maf with a mode",
    "yes_really": "a modifier not in --help",
    "sex_all": "sex chromosomes left by the filters", "sex_chrX": "sex chromosomes left by the filters",
    "sex_chr23": "sex chromosomes left by the filters", "sex_extract_x": "sex chromosomes left by the filters",
    "sex_chr0": "chromosome 0 is not an autosome", "sex_extract_0": "chromosome 0 is not an autosome",
    "ldBadEnd": "an end below its start", "ldDupId": "an id twice", "ldDecimal": "a number that is not whole",
    "ldNoCol": "a missing column",
}
REFUSE_REGION = {("ldSex", "sx"), ("ldSex", "s23")}

rows = {}
for l in open(os.path.join(exp, "expected.tsv")).read().splitlines()[1:]:
    f = l.split("\t")
    rows.setdefault(f[0], []).append(f[1:])

with open("manifest.tsv", "w") as out:
    out.write("# held-out set for the plink2 command of plink_fast; made by gen/make_set.py, gen/run_original.py, gen/make_manifest.py\n")
    out.write("# original\tplink2 v2.0.0-b.1.4 64-bit (7 Nov 2026)\t%s\n" % sha(os.environ["PLINK2_EXE"]))
    for s in (os.path.join(os.path.dirname(os.path.abspath(__file__)), x) for x in
              ("make_set.py", "simulate.py", "common.py", "run_original.py", "make_manifest.py", "compare.py")):
        out.write("# script\t%s\t%s\n" % (os.path.basename(s), sha(s)))
    files = []
    for root, _, fs in os.walk("data"):
        for x in fs:
            files.append(os.path.join(root, x))
    for p in sorted(files):
        out.write("# input\t%s\t%s\n" % (p, sha(p)))
    for x in ("bed", "bim", "fam"):
        out.write("# input\t$EUR.%s\t%s\n" % (x, sha(os.environ["EUR"] + "." + x)))
    out.write("id\tkind\tregion\tdoc\tstatus\tmatrix_sha256\tvars_sha256\targs\n")
    for cid, kind, args in calls():
        doc = "refuse" if cid in REFUSE else "same"
        for r in rows.get(cid, [[".", "-", "-", "-"]] if kind == "ld" else []):
            rd = "refuse" if (cid, r[0]) in REFUSE_REGION else doc
            out.write("\t".join([cid, kind, r[0], rd] + r[1:] + [" ".join(args)]) + "\n")
print("manifest.tsv written")
