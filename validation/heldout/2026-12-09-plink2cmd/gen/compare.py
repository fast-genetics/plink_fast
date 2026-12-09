#!/usr/bin/env python3
"""Runs the port on every call of the manifest and compares it with the original's result.

  PORT=path/to/plink_fast EUR=path/to/EUR python3 gen/compare.py MODE OUTDIR [port options...]

MODE is a label (default, threads1, threads4, plain); the port options are added to every
call (for example --threads 1, or --plain). Compared, as the documents of the plink2 command
say: the matrix file and the list of variants byte for byte (or that neither is written),
and the exit status. For `ld`: per region the two files, the status and n_variants of
PREFIX.regions.tsv, and the exit status of the run (0, or 1 when some region did not end
with 0). The expected matrices in expected/ are read only to locate a first difference.

Each call is put in one class:
  same            identical to the original
  refused_doc     the documents say the port refuses this; it stopped with 2 and plink_fast:
  DIFF            a result that differs from the original's where the documents say it is the same
  REFUSED_PORTED  stopped with 2 and plink_fast: where the documents say it is ported
  RESULT_REFUSED  a result where the documents say the port refuses
Writes OUTDIR/MODE.results.tsv.
"""
import os, sys, struct
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import expand, outputs, run, MAT

PORT = os.environ["PORT"]
EUR = os.environ["EUR"]
DATA = os.path.abspath("data")
EXP = os.path.abspath("expected")
mode, outdir, extra = sys.argv[1], os.path.abspath(sys.argv[2]), sys.argv[3:]

man = {}
order = []
for l in open(os.environ.get("MANIFEST", "manifest.tsv")):
    if l.startswith("#") or l.startswith("id\t"):
        continue
    cid, kind, region, doc, st, ms, vs, args = l.rstrip("\n").split("\t")
    if cid not in man:
        order.append(cid)
        man[cid] = (kind, args.split(" "), [])
    man[cid][2].append((region, doc, int(st) if st != "-" else None, ms, vs))


def first_diff(a, b):
    if not (os.path.exists(a) and os.path.exists(b)):
        return "file %s" % ("missing in port" if os.path.exists(b) else "written by the port only")
    x, y = open(a, "rb").read(), open(b, "rb").read()
    n = min(len(x), len(y))
    for i in range(n):
        if x[i] != y[i]:
            return "byte %d (sizes %d, %d)" % (i, len(x), len(y))
    return "sizes %d, %d" % (len(x), len(y))


def where(port_prefix, exp_prefix, got, want):
    parts = []
    if got[0] != want[0]:
        parts.append("matrix " + first_diff(port_prefix + MAT, exp_prefix + MAT))
    if got[1] != want[1]:
        parts.append("vars " + first_diff(port_prefix + MAT + ".vars", exp_prefix + MAT + ".vars"))
    return "; ".join(parts)


res = []
for cid in order:
    kind, args, exp = man[cid]
    d = os.path.join(outdir, mode, cid)
    os.makedirs(d, exist_ok=True)
    a = expand(args, DATA, EUR)
    noout = "NOOUT" in a
    a = [x for x in a if x != "NOOUT"]
    st, err = run([PORT] + a + ([] if noout else ["--out", "o"]) + extra, d)
    refused = st == 2 and any(l.startswith("plink_fast:") for l in err.splitlines())
    msg = (err.strip().splitlines() or [""])[-1][:200]
    if kind == "single":
        region, doc, est, ems, evs = exp[0]
        got = outputs(os.path.join(d, "plink2" if noout else "o"))
        ident = st == est and got == [ems, evs]
        if doc == "refuse":
            cls = "refused_doc" if refused else ("RESULT_REFUSED" if st != 2 else "DIFF")
            note = "" if refused else "status %d (plink2 %d)%s" % (st, est, "" if ident else ", files differ")
        elif ident:
            cls, note = "same", ""
        elif refused:
            cls, note = "REFUSED_PORTED", "plink2 status %d; port: %s" % (est, msg)
        else:
            cls = "DIFF"
            note = "status %d, plink2 %d" % (st, est) if st != est else ""
            w = where(os.path.join(d, "plink2" if noout else "o"),
                      os.path.join(EXP, cid, "plink2" if noout else "o"), got, [ems, evs])
            note = "; ".join(x for x in (note, w) if x) + ("; port: " + msg if st != est else "")
        res.append((cid, ".", cls, note))
        continue
    # ld
    whole_refuse = exp[0][1] == "refuse"
    if whole_refuse:
        cls = "refused_doc" if refused else "RESULT_REFUSED"
        res.append((cid, ".", cls, "" if refused else "status %d: %s" % (st, msg)))
        continue
    tab = {}
    p = os.path.join(d, "o.regions.tsv")
    if os.path.exists(p):
        lines = open(p).read().splitlines()
        h = lines[0].split("\t")
        for l in lines[1:]:
            r = dict(zip(h, l.split("\t")))
            tab[r.get("region_id")] = r
    want_exit = 0 if all(e[2] == 0 and e[1] == "same" for e in exp) else 1
    if st != want_exit:
        res.append((cid, ".", "REFUSED_PORTED" if refused else "DIFF",
                    "exit status %d, expected %d; %s" % (st, want_exit, msg)))
    else:
        res.append((cid, ".", "same", ""))
    for region, doc, est, ems, evs in exp:
        r = tab.get(region)
        got = outputs(os.path.join(d, "o.ld", region))
        if r is None:
            res.append((cid, region, "DIFF", "no row in regions.tsv"))
            continue
        rst = int(r.get("status", "-1"))
        nvars = sum(1 for _ in open(os.path.join(EXP, cid, region, "o" + MAT + ".vars"))) if evs != "-" else None
        nv_ok = nvars is None or r.get("n_variants") == str(nvars)
        if doc == "refuse":
            cls = "refused_doc" if rst == 2 and got == ["-", "-"] else "RESULT_REFUSED"
            res.append((cid, region, cls, "" if cls == "refused_doc" else "status %d" % rst))
        elif rst == est and got == [ems, evs] and nv_ok:
            res.append((cid, region, "same", ""))
        else:
            cls = "REFUSED_PORTED" if rst == 2 and est != 2 else "DIFF"
            note = "status %d, plink2 %d" % (rst, est) if rst != est else ""
            w = where(os.path.join(d, "o.ld", region), os.path.join(EXP, cid, region, "o"), got, [ems, evs])
            if not nv_ok:
                w += "; n_variants %s, matrix order %s" % (r.get("n_variants"), nvars)
            res.append((cid, region, cls, "; ".join(x for x in (note, w, r.get("message", "")) if x)))

with open(os.path.join(outdir, mode + ".results.tsv"), "w") as f:
    f.write("id\tregion\tclass\tnote\n")
    for r in res:
        f.write("\t".join(r) + "\n")
from collections import Counter
print(mode, len(res), dict(Counter(r[2] for r in res)))
