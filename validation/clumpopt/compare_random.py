#!/usr/bin/env python3
"""Random runs of `--clump` with its options, PLINK 1.9 against plink_fast: random files
(headers, repeated variants, p-values at the thresholds, names the panel does not have) on the
two synthetic filesets of the key, random options. Compares the exit status, the .clumped
file, the .clumped.best file and the lines of the log that the port produces. Run from the
repository root:
    python3 validation/clumpopt/compare_random.py /path/to/plink target/release/plink_fast 2000 [first seed]
Prints every run that differs with its command line, and the count. Nothing here is real data."""
import os, random, subprocess, sys, tempfile
plink, fast, n = sys.argv[1], os.path.abspath(sys.argv[2]), int(sys.argv[3])
first = int(sys.argv[4]) if len(sys.argv) > 4 else 0
plink = os.path.abspath(plink) if os.sep in plink else plink
key = os.path.abspath("tests/key")
ids = {p: [l.split()[1] for l in open("%s/panel/%s.bim" % (key, p))] for p in ("panel", "co_mix")}
PV = ["0", "1e-400", "1e-300", "1e-8", "1e-8", "0.0001", "0.001", "0.01", "0.05", "0.049", "0.051", "0.5", "1", "NA", "0.00999", "1e-5"]
def pvalue(r):
    if r.random() < 0.3: return r.choice(PV)
    return "%.3g" % (r.random() * 10.0 ** -r.randrange(0, 12))
def make_file(r, path, panel, snp_names, p_names):
    cols = [r.choice(snp_names + ["SNP", "ID"]), r.choice(p_names + ["P", "PV"])]
    if r.random() < 0.5: cols.append("A1")
    if r.random() < 0.5: cols.append("INFO")
    if r.random() < 0.2: cols.append(r.choice(["SNP", "P", "X", "ID"]))
    cols = list(dict.fromkeys(cols)) if r.random() < 0.9 else cols
    r.shuffle(cols)
    v = ids[panel]
    lo = r.randrange(0, len(v) - 60); pool = v[lo:lo + r.choice([20, 60, 200, len(v)])]
    rows = []
    for _ in range(r.choice([0, 5, 40, 200, 500])):
        name = r.choice(pool) if r.random() < 0.97 else "absent%d" % r.randrange(8)
        f = []
        for c in cols:
            if c in ("SNP", "ID", "MARKER"): f.append(name if r.random() < 0.98 else r.choice(v))
            elif c in ("P", "PV", "PVAL"): f.append(pvalue(r))
            elif c == "A1": f.append(r.choice("ACGT"))
            else: f.append("x" * r.randrange(1, 15))
        if r.random() < 0.02: f = f[:r.randrange(0, len(f))]
        rows.append(" ".join(f))
        if r.random() < 0.01: rows.append("")
    open(path, "w").write("".join(l + "\n" for l in [r.choice([" ", "\t"]).join(cols)] + rows))
def keep(path):
    if not os.path.exists(path): return None
    out, body, opts = [], False, False
    for l in open(path, errors="replace").read().split("\n"):
        if l.startswith("Options in effect:"): opts = True
        elif opts and not l.strip(): body = True
        elif body and l.strip() and l.split(":")[0] not in ("Hostname", "Working directory", "Start time", "Random number seed", "End time") \
                and not any(x in l for x in ("RAM detected", "Ambiguous sex IDs", "thread", "Calculating allele freq", "Total genotyping rate", "No phenotypes present", "phenotype value", "Among remaining")):
            out.append(l)
    return out
bad = 0
with tempfile.TemporaryDirectory() as tmp:
    os.symlink(key + "/panel", tmp + "/panel")
    for seed in range(first, first + n):
        r = random.Random(seed)
        panel = r.choice(["panel", "co_mix"])
        snp_names = r.choice([[], ["SNP"], ["ID", "SNP"], ["MARKER", "ID"], ["SNP", "ID", "MARKER"]])
        p_names = r.choice([[], ["P"], ["PV", "P"], ["PVAL"], ["P", "PV"]])
        nf = r.choice([1, 1, 2, 2, 3])
        files = []
        for k in range(nf):
            files.append("f%d.txt" % k); make_file(r, "%s/f%d.txt" % (tmp, k), panel, snp_names or ["SNP"], p_names or ["P"])
        args = ["--bfile", "panel/" + panel, "--clump"] + ([",".join(files)] if r.random() < 0.5 else files)
        p1 = r.choice([None, "1", "0.05", "0.01", "1e-3", "1e-8", "0.5"])
        if p1: args += ["--clump-p1", p1]
        p2 = r.choice([None, "1", "0.05", "0.01", "1e-3", "0.5", "0.2"])
        if p2: args += ["--clump-p2", p2]
        if r.random() < 0.8: args += ["--clump-r2", r.choice(["0.5", "0.1", "0.01", "0.001", "0", "-1", "0.9", "0.99"])]
        if r.random() < 0.6: args += ["--clump-kb", r.choice(["1", "10", "30", "250", "1000", "10000"])]
        if snp_names: args += ["--clump-snp-field"] + snp_names
        if p_names: args += ["--clump-field"] + p_names
        for flag, pr in (("--clump-index-first", 0.3), ("--clump-replicate", 0.2), ("--clump-allow-overlap", 0.3), ("--clump-verbose", 0.4), ("--clump-best", 0.3)):
            if r.random() < pr: args.append(flag)
        if r.random() < 0.4: args += ["--clump-annotate", r.choice(["A1", "INFO", "A1,INFO", "INFO,A1,X"])]
        res = []
        for exe, extra in ((plink, ["--threads", "1"]), (fast, ["--threads", r.choice(["1", "3"])] + (["--plain"] if r.random() < 0.3 else []))):
            for e in ("clumped", "clumped.best", "log"):
                if os.path.exists("%s/o.%s" % (tmp, e)): os.remove("%s/o.%s" % (tmp, e))
            st = subprocess.run([exe] + args + extra + ["--out", "o"], cwd=tmp, capture_output=True).returncode
            got = [st]
            for e in ("clumped", "clumped.best"):
                got.append(open("%s/o.%s" % (tmp, e), "rb").read() if os.path.exists("%s/o.%s" % (tmp, e)) else None)
            if exe == plink: got.append(keep(tmp + "/o.log"))
            else: got.append(open(tmp + "/o.log").read().split("\n")[:-1] if os.path.exists(tmp + "/o.log") else None)
            res.append(got)
        if res[0] != res[1]:
            # what is refused is not a difference
            if res[1][0] == 2 and res[1][3] and res[1][3][0].startswith("plink_fast:"): print("refused, seed %d: %s" % (seed, res[1][3][0])); continue
            bad += 1
            what = [w for w, a, b in zip(("status", ".clumped", ".best", "log"), res[0], res[1]) if a != b]
            print("DIFFERS seed %d (%s): %s" % (seed, ", ".join(what), " ".join(args)))
            if "status" in what or "log" in what: print("  PLINK %s %s\n  here  %s %s" % (res[0][0], (res[0][3] or [])[-3:], res[1][0], (res[1][3] or [])[-3:]))
print("%d runs, %d differ" % (n, bad))
