#!/usr/bin/env python3
"""Held-out set for the options of --clump (PLINK 1.9 v1.90b7.2) in plink_fast.

Makes the inputs in data/ and the list of calls in calls.tsv, from a seed. Needs:
  PLINK     the pinned PLINK 1.9 executable (to cut the public windows)
  EUR       prefix of the 1000 Genomes phase 3 European fileset (public)
  SIMULATE  simulate.py of the port-tool skill

  python3 make_set.py            (in this directory; writes data/ and calls.tsv)

A call is a line of calls.tsv: name, kind, arguments. kind 'plink' is one run of PLINK's
command line (the same arguments for PLINK and for plink_fast, run in a fresh directory in
which d/ is the data directory and the output prefix is out). kind 'multi' is
`plink_fast clump`; its expected output is made from one PLINK run per trait
(see run_orig.py).
"""
import gzip, math, os, random, shutil, subprocess, sys
import numpy as np

SEED = 20261209
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data")
PLINK = os.environ["PLINK"]
EUR = os.environ["EUR"]
SIMULATE = os.environ["SIMULATE"]
rng = random.Random(SEED)
os.makedirs(D, exist_ok=True)

def run(cmd):
    r = subprocess.run(cmd, cwd=D, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if r.returncode:
        sys.exit(f"failed: {' '.join(cmd)}")

# ---- panels ----------------------------------------------------------------------------
# syn: simulated, 400 people, 6000 loci in LD, split over chromosomes 2, 5 and 11, with
# alleles of several lengths written into the .bim (the genotypes are those simulated).
if not os.path.exists(os.path.join(D, "sim.bed")):
    run([sys.executable, SIMULATE, "--n", "400", "--m", "6000", "--k", "2", "--fst", "0.01",
         "--related", "0.1", "--missing", "0.01", "--ld", "0.99", "--founders", "100",
         "--spacing", "500", "--traits", "3", "--causal", "6", "--h2", "0.4",
         "--seed", "7351", "--out", "sim"])
m = 6000
alleles = ["A", "C", "G", "T", "AT", "GTTTA", "CAGCAGCAGT", "TT"]
chrom_of = lambda i: (2, i) if i < 2500 else ((5, i - 2500) if i < 4500 else (11, i - 4500))
arng = np.random.default_rng(SEED)
with open(os.path.join(D, "sim.bim")) as f:
    simbim = [l.split("\t") for l in f.read().splitlines()]
with open(os.path.join(D, "syn.bim"), "w") as f:
    for i, r in enumerate(simbim):
        c, j = chrom_of(i)
        a1, a2 = arng.choice(len(alleles), 2, replace=False)
        f.write(f"{c}\t{r[1]}\t0\t{j * 500 + 1000}\t{alleles[a1]}\t{alleles[a2]}\n")
shutil.copy(os.path.join(D, "sim.bed"), os.path.join(D, "syn.bed"))
with open(os.path.join(D, "sim.fam")) as f, open(os.path.join(D, "syn.fam"), "w") as g:
    for k, l in enumerate(f.read().splitlines()):
        r = l.split("\t"); r[4] = str(1 + k % 2); g.write("\t".join(r) + "\n")
# syndup: the same, with one variant name twice (PLINK stops: --clump needs unique names)
shutil.copy(os.path.join(D, "syn.bed"), os.path.join(D, "syndup.bed"))
shutil.copy(os.path.join(D, "syn.fam"), os.path.join(D, "syndup.fam"))
with open(os.path.join(D, "syn.bim")) as f, open(os.path.join(D, "syndup.bim"), "w") as g:
    rows = f.read().splitlines()
    r = rows[101].split("\t"); r[1] = "s100"; rows[101] = "\t".join(r)
    g.write("\n".join(rows) + "\n")

# eur9, eur16: public windows of 1000 Genomes (European samples), cut by PLINK itself.
for name, c, a, b in (("eur9", 9, 21900000, 22200000), ("eur16", 16, 53700000, 54000000)):
    if not os.path.exists(os.path.join(D, name + ".bed")):
        run([PLINK, "--bfile", EUR, "--chr", str(c), "--from-bp", str(a), "--to-bp", str(b),
             "--make-bed", "--out", name])
    for x in ("log", "nosex"):
        if os.path.exists(os.path.join(D, f"{name}.{x}")):
            os.remove(os.path.join(D, f"{name}.{x}"))

def read_bed(prefix):
    with open(os.path.join(D, prefix + ".fam")) as f:
        n = len(f.read().splitlines())
    with open(os.path.join(D, prefix + ".bim")) as f:
        bim = [l.split() for l in f.read().splitlines()]
    w = (n + 3) // 4
    raw = np.fromfile(os.path.join(D, prefix + ".bed"), dtype=np.uint8, offset=3).reshape(len(bim), w)
    code = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=2).reshape(len(bim), 4 * w)[:, :n]
    x = np.array([2.0, np.nan, 1.0, 0.0])[code]
    return bim, x

def pvals(x, y):
    """p-value of a regression of y on each row of x (normal approximation), as text."""
    out = []
    for row in x:
        ok = ~np.isnan(row)
        g, t = row[ok], y[ok]
        if g.std() == 0:
            out.append("NA"); continue
        r = np.corrcoef(g, t)[0, 1]
        k = len(g)
        z = r * math.sqrt((k - 2) / max(1e-300, 1 - r * r))
        p = math.erfc(abs(z) / math.sqrt(2))
        out.append(f"{p:.4g}" if p > 0 else "1e-320")
    return out

def trait(x, nc, h2, seed):
    r = np.random.default_rng(seed)
    n = x.shape[1]
    poly = np.flatnonzero(np.nanstd(x, axis=1) > 0.3)
    causal = r.choice(poly, nc, replace=False)
    g = np.zeros(n)
    for j in causal:
        v = np.nan_to_num(x[j], nan=np.nanmean(x[j]))
        g += r.standard_normal() * (v - v.mean()) / v.std()
    g *= math.sqrt(h2) / g.std()
    return g + r.standard_normal(n) * math.sqrt(1 - h2)

def write(name, header, rows, sep="\t", eol="\n"):
    with open(os.path.join(D, name), "w", newline="") as f:
        f.write(sep.join(header) + eol)
        for r in rows:
            f.write(sep.join(r) + eol)

# ---- summary statistics on syn -----------------------------------------------------------
synbim, synx = read_bed("syn")
def simp(t):
    p = {}
    with open(os.path.join(D, f"sim.trait{t}.sumstats.tsv")) as f:
        next(f)
        for l in f:
            r = l.rstrip("\n").split("\t"); p[r[8]] = r[7]
    return p
P1, P2, P3 = simp(1), simp(2), simp(3)
ids = [r[1] for r in synbim]
pos = {r[1]: r for r in synbim}
def jitter(p):
    if p == "NA": return "NA"
    v = float(p) * math.exp(rng.gauss(0, 1.0))
    return f"{min(v, 1.0):.4g}"
# s1: trait 1, every variant, PLINK-like columns, spaces
rows = []
for i, s in enumerate(ids):
    b = pos[s]
    rows.append([b[0], s, b[3], b[4], f"{rng.gauss(0, 0.1):.4f}", f"{rng.uniform(0.01, 0.2):.4f}", P1[s]])
write("s1.txt", ["CHR", "SNP", "BP", "A1", "BETA", "SE", "P"], rows, sep=" ")
# s1r: a replication of trait 1 (p-values jittered), half the variants, other column names
rows = [[s, jitter(P1[s]), pos[s][4], f"{rng.uniform(0.05, 0.5):.3f}"] for s in ids if rng.random() < 0.5]
write("s1r.txt", ["ID", "PVAL", "A1", "FRQ"], rows)
# s2: trait 2, tab-separated, a column P that is not the p-value one wants, PVAL the right one
rows = [[pos[s][0], s, P2[s], jitter(P2[s]), f"{rng.gauss(0, 0.1):.4f}", rng.choice(["gene" + str(rng.randint(1, 40)), "intergenic", "x"])] for s in ids]
write("s2.txt", ["CHR", "SNP", "PVAL", "P", "BETA", "NOTE"], rows)
# s3: trait 3, a subset, with the hard parts: names not in the panel, NA and '.' p-values,
# lines with too few fields, the same variant on two lines, blank lines, leading spaces,
# p written as 1E-5, 0 and 1e-400, a column SNP and a column ID with other names
rows = []
for s in ids:
    if rng.random() < 0.6:
        p = P3[s]
        u = rng.random()
        if u < 0.01: p = "NA"
        elif u < 0.015: p = "."
        elif u < 0.02 and p != "NA": p = f"{float(p):.3E}"
        rows.append([s, "alt_" + s, p, pos[s][4], rng.choice(["a", "bb", "ccc,dd", "e"])])
        if rng.random() < 0.01:
            rows.append([s, "dup_" + s, jitter(P3[s]), pos[s][4], "dup"])
for k in range(8):
    rows.insert(rng.randrange(len(rows)), [f"notin{k}", f"alt_notin{k}", rng.choice(["1e-9", "2e-6", "0.003", "1e-12"]), "A", "miss"])
rows.insert(10, ["s1500", "alt_s1500"])  # too few fields: skipped
rows.insert(20, ["s1501"])
top = sorted(ids[2600:2700], key=lambda s: float(P3[s]) if P3[s] != "NA" else 1)[:4]
for s in top:
    rows.append([s, "z_" + s, rng.choice(["0", "1e-400", "0.0"]), pos[s][4], "zero"])
with open(os.path.join(D, "s3.txt"), "w") as f:
    f.write("  SNP ID P A1 TAG\n")
    for i, r in enumerate(rows):
        if i % 97 == 5: f.write("\n")
        f.write(("  " if i % 13 == 0 else "") + " ".join(r) + "\n")
# s3crlf: s3 with CRLF line ends
with open(os.path.join(D, "s3.txt"), "rb") as f, open(os.path.join(D, "s3crlf.txt"), "wb") as g:
    g.write(f.read().replace(b"\n", b"\r\n"))
# s4: many exact ties among strong p-values, and p-values of 0 (index order by panel)
rows = []
for s in ids:
    p = P2[s]
    if p != "NA" and float(p) < 1e-3:
        p = rng.choice(["1e-5", "1e-5", "0", "1e-400"])
    rows.append([s, p])
write("s4.txt", ["SNP", "P"], rows)
# s5: a small table with both SNP and MARKER and two p columns P and P_BOLT
rows = [[s, "m" + s, P1[s], jitter(P1[s])] for s in ids[:2500] if rng.random() < 0.7]
write("s5.txt", ["MARKER", "SNP", "P_BOLT", "P"], rows)
# error inputs
rows = [[s, P1[s]] for s in ids[:300]]
r2 = [list(r) for r in rows]; r2[150][1] = "-0.001"
write("neg.txt", ["SNP", "P"], r2)
r2 = [list(r) for r in rows]; r2[160][1] = "1.5"
write("gt1.txt", ["SNP", "P"], r2)
open(os.path.join(D, "empty.txt"), "w").close()
write("nop.txt", ["SNP", "PV"], rows)
write("dupcol.txt", ["SNP", "P", "P"], [r + [r[1]] for r in rows])
write("onlyhdr.txt", ["SNP", "P"], [])
with gzip.GzipFile(os.path.join(D, "s1.txt.gz"), "wb", mtime=0) as f:
    f.write(open(os.path.join(D, "s1.txt"), "rb").read())
with open(os.path.join(D, "ranges.txt"), "w") as f:
    f.write("2 1000 200000 R1\n2 500000 900000 R2\n5 1 400000 R3\n11 100000 300000 R4\n")
# weak: nothing below 1e-4 (no significant clump)
write("weak.txt", ["SNP", "P"], [[s, f"{max(float(P1[s]) if P1[s] != 'NA' else 1, 0.002):.4g}"] for s in ids])

# ---- summary statistics on the public windows ---------------------------------------------
for name, seed in (("eur9", 11), ("eur16", 12)):
    bim, x = read_bed(name)
    for t in (1, 2):
        y = trait(x, 4, 0.15 if t == 1 else 0.08, seed * 10 + t)
        p = pvals(x, y)
        rows = []
        for b, pv in zip(bim, p):
            rows.append([b[1], b[0], b[3], b[4], b[5], pv, f"{rng.uniform(-0.2, 0.2):.3f}", rng.choice(["coding", "intron", "utr", "x"])])
        rng.shuffle(rows)  # the order of the file is not the order of the panel
        write(f"{name}_t{t}.txt", ["SNP", "CHR", "BP", "A1", "A2", "P", "BETA", "FUNC"], rows, sep=" " if t == 1 else "\t")

# ---- many traits: tables for `plink_fast clump` ------------------------------------------
def mt(name, traits, cols=("id", "rsid", "pval")):
    with open(os.path.join(D, name), "w") as f:
        f.write("\t".join(cols) + "\n")
        for tid, rows in traits:
            for s, p in rows:
                f.write(f"{tid}\t{s}\t{p}\n")
def subset(P, frac):
    return [(s, P[s]) for s in ids if rng.random() < frac]
mt("mt1.tsv", [("tA", subset(P1, 1.0)), ("tB", subset(P2, 0.8)), ("tC", subset(P3, 0.5)),
               ("tD", [(s, P1[s]) for s in ids[:50]])])
weird = subset(P2, 0.5); weird[30] = (weird[30][0], "-0.5")
gt = subset(P3, 0.5); gt[40] = (gt[40][0], "2")
mt("mt2.tsv", [("z9", subset(P3, 0.9)), ("neg", weird), ("a1", subset(P1, 0.3)),
               ("gt", gt), ("none", [("notin1", "1e-8"), ("notin2", "1e-3")]),
               ("weak", [(s, "0.2") for s in ids[:200]]), ("zero", [(s, "0" if P2[s] != "NA" and float(P2[s]) < 1e-4 else P2[s]) for s in ids])])
# interleaved rows of two traits, other column names
rowsA, rowsB = subset(P1, 0.7), subset(P3, 0.7)
with open(os.path.join(D, "mt3.tsv"), "w") as f:
    f.write("snp\tpheno\tp\textra\n")
    for k in range(max(len(rowsA), len(rowsB))):
        if k < len(rowsB): f.write(f"{rowsB[k][0]}\tsecond\t{rowsB[k][1]}\tq\n")
        if k < len(rowsA): f.write(f"{rowsA[k][0]}\tfirst\t{rowsA[k][1]}\tq\n")

# ---- the calls -------------------------------------------------------------------------------
calls = []
def add(name, args, kind="plink"):
    assert all(name != c[0] for c in calls), name
    calls.append((name, kind, args))

syn = "--bfile d/syn"
# targeted calls
add("t_files_comma", f"{syn} --clump d/s1.txt,d/s2.txt --clump-p1 1e-4")
add("t_files_space", f"{syn} --clump d/s1.txt d/s2.txt --clump-p1 1e-4")
add("t_files_three", f"{syn} --clump d/s1.txt d/s2.txt d/s4.txt --clump-p1 1e-3 --clump-p2 0.05")
add("t_files_comma_space", f"{syn} --clump d/s1.txt, d/s2.txt --clump-p1 1e-4")
add("t_files_same_twice", f"{syn} --clump d/s1.txt d/s1.txt --clump-p1 1e-4")
add("t_files_same_twice_verbose", f"{syn} --clump d/s1.txt,d/s1.txt --clump-verbose --clump-p1 1e-4")
add("t_p2_only", f"{syn} --clump d/s1.txt --clump-p2 0.05")
add("t_p2_eq_p1", f"{syn} --clump d/s1.txt --clump-p1 0.001 --clump-p2 0.001")
add("t_p2_below_p1", f"{syn} --clump d/s1.txt --clump-p1 1 --clump-p2 0.05")
add("t_p2_before_p1", f"{syn} --clump d/s1.txt --clump-p2 0.2 --clump-p1 0.01")
add("t_p2_gt1", f"{syn} --clump d/s1.txt --clump-p2 1.5")
add("t_p2_one", f"{syn} --clump d/s1.txt --clump-p1 0.5 --clump-p2 1 --clump-r2 0.3")
add("t_p2_default_below_p1", f"{syn} --clump d/s1.txt --clump-p1 0.05")
add("t_p2_text", f"{syn} --clump d/s1.txt --clump-p2 abc")
add("t_field_pval", f"{syn} --clump d/s2.txt --clump-field PVAL")
add("t_field_two", f"{syn} --clump d/s2.txt --clump-field PVAL P")
add("t_field_two_rev", f"{syn} --clump d/s2.txt --clump-field P PVAL")
add("t_field_comma_one_name", f"{syn} --clump d/s2.txt --clump-field P,PVAL")
add("t_field_missing", f"{syn} --clump d/s1.txt --clump-field PVAL")
add("t_field_across_files", f"{syn} --clump d/s1.txt d/s1r.txt --clump-field PVAL P --clump-snp-field ID SNP")
add("t_snpfield_id", f"{syn} --clump d/s3.txt --clump-snp-field ID")
add("t_snpfield_pref", f"{syn} --clump d/s5.txt --clump-snp-field SNP MARKER --clump-field P_BOLT P")
add("t_snpfield_pref_rev", f"{syn} --clump d/s5.txt --clump-snp-field MARKER SNP --clump-field P P_BOLT --clump-p1 0.01")
add("t_snpfield_missing", f"{syn} --clump d/s1.txt --clump-snp-field RSID")
add("t_field_dup_with_snp", f"{syn} --clump d/s1.txt --clump-snp-field SNP --clump-field SNP")
add("t_annot_dup_field", f"{syn} --clump d/s1.txt --clump-verbose --clump-annotate P")
add("t_index_first_one_file", f"{syn} --clump d/s1.txt --clump-index-first")
add("t_index_first", f"{syn} --clump d/s1.txt d/s2.txt --clump-index-first --clump-p1 1e-3")
add("t_index_first_verbose", f"{syn} --clump d/s2.txt d/s1.txt --clump-index-first --clump-verbose --clump-field P")
add("t_replicate", f"{syn} --clump d/s1.txt d/s1r.txt --clump-field P PVAL --clump-snp-field SNP ID --clump-replicate --clump-p1 1e-3")
add("t_replicate_one_file", f"{syn} --clump d/s1.txt --clump-replicate")
add("t_replicate_best", f"{syn} --clump d/s1.txt d/s2.txt --clump-index-first --clump-best --clump-replicate")
add("t_overlap", f"{syn} --clump d/s1.txt --clump-allow-overlap --clump-p1 0.01 --clump-r2 0.2")
add("t_overlap_verbose", f"{syn} --clump d/s1.txt --clump-allow-overlap --clump-verbose --clump-p1 0.001 --clump-r2 0.3")
add("t_overlap_best", f"{syn} --clump d/s1.txt --clump-allow-overlap --clump-best --clump-p1 0.001")
add("t_verbose", f"{syn} --clump d/s1.txt --clump-verbose")
add("t_verbose_missing_top", f"{syn} --clump d/s3.txt --clump-verbose --clump-p1 1e-3")
add("t_missing_top_plain", f"{syn} --clump d/s3.txt --clump-p1 1e-3")
add("t_best", f"{syn} --clump d/s1.txt --clump-best")
add("t_best_two_files_no_first", f"{syn} --clump d/s1.txt d/s2.txt --clump-best")
add("t_best_three_files", f"{syn} --clump d/s1.txt d/s2.txt d/s4.txt --clump-best --clump-index-first")
add("t_best_annot", f"{syn} --clump d/s1.txt --clump-best --clump-annotate BETA,A1")
add("t_best_annot_two", f"{syn} --clump d/s2.txt d/s1.txt --clump-best --clump-index-first --clump-annotate BETA --clump-field P")
add("t_annot_no_verbose", f"{syn} --clump d/s1.txt --clump-annotate BETA")
add("t_annot_space", f"{syn} --clump d/s1.txt --clump-verbose --clump-annotate BETA SE A1")
add("t_annot_comma", f"{syn} --clump d/s1.txt --clump-verbose --clump-annotate BETA,SE,A1")
add("t_annot_missing_one_of_two", f"{syn} --clump d/s1.txt d/s2.txt --clump-verbose --clump-annotate BETA NOTE")
add("t_annot_text", f"{syn} --clump d/s3.txt --clump-verbose --clump-annotate TAG A1 --clump-p1 1e-3")
add("t_verbose_best_annot", f"{syn} --clump d/s1.txt --clump-verbose --clump-best --clump-annotate SE")
add("t_ties_zero", f"{syn} --clump d/s4.txt --clump-p1 1e-4 --clump-p2 0.01 --clump-verbose")
add("t_ties_zero_overlap", f"{syn} --clump d/s4.txt --clump-allow-overlap --clump-best")
add("t_crlf", f"{syn} --clump d/s3crlf.txt d/s1.txt --clump-verbose --clump-p1 1e-3")
add("t_kb_large", f"{syn} --clump d/s1.txt d/s1r.txt --clump-snp-field SNP ID --clump-field P PVAL --clump-kb 5000 --clump-r2 0.05")
add("t_r2_zero", f"{syn} --clump d/s1.txt --clump-r2 0 --clump-kb 50 --clump-verbose")
add("t_weak", f"{syn} --clump d/weak.txt d/s1r.txt --clump-snp-field SNP ID --clump-field P PVAL --clump-index-first")
add("t_weak_verbose", f"{syn} --clump d/weak.txt --clump-verbose")
add("t_onlyhdr_with", f"{syn} --clump d/s1.txt,d/onlyhdr.txt --clump-p2 0.05")
add("e_neg", f"{syn} --clump d/s1.txt d/neg.txt --clump-verbose")
add("e_gt1", f"{syn} --clump d/gt1.txt --clump-p1 0.5 --clump-p2 0.6 --clump-best")
add("e_gt1_b", f"{syn} --clump d/s1.txt d/gt1.txt --clump-p2 0.06")
add("e_empty", f"{syn} --clump d/s1.txt d/empty.txt --clump-p2 0.05")
add("e_nop", f"{syn} --clump d/nop.txt --clump-field P PVAL")
add("e_dupcol", f"{syn} --clump d/s1.txt d/dupcol.txt --clump-verbose")
add("e_nofile", f"{syn} --clump d/s1.txt d/nothere.txt --clump-verbose")
add("e_dup_bim", "--bfile d/syndup --clump d/s1.txt --clump-verbose")
add("e_twice_flag", f"{syn} --clump d/s1.txt --clump-verbose --clump-verbose")
add("e_verbose_arg", f"{syn} --clump d/s1.txt --clump-verbose yes")
add("e_field_noarg", f"{syn} --clump d/s1.txt --clump-field")
add("e_best_without_clump", f"{syn} --clump-best --r2")
add("r_gz_opts", f"{syn} --clump d/s1.txt.gz --clump-verbose")
add("r_range", f"{syn} --clump d/s1.txt --clump-range d/ranges.txt")
add("r_range_border", f"{syn} --clump d/s1.txt --clump-verbose --clump-range d/ranges.txt --clump-range-border 20")
add("t_annot_absent", f"{syn} --clump d/s1.txt --clump-verbose --clump-annotate NOTHERE")
add("t_annot_absent_two", f"{syn} --clump d/s1.txt --clump-best --clump-annotate NOTHERE,BETA")
add("t_eur_verbose_annot", "--bfile d/eur16 --clump d/eur16_t1.txt d/eur16_t2.txt --clump-verbose --clump-annotate FUNC BETA --clump-p1 1e-3 --clump-r2 0.2")
add("t_eur_best", "--bfile d/eur9 --clump d/eur9_t1.txt --clump-best --clump-annotate A2 --clump-p1 1e-3 --clump-r2 0.1")
add("t_eur_replicate", "--bfile d/eur9 --clump d/eur9_t1.txt,d/eur9_t2.txt --clump-replicate --clump-p1 0.01 --clump-p2 0.2 --clump-r2 0.1")

# random calls: option sets drawn with the seed
pools = {
    "syn": {"bfile": "d/syn", "files": ["s1.txt", "s2.txt", "s3.txt", "s1r.txt", "s4.txt", "s5.txt"]},
    "eur9": {"bfile": "d/eur9", "files": ["eur9_t1.txt", "eur9_t2.txt"]},
    "eur16": {"bfile": "d/eur16", "files": ["eur16_t1.txt", "eur16_t2.txt"]},
}
hdr = {"s1.txt": "CHR SNP BP A1 BETA SE P", "s1r.txt": "ID PVAL A1 FRQ", "s2.txt": "CHR SNP PVAL P BETA NOTE",
       "s3.txt": "SNP ID P A1 TAG", "s4.txt": "SNP P", "s5.txt": "MARKER SNP P_BOLT P"}
for f in pools["eur9"]["files"] + pools["eur16"]["files"]:
    hdr[f] = "SNP CHR BP A1 A2 P BETA FUNC"
opt_names = ["p2", "field", "snpfield", "index_first", "replicate", "overlap", "verbose", "best", "annotate"]
for k in range(300):
    panel = rng.choice(["syn"] * 4 + ["eur9", "eur16"])
    pool = pools[panel]
    nfiles = rng.choice([1, 1, 2, 2, 3]) if panel == "syn" else rng.choice([1, 2])
    files = rng.sample(pool["files"], nfiles)
    a = [f"--bfile {pool['bfile']}"]
    sep = rng.choice([",", " "])
    a.append("--clump " + sep.join("d/" + f for f in files))
    p1 = rng.choice([None, 1e-4, 1e-3, 0.01, 5e-8, 0.05])
    if p1 is not None: a.append(f"--clump-p1 {p1:g}")
    p1v = 1e-4 if p1 is None else p1
    chosen = [o for o in opt_names if rng.random() < 0.35]
    if k < 9:  # each option alone once on syn-like settings
        chosen = [opt_names[k]]
    if rng.random() < 0.5: a.append(f"--clump-r2 {rng.choice([0.05, 0.1, 0.2, 0.5, 0.8])}")
    if rng.random() < 0.4: a.append(f"--clump-kb {rng.choice([25, 100, 250, 500, 2000])}")
    heads = set(); [heads.update(hdr[f].split()) for f in files]
    if "p2" in chosen:
        a.append(f"--clump-p2 {max(p1v, rng.choice([0.001, 0.01, 0.05, 0.2, 1.0])):g}")
    fieldnames = ["P"]
    if "field" in chosen or any("P" not in hdr[f].split() for f in files):
        cands = [c for c in ["P", "PVAL", "P_BOLT"] if c in heads]
        rng.shuffle(cands)
        fieldnames = cands
        a.append("--clump-field " + " ".join(cands))
    snpnames = ["SNP"]
    if "snpfield" in chosen or any("SNP" not in hdr[f].split() for f in files):
        cands = [c for c in ["SNP", "ID", "MARKER"] if c in heads]
        rng.shuffle(cands)
        snpnames = cands
        a.append("--clump-snp-field " + " ".join(cands))
    if "index_first" in chosen: a.append("--clump-index-first")
    if "replicate" in chosen and nfiles > 1: a.append("--clump-replicate")
    if "overlap" in chosen: a.append("--clump-allow-overlap")
    if "verbose" in chosen: a.append("--clump-verbose")
    best = "best" in chosen and (nfiles == 1 or (nfiles == 2 and "index_first" in chosen))
    if best: a.append("--clump-best")
    if "annotate" in chosen and ("verbose" in chosen or best):
        cands = [c for c in sorted(heads) if c not in fieldnames and c not in snpnames
                 and all(c in hdr[f].split() for f in files)]
        if cands:
            pick = rng.sample(cands, rng.randint(1, min(3, len(cands))))
            a.append("--clump-annotate " + rng.choice([",", " "]).join(pick))
    rng.shuffle(a[2:])
    add(f"x{k:03d}_{panel}", " ".join(a))

# the many-trait command
add("m_p2_default", "--bfile d/syn --in d/mt1.tsv --clump-p1 1e-3 --clump-r2 0.2 --plink-files pf", "multi")
add("m_p2_005", "--bfile d/syn --in d/mt1.tsv --clump-p1 1e-4 --clump-p2 0.05 --plink-files pf", "multi")
add("m_p2_1", "--bfile d/syn --in d/mt1.tsv --clump-p1 0.01 --clump-p2 1 --clump-r2 0.1 --clump-kb 500 --plink-files pf", "multi")
add("m_p2_eq_p1", "--bfile d/syn --in d/mt1.tsv --clump-p1 0.001 --clump-p2 0.001 --plink-files pf", "multi")
add("m_p2_small", "--bfile d/syn --in d/mt1.tsv --clump-p1 1e-6 --clump-p2 1e-5 --clump-kb 100 --plink-files pf", "multi")
add("m_errors_p2", "--bfile d/syn --in d/mt2.tsv --clump-p1 1e-3 --clump-p2 0.3 --plink-files pf", "multi")
add("m_errors_default", "--bfile d/syn --in d/mt2.tsv --plink-files pf", "multi")
add("m_cols_p2", "--bfile d/syn --in d/mt3.tsv --id-col pheno --snp-col snp --p-col p --clump-p2 0.02 --clump-r2 0.3 --plink-files pf", "multi")
add("m_cols_p2_kb", "--bfile d/syn --in d/mt3.tsv --id-col pheno --snp-col snp --p-col p --clump-p1 5e-8 --clump-p2 5e-8 --clump-kb 1000 --plink-files pf", "multi")
add("m_p2_below_p1", "--bfile d/syn --in d/mt1.tsv --clump-p1 0.1 --clump-p2 0.05 --plink-files pf", "multi")
add("m_p2_nofiles", "--bfile d/syn --in d/mt1.tsv --clump-p1 1e-3 --clump-p2 0.2", "multi")
add("m_p2_order", "--bfile d/syn --clump-p2 0.04 --in d/mt1.tsv --clump-p1 2e-4 --plink-files pf", "multi")

with open(os.path.join(HERE, "calls.tsv"), "w") as f:
    f.write("name\tkind\targs\n")
    for c in calls:
        f.write("\t".join(c) + "\n")
print(len(calls), "calls")
