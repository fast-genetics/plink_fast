#!/usr/bin/env python3
"""Held-out set for the plink2 command of plink_fast (--r-unphased ... ref-based, and `ld`).

  PLINK2=path/to/plink2 EUR=path/to/EUR python3 gen/make_set.py

Makes data/ (the filesets and the lists), calls.tsv (the calls) in the current directory.
Synthetic data from simulate.py of the port-tool skill and from plink2 --dummy, and windows
of the public 1000 Genomes phase 3 European panel (EUR, cut with plink2). Seeded.
"""
import os, random, subprocess, sys, shutil
import numpy as np

SEED = 20261209
PLINK2 = os.environ["PLINK2"]
EUR = os.environ["EUR"]
D = "data"
os.makedirs(D, exist_ok=True)
rng = random.Random(SEED)
nrng = np.random.default_rng(SEED)


def sh(*a, **k):
    r = subprocess.run(list(a), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, **k)
    if r.returncode != 0:
        sys.exit("failed: %s" % " ".join(a))


# ---------------------------------------------------------------- reading and writing filesets
def read_bed(prefix):
    bim = [l.rstrip("\n").split("\t") for l in open(prefix + ".bim")]
    fam = [l.rstrip("\n").split() for l in open(prefix + ".fam")]
    n, m = len(fam), len(bim)
    nb = (n + 3) // 4
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8)
    assert raw[0] == 0x6C and raw[1] == 0x1B and raw[2] == 1
    raw = raw[3:].reshape(m, nb)
    g = np.zeros((m, nb * 4), dtype=np.uint8)
    for k in range(4):
        g[:, k::4] = (raw >> (2 * k)) & 3
    return bim, fam, g[:, :n].copy()


def write_bed(prefix, bim, fam, g):
    m, n = g.shape
    assert m == len(bim) and n == len(fam)
    nb = (n + 3) // 4
    pad = np.zeros((m, nb * 4), dtype=np.uint8)
    pad[:, :n] = g
    raw = np.zeros((m, nb), dtype=np.uint8)
    for k in range(4):
        raw |= (pad[:, k::4] << (2 * k)).astype(np.uint8)
    with open(prefix + ".bed", "wb") as f:
        f.write(bytes([0x6C, 0x1B, 1]))
        f.write(raw.tobytes())
    with open(prefix + ".bim", "w") as f:
        for r in bim:
            f.write("\t".join(r) + "\n")
    with open(prefix + ".fam", "w") as f:
        for r in fam:
            f.write(" ".join(r) + "\n")


HOM1, MISS, HET, HOM2 = 0, 1, 2, 3

# ---------------------------------------------------------------- synthetic cohorts
sim = os.path.join(os.path.dirname(os.path.abspath(__file__)), "simulate.py")
if not os.path.exists(D + "/simA.bed"):
    sh(sys.executable, sim, "--n", "300", "--m", "3000", "--k", "2", "--fst", "0.02", "--ld", "0.98",
       "--founders", "100", "--related", "0.2", "--missing", "0.01", "--spacing", "50",
       "--seed", str(SEED), "--out", D + "/simA")
if not os.path.exists(D + "/simB.bed"):
    sh(sys.executable, sim, "--n", "203", "--m", "2000", "--k", "3", "--fst", "0.05",
       "--spectrum", "sequencing", "--related", "0.3", "--missing", "0.03", "--spacing", "7",
       "--seed", str(SEED + 1), "--out", D + "/simB")
if not os.path.exists(D + "/dummy.bed"):
    sh(PLINK2, "--dummy", "121", "900", "0.02,0.0,0.1", "acgt", "--seed", str(SEED),
       "--make-bed", "--out", D + "/dummy", "--threads", "1")

bimA, famA, gA = read_bed(D + "/simA")

# multi: three chromosomes, ties in position, long alleles
multi_bim = []
blocks = [("1", 0, 1200), ("2", 1200, 2200), ("5", 2200, 3000)]
for c, a, b in blocks:
    pos = 10000 + rng.randint(0, 5000)
    for i in range(a, b):
        r = list(bimA[i])
        r[0] = c
        if i not in (a + 10, a + 400, a + 401):        # ties: the same position as the variant before
            pos += rng.randint(1, 120)
        r[3] = str(pos)
        if i % 97 == 3:
            r[4], r[5] = "ACGT", "A"
        multi_bim.append(r)
g = gA.copy()
fam = [list(r) for r in famA]
# special variants on chr1
n = g.shape[1]
founders = [i for i, r in enumerate(fam) if r[2] == "0" and r[3] == "0"]
nonf = [i for i in range(n) if i not in founders]
g[5, :] = MISS                                          # no call at all
g[6, :] = HOM2                                          # monomorphic
g[7, :] = HOM2; g[7, founders[:3]] = HET                # three founders carry one copy
g[8, :] = MISS; g[8, founders[0]] = HET                 # called in one founder only
g[9, :] = HOM2; g[9, founders] = MISS; g[9, nonf[:5]] = HET   # called only in nonfounders
g[13, :] = g[12, :]                                     # r = 1
g[14, :] = g[12, :].copy(); sw = g[14, :]
g14 = sw.copy(); g14[sw == HOM1] = HOM2; g14[sw == HOM2] = HOM1; g[14, :] = g14   # r = -1
g[15, :] = HET                                           # every one heterozygous: variance 0
write_bed(D + "/multi", multi_bim, fam, g)

# withsex: multi plus X, Y, XY and MT variants at the end, and chromosome 0 at the start
sex_bim, sex_rows = [], []
for c, k in (("23", 60), ("24", 10), ("25", 20), ("26", 5)):
    pos = 1000
    for j in range(k):
        pos += rng.randint(5, 500)
        sex_bim.append([c, "%s_%d" % ("xymt"[["23", "24", "25", "26"].index(c)], j), "0", str(pos), "A", "G"])
        sex_rows.append(g[100 + j + int(c) * 3, :])
zero_bim = [["0", "un%d" % j, "0", str(100 + j), "C", "T"] for j in range(8)]
write_bed(D + "/withsex", zero_bim + multi_bim + sex_bim, fam,
          np.vstack([g[200:208, :], g, np.array(sex_rows)]))

# chrnames: chromosome codes written as chr1, chr2, chr5
write_bed(D + "/chrnames", [["chr" + r[0]] + r[1:] for r in multi_bim], fam, g)

# dupnames: two pairs of variants with one name, and a name used on two chromosomes
dup = [list(r) for r in multi_bim]
dup[21][1] = dup[20][1]
dup[700][1] = dup[702][1]
dup[1500][1] = dup[30][1]
write_bed(D + "/dupnames", dup, fam, g)

# unsorted: two positions of chromosome 2 swapped
uns = [list(r) for r in multi_bim]
uns[1300][3], uns[1301][3] = uns[1301][3], uns[1300][3]
write_bed(D + "/unsorted", uns, fam, g)

# split: chromosome 1, then 2, then 1 again
spl = [list(r) for r in multi_bim]
for i in range(1100, 1200):
    spl[i][0] = "2"
for i in range(1200, 1250):
    spl[i][0] = "1"; spl[i][3] = str(10 ** 7 + i)
write_bed(D + "/split", spl, fam, g)

# fam variants
famnf = [list(r) for r in fam]
for i, r in enumerate(famnf):
    if i > 0:
        r[2] = fam[0][1]; r[0] = fam[0][0]
write_bed(D + "/onefounder", multi_bim, famnf, g)
famghost = [list(r) for r in fam]
for i, r in enumerate(famghost):
    if i % 3 == 0:
        r[2] = "ghost%d" % i                            # a father who is not in the fileset
write_bed(D + "/ghostparents", multi_bim, famghost, g)
famord = [list(r) for r in fam]                         # samples in another order
perm = list(range(n)); rng.shuffle(perm)
write_bed(D + "/shuffled", multi_bim, [famord[i] for i in perm], g[:, perm])
write_bed(D + "/onesample", multi_bim[:300], [["f", "s", "0", "0", "1", "-9"]], g[:300, :1])
write_bed(D + "/twosample", multi_bim[:300], [list(r) for r in fam[:2]], g[:300, :2])

# small n, not a multiple of 4; mafgrid: allele counts by design among 50 founders
# (variant k has k copies of the second allele, some with missing calls)
gb = []
mbim = []
nn = 53
fam_g = [["g", "i%d" % i, "0", "0", "0", "-9"] for i in range(50)] + \
        [["g", "c%d" % i, "i0", "i1", "0", "-9"] for i in range(3)]
pos = 500
for k in range(0, 101):
    for miss in (0, 1, 3):
        row = np.full(nn, HOM1, dtype=np.uint8)
        c = k
        j = 0
        while c >= 2 and j < 50:
            row[j] = HOM2; c -= 2; j += 1
        if c == 1 and j < 50:
            row[j] = HET; j += 1
        if miss:
            row[50 - miss:50] = MISS
        row[50:] = HET
        gb.append(row)
        pos += 10
        mbim.append(["3", "k%d_m%d" % (k, miss), "0", str(pos), "T", "G"])
write_bed(D + "/mafgrid", mbim, fam_g, np.array(gb))

# a large window for the sequential path of `ld` (more than 4,000 variants)
bigrows = np.vstack([g, g[:1700, :]])
bigbim = []
pos = 1000
for i in range(bigrows.shape[0]):
    pos += 13
    bigbim.append(["4", "b%d" % i, "0", str(pos), "A", "C"])
write_bed(D + "/big", bigbim, fam, bigrows)

# broken filesets
shutil.copy(D + "/multi.bed", D + "/bim5.bed"); shutil.copy(D + "/multi.fam", D + "/bim5.fam")
open(D + "/bim5.bim", "w").writelines("\t".join([r[0], r[1], r[3], r[4], r[5]]) + "\n" for r in multi_bim)
shutil.copy(D + "/multi.bed", D + "/badpos.bed"); shutil.copy(D + "/multi.fam", D + "/badpos.fam")
bp = [list(r) for r in multi_bim]; bp[1700][3] = "12x4"
open(D + "/badpos.bim", "w").writelines("\t".join(r) + "\n" for r in bp)
shutil.copy(D + "/multi.bim", D + "/trunc.bim"); shutil.copy(D + "/multi.fam", D + "/trunc.fam")
data = open(D + "/multi.bed", "rb").read()
open(D + "/trunc.bed", "wb").write(data[:len(data) - 777])
shutil.copy(D + "/multi.bim", D + "/smajor.bim"); shutil.copy(D + "/multi.fam", D + "/smajor.fam")
open(D + "/smajor.bed", "wb").write(bytes([0x6C, 0x1B, 0]) + data[3:])
shutil.copy(D + "/multi.bed", D + "/hdr.bed"); shutil.copy(D + "/multi.fam", D + "/hdr.fam")
open(D + "/hdr.bim", "w").write("#CHROM\tID\tCM\tPOS\tALT\tREF\n" + open(D + "/multi.bim").read())
shutil.copy(D + "/multi.bed", D + "/nofam.bed"); shutil.copy(D + "/multi.bim", D + "/nofam.bim")
shutil.copy(D + "/multi.bed", D + "/badfam.bed"); shutil.copy(D + "/multi.bim", D + "/badfam.bim")
open(D + "/badfam.fam", "w").writelines(" ".join(r[:4]) + "\n" for r in fam)

# ---------------------------------------------------------------- public windows (1000 Genomes EUR)
def cut(name, *a):
    if not os.path.exists(D + "/%s.bed" % name):
        sh(PLINK2, "--bfile", EUR, *a, "--make-bed", "--out", D + "/" + name, "--threads", "2")
cut("eur22", "--chr", "22", "--from-bp", "24000000", "--to-bp", "24150000")
cut("eur6", "--chr", "6", "--from-bp", "33000000", "--to-bp", "33090000")
cut("eur1", "--chr", "1", "--from-bp", "155000000", "--to-bp", "155070000")
os.makedirs(D + "/eurchr", exist_ok=True)
for c, a, b in (("19", "45300000", "45500000"), ("21", "40000000", "40200000"), ("3", "50000000", "50150000")):
    cut("eurchr/chr" + c, "--chr", c, "--from-bp", a, "--to-bp", b)

# ---------------------------------------------------------------- lists for --extract
def names(prefix):
    return [l.split("\t")[1] for l in open(D + "/" + prefix + ".bim")]


def wlist(fn, lines, raw=False):
    with open(D + "/" + fn, "wb") as f:
        f.write(lines if raw else "".join(x + "\n" for x in lines).encode())


EXT = {}
for ds in ("multi", "simB", "dummy", "eur22", "eur6", "eur1", "mafgrid", "withsex", "dupnames", "shuffled"):
    nm = names(ds)
    s = sorted(rng.sample(range(len(nm)), min(len(nm), rng.randint(20, 400))))
    wlist("%s.ext1" % ds, [nm[i] for i in s])
    s2 = rng.sample(range(len(nm)), min(len(nm), 150))       # unsorted, with names not in the panel
    wlist("%s.ext2" % ds, [nm[i] for i in s2] + ["notthere%d" % i for i in range(5)])
    EXT[ds] = ["%s.ext1" % ds, "%s.ext2" % ds]
nm = names("multi")
wlist("multi.bom", b"\xef\xbb\xbf" + "".join(x + "\n" for x in nm[:200:3]).encode(), raw=True)
wlist("multi.crlf", "".join(x + "\r\n" for x in nm[1200:1400:2]).encode(), raw=True)
wlist("multi.oneline", (" ".join(nm[0:100:4]) + "\n").encode(), raw=True)
wlist("multi.tabs", "".join("%s\textra\tcols\n" % x for x in nm[300:500:5]).encode(), raw=True)
wlist("multi.twice", nm[0:60] + nm[30:90])
wlist("multi.noend", ("\n".join(nm[2200:2300])).encode(), raw=True)
wlist("multi.blank", ("\n\n" + "\n\n".join(nm[1000:1100]) + "\n\n").encode(), raw=True)
wlist("multi.lead", "".join("  %s\n" % x for x in nm[0:50]).encode(), raw=True)
wlist("multi.none", ["absent1", "absent2"])
wlist("multi.empty", [])
wlist("multi.sex", nm[0:40] + ["x_%d" % j for j in range(10)])
wlist("multi.chr0", ["un1", "un2"] + nm[0:30])
wlist("dupnames.dup", [names("dupnames")[20], names("dupnames")[30]] + names("dupnames")[40:80])
wlist("multi.special", nm[0:20])
os.makedirs(D + "/adir", exist_ok=True)

# ---------------------------------------------------------------- calls
calls = []   # (id, kind, args)


def add(cid, args, kind="single"):
    calls.append((cid, kind, args))


GOOD = {"multi": "multi", "simA": "simA", "simB": "simB", "dummy": "dummy", "eur22": "eur22",
        "eur6": "eur6", "eur1": "eur1", "mafgrid": "mafgrid", "shuffled": "shuffled",
        "ghostparents": "ghostparents", "chrnames": "chrnames", "dupnames": "dupnames"}


def chrs_of(ds):
    seen = []
    for l in open(D + "/" + ds + ".bim"):
        c = l.split("\t")[0]
        if not seen or seen[-1] != c:
            seen.append(c)
    return seen


def poss(ds, c):
    return [int(l.split("\t")[3]) for l in open(D + "/" + ds + ".bim") if l.split("\t")[0] == c]


SHAPES = ["square", "square0", "triangle"]
ENCS = ["bin4", "bin"]
MAFS = [None, None, "--maf", "--maf 0.05", "--maf 0.2", "--maf 0", "--maf 0.5", "--maf 0.01",
        "--maf 0.0101", "--maf 1e-3", "--maf 0.33", "--maf .1"]

# random calls
for i in range(150):
    ds = rng.choice(list(GOOD))
    a = ["--bfile", "{D}/" + ds]
    m = rng.choice(MAFS)
    if m:
        a += m.split()
    cs = [c for c in chrs_of(ds)]
    w = rng.random()
    if w < 0.45:
        c = rng.choice(cs)
        p = poss(ds, c)
        lo = rng.randrange(len(p))
        hi = min(len(p) - 1, lo + rng.randint(0, 600))
        f, t = p[lo], p[hi]
        if rng.random() < 0.3:
            f -= rng.randint(0, 3)
        if rng.random() < 0.3:
            t += rng.randint(0, 3)
        a += ["--chr", c]
        r = rng.random()
        if r < 0.7:
            a += ["--from-bp", str(f), "--to-bp", str(t)]
        elif r < 0.85:
            a += ["--from-bp", str(f)]
        else:
            a += ["--to-bp", str(t)]
    elif w < 0.6 and len(cs) > 1:
        a += ["--chr", ",".join(rng.sample(cs, 2))]
    elif w < 0.65 and ds in ("multi", "dupnames", "shuffled", "ghostparents"):
        a += ["--chr", rng.choice(["1-2", "2,5", "1 5", "5"])]
    if ds in EXT and rng.random() < 0.35:
        e = rng.choice(EXT[ds] + ["both"])
        a += ["--extract"] + (["{D}/" + x for x in EXT[ds]] if e == "both" else ["{D}/" + e])
        if "--from-bp" in a or "--to-bp" in a:
            a += ["--force-intersect"]
    shape = rng.choice(SHAPES + [None])
    enc = rng.choice(ENCS)
    mods = [x for x in (shape, enc, "ref-based") if x]
    rng.shuffle(mods)
    a += ["--r-unphased"] + mods
    if rng.random() < 0.5:                                 # options after the command
        k = a.index("--r-unphased")
        cmd = a[k:]
        rest = a[:k]
        a = cmd + rest
    add("r%03d_%s" % (i, ds), a)

# chosen calls
E = "{D}/"
R = ["--r-unphased", "square", "bin4", "ref-based"]
add("special_square", ["--bfile", E + "multi", "--chr", "1", "--to-bp", str(poss("multi", "1")[40])] + R)
add("special_bin", ["--bfile", E + "multi", "--extract", E + "multi.special", "--r-unphased", "bin", "ref-based"])
add("special_triangle_maf", ["--bfile", E + "multi", "--extract", E + "multi.special", "--maf", "0.01", "--r-unphased", "triangle", "bin", "ref-based"])
add("special_maf0", ["--bfile", E + "multi", "--extract", E + "multi.special", "--maf", "0"] + R)
for t in ("0.01", "0.02", "0.03", "0.05", "0.0505", "0.1", "0.25", "0.5", "0.495", "0.49"):
    add("mafgrid_%s" % t, ["--bfile", E + "mafgrid", "--maf", t, "--r-unphased", "bin", "square0", "ref-based"])
add("mafgrid_bare", ["--bfile", E + "mafgrid", "--maf"] + R)
add("mafgrid_none", ["--bfile", E + "mafgrid"] + R)
add("maf_above_half", ["--bfile", E + "multi", "--maf", "0.6"] + R)
add("maf_one", ["--bfile", E + "multi", "--maf", "1"] + R)
add("maf_neg", ["--bfile", E + "multi", "--maf", "-0.1"] + R)
add("maf_text", ["--bfile", E + "multi", "--maf", "abc"] + R)
add("maf_mode", ["--bfile", E + "multi", "--maf", "0.05", "minor"] + R)
add("maf_twice", ["--bfile", E + "multi", "--maf", "0.05", "--maf", "0.1"] + R)
add("maf_exp", ["--bfile", E + "multi", "--chr", "2", "--maf", "5e-2"] + R)
add("noout", ["--bfile", E + "eur6", "--maf", "0.05"] + R + ["NOOUT"])
add("ext_bom", ["--bfile", E + "multi", "--extract", E + "multi.bom"] + R)
add("ext_crlf", ["--bfile", E + "multi", "--extract", E + "multi.crlf"] + R)
add("ext_oneline", ["--bfile", E + "multi", "--extract", E + "multi.oneline"] + R)
add("ext_tabs", ["--bfile", E + "multi", "--extract", E + "multi.tabs"] + R)
add("ext_twice", ["--bfile", E + "multi", "--extract", E + "multi.twice"] + R)
add("ext_noend", ["--bfile", E + "multi", "--extract", E + "multi.noend"] + R)
add("ext_blank", ["--bfile", E + "multi", "--extract", E + "multi.blank"] + R)
add("ext_lead", ["--bfile", E + "multi", "--extract", E + "multi.lead"] + R)
add("ext_none", ["--bfile", E + "multi", "--extract", E + "multi.none"] + R)
add("ext_empty", ["--bfile", E + "multi", "--extract", E + "multi.empty"] + R)
add("ext_missingfile", ["--bfile", E + "multi", "--extract", E + "multi.nosuchfile"] + R)
add("ext_dir", ["--bfile", E + "multi", "--extract", E + "adir"] + R)
add("ext_same_twice", ["--bfile", E + "multi", "--extract", E + "multi.ext1", E + "multi.ext1"] + R)
add("ext_flag_twice", ["--bfile", E + "multi", "--extract", E + "multi.ext1", "--extract", E + "multi.ext2"] + R)
add("ext_window_noforce", ["--bfile", E + "multi", "--extract", E + "multi.ext1", "--chr", "1", "--from-bp", "1", "--to-bp", "90000"] + R)
add("ext_chr_noforce", ["--bfile", E + "multi", "--extract", E + "multi.ext1", "--chr", "1"] + R)
add("ext_window_force", ["--bfile", E + "multi", "--extract", E + "multi.ext1", "--chr", "1", "--from-bp", "1", "--to-bp", "90000", "--force-intersect"] + R)
add("force_alone", ["--bfile", E + "multi", "--force-intersect", "--chr", "2"] + R)
add("ext_dup_panel", ["--bfile", E + "dupnames", "--extract", E + "dupnames.dup"] + R)
add("dup_panel_nofilter", ["--bfile", E + "dupnames", "--chr", "1", "--to-bp", "13000"] + R)
add("dup_panel_all", ["--bfile", E + "dupnames"] + R)
add("sex_chr1", ["--bfile", E + "withsex", "--chr", "1"] + R)
add("sex_chr12", ["--bfile", E + "withsex", "--chr", "1-2", "--maf", "0.1"] + R)
add("sex_extract", ["--bfile", E + "withsex", "--extract", E + "multi.ext1"] + R)
add("sex_extract_x", ["--bfile", E + "withsex", "--extract", E + "multi.sex"] + R)
add("sex_extract_0", ["--bfile", E + "withsex", "--extract", E + "multi.chr0"] + R)
add("sex_all", ["--bfile", E + "withsex"] + R)
add("sex_chrX", ["--bfile", E + "withsex", "--chr", "X"] + R)
add("sex_chr23", ["--bfile", E + "withsex", "--chr", "23"] + R)
add("sex_chr0", ["--bfile", E + "withsex", "--chr", "0"] + R)
add("sex_chr_list", ["--bfile", E + "withsex", "--chr", "5,", "2"] + R)
add("chr_absent", ["--bfile", E + "multi", "--chr", "3"] + R)
add("chr_absent_list", ["--bfile", E + "multi", "--chr", "3,4"] + R)
add("chr_mixed_absent", ["--bfile", E + "multi", "--chr", "2,3"] + R)
add("chr_prefixed_arg", ["--bfile", E + "multi", "--chr", "chr2"] + R)
add("chr_names_panel", ["--bfile", E + "chrnames", "--chr", "2", "--maf", "0.05"] + R)
add("chr_names_window", ["--bfile", E + "chrnames", "--chr", "1", "--from-bp", "12000", "--to-bp", "30000"] + R)
add("chr_range_rev", ["--bfile", E + "multi", "--chr", "5-1"] + R)
add("chr_twice", ["--bfile", E + "multi", "--chr", "1", "--chr", "2"] + R)
add("chr_bad", ["--bfile", E + "multi", "--chr", "foo"] + R)
add("chr_30", ["--bfile", E + "multi", "--chr", "30"] + R)
p2 = poss("multi", "2")
add("win_no_chr", ["--bfile", E + "multi", "--from-bp", str(p2[0]), "--to-bp", str(p2[50])] + R)
add("win_two_chr", ["--bfile", E + "multi", "--chr", "1,2", "--from-bp", str(p2[0]), "--to-bp", str(p2[50])] + R)
add("win_reversed", ["--bfile", E + "multi", "--chr", "2", "--from-bp", str(p2[50]), "--to-bp", str(p2[0])] + R)
add("win_equal", ["--bfile", E + "multi", "--chr", "2", "--from-bp", str(p2[50]), "--to-bp", str(p2[50])] + R)
add("win_one_variant", ["--bfile", E + "multi", "--chr", "2", "--from-bp", str(p2[50]), "--to-bp", str(p2[51] - 1)] + R)
add("win_empty", ["--bfile", E + "multi", "--chr", "2", "--from-bp", "1", "--to-bp", str(p2[0] - 1)] + R)
add("win_beyond", ["--bfile", E + "multi", "--chr", "2", "--from-bp", str(p2[-1] + 1), "--to-bp", str(p2[-1] + 99999)] + R)
add("win_zero", ["--bfile", E + "dummy", "--chr", "1", "--from-bp", "0", "--to-bp", "40"] + R)
add("win_decimal", ["--bfile", E + "multi", "--chr", "2", "--from-bp", "15000.5", "--to-bp", "30000"] + R)
add("win_negative", ["--bfile", E + "multi", "--chr", "2", "--from-bp", "-1", "--to-bp", "30000"] + R)
add("win_huge", ["--bfile", E + "multi", "--chr", "2", "--from-bp", "1", "--to-bp", "4294967296"] + R)
add("win_tie", ["--bfile", E + "multi", "--chr", "1", "--from-bp", multi_bim[10][3], "--to-bp", multi_bim[10][3]] + R)
add("win_tie2", ["--bfile", E + "multi", "--chr", "1", "--from-bp", multi_bim[400][3], "--to-bp", multi_bim[402][3]] + R)
add("win_frombp_twice", ["--bfile", E + "multi", "--chr", "2", "--from-bp", "1", "--from-bp", "2"] + R)
add("unsorted_all", ["--bfile", E + "unsorted"] + R)
add("unsorted_chr2", ["--bfile", E + "unsorted", "--chr", "2"] + R)
add("unsorted_chr1", ["--bfile", E + "unsorted", "--chr", "1", "--maf", "0.2"] + R)
add("unsorted_extract", ["--bfile", E + "unsorted", "--extract", E + "multi.ext1"] + R)
add("unsorted_window", ["--bfile", E + "unsorted", "--chr", "2", "--from-bp", "1", "--to-bp", "99999999"] + R)
add("split_all", ["--bfile", E + "split", "--maf", "0.2"] + R)
add("split_chr2", ["--bfile", E + "split", "--chr", "2", "--maf", "0.2"] + R)
add("split_chr5", ["--bfile", E + "split", "--chr", "5"] + R)
add("onefounder", ["--bfile", E + "onefounder", "--chr", "1", "--to-bp", "20000"] + R)
add("onefounder_maf", ["--bfile", E + "onefounder", "--chr", "1", "--maf", "0.05"] + R)
add("onesample", ["--bfile", E + "onesample"] + R)
add("twosample", ["--bfile", E + "twosample"] + R)
add("twosample_maf", ["--bfile", E + "twosample", "--maf", "0.2", "--r-unphased", "bin", "triangle", "ref-based"])
add("ghost_maf", ["--bfile", E + "ghostparents", "--maf", "0.1", "--chr", "5"] + R)
add("shuffled_all", ["--bfile", E + "shuffled", "--chr", "2", "--maf", "0.05"] + R)
add("bim5", ["--bfile", E + "bim5", "--chr", "1"] + R)
add("badpos", ["--bfile", E + "badpos", "--chr", "1"] + R)
add("badpos_chr2", ["--bfile", E + "badpos", "--chr", "2"] + R)
add("trunc", ["--bfile", E + "trunc", "--chr", "1"] + R)
add("smajor", ["--bfile", E + "smajor", "--chr", "1"] + R)
add("hdr", ["--bfile", E + "hdr", "--chr", "1"] + R)
add("nofam", ["--bfile", E + "nofam"] + R)
add("badfam", ["--bfile", E + "badfam"] + R)
add("nobfile", ["--bfile", E + "nosuchprefix"] + R)
add("no_bfile_flag", ["--chr", "1"] + R)
add("no_refbased", ["--bfile", E + "multi", "--chr", "5", "--r-unphased", "square", "bin4"])
add("text_matrix", ["--bfile", E + "multi", "--chr", "5", "--r-unphased", "square", "ref-based"])
add("zs_matrix", ["--bfile", E + "multi", "--chr", "5", "--r-unphased", "square", "zs", "ref-based"])
add("two_shapes", ["--bfile", E + "multi", "--chr", "5", "--r-unphased", "square", "triangle", "bin4", "ref-based"])
add("two_encs", ["--bfile", E + "multi", "--chr", "5", "--r-unphased", "bin", "bin4", "ref-based"])
add("refbased_twice", ["--bfile", E + "multi", "--chr", "5", "--r-unphased", "bin", "ref-based", "ref-based"])
add("bad_modifier", ["--bfile", E + "multi", "--chr", "5", "--r-unphased", "bin4", "ref-based", "foo"])
add("yes_really", ["--bfile", E + "multi", "--chr", "5", "--r-unphased", "bin4", "ref-based", "yes-really"])
add("cmd_twice", ["--bfile", E + "multi", "--chr", "5"] + R + R[:1] + ["bin", "ref-based"])
add("geno_unported", ["--bfile", E + "multi", "--chr", "5", "--geno", "0.1"] + R)
add("keep_unported", ["--bfile", E + "multi", "--chr", "5", "--keep", E + "multi.fam"] + R)
add("eur22_all_bin", ["--bfile", E + "eur22", "--maf", "0.01", "--r-unphased", "bin", "ref-based"])
add("eur22_nomaf", ["--bfile", E + "eur22", "--chr", "22", "--from-bp", "24000000", "--to-bp", "24030000"] + R)
add("eur6_tri", ["--bfile", E + "eur6", "--maf", "0.001", "--r-unphased", "triangle", "bin4", "ref-based"])
add("eur1_sq0", ["--bfile", E + "eur1", "--maf", "0.05", "--r-unphased", "square0", "bin4", "ref-based"])
add("big_window", ["--bfile", E + "big", "--maf", "0.01", "--chr", "4", "--from-bp", "1000", "--to-bp", "60000"] + R)
add("full_eur_win", ["--bfile", "{EUR}", "--chr", "22", "--from-bp", "30000000", "--to-bp", "30040000", "--maf", "0.01"] + R)
add("full_eur_win_bin", ["--bfile", "{EUR}", "--chr", "7", "--from-bp", "117500000", "--to-bp", "117530000", "--r-unphased", "triangle", "bin", "ref-based"])
add("full_eur_ext", ["--bfile", "{EUR}", "--extract", E + "eur6.ext2", "--maf", "0.05"] + R)

# many regions
def regtable(fn, rows):
    with open(D + "/" + fn, "w") as f:
        f.write("region_id\tchr\tstart\tend\tnote\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


p1 = poss("multi", "1"); p5 = poss("multi", "5")
rowsA = [("a1", 1, p1[0], p1[300]), ("a2", 2, p2[100], p2[500]), ("a3", 5, p5[10], p5[700]),
         ("a4_overlap", 1, p1[250], p1[600]), ("a5_empty", 2, 1, p2[0] - 1), ("a6_absent", 3, 1, 100000),
         ("a7_one", 5, p5[20], p5[20]), ("a8_tie", 1, p1[400], p1[401]), ("a9_whole", 1, 1, 10 ** 9),
         ("a10_two", 2, p2[3], p2[4]), ("a11_special", 1, p1[0], p1[16])]
regtable("regA.tsv", [r + ("x",) for r in rowsA])
add("ldA", ["ld", "--bfile", E + "multi", "--regions", E + "regA.tsv"], "ld")
add("ldA_maf", ["ld", "--bfile", E + "multi", "--regions", E + "regA.tsv", "--maf", "0.05"], "ld")
add("ldA_mafbare", ["ld", "--bfile", E + "multi", "--regions", E + "regA.tsv", "--maf"], "ld")
add("ldA_ext", ["ld", "--bfile", E + "multi", "--regions", E + "regA.tsv", "--extract", E + "multi.ext1"], "ld")
add("ldA_ext2", ["ld", "--bfile", E + "multi", "--regions", E + "regA.tsv", "--extract", E + "multi.ext1", E + "multi.ext2", "--maf", "0.2"], "ld")
add("ldA_ghost", ["ld", "--bfile", E + "ghostparents", "--regions", E + "regA.tsv", "--maf", "0.01"], "ld")
add("ldA_unsorted", ["ld", "--bfile", E + "unsorted", "--regions", E + "regA.tsv"], "ld")
add("ldA_withsex", ["ld", "--bfile", E + "withsex", "--regions", E + "regA.tsv", "--maf", "0.01"], "ld")
add("ldA_chrnames", ["ld", "--bfile", E + "chrnames", "--regions", E + "regA.tsv"], "ld")
rowsC = [("c19a", 19, 45300000, 45340000), ("c19b", 19, 45410000, 45499999), ("c21a", 21, 40000000, 40080000),
         ("c21b", 21, 40100000, 40100500), ("c3a", 3, 50000000, 50060000), ("c22none", 22, 1, 1000000),
         ("c3empty", 3, 1, 1000)]
regtable("regC.tsv", [r + ("x",) for r in rowsC])
add("ldC_chr", ["ld", "--bfile", E + "eurchr/chr{chr}", "--regions", E + "regC.tsv", "--maf", "0.01"], "ld")
add("ldC_chr_nomaf", ["ld", "--bfile", E + "eurchr/chr{chr}", "--regions", E + "regC.tsv"], "ld")
pb = poss("big", "4")
regtable("regBig.tsv", [("big1", 4, pb[0], pb[4400], "x"), ("big2", 4, pb[100], pb[300], "x"), ("big3", 4, pb[3000], pb[-1], "x")])
add("ldBig", ["ld", "--bfile", E + "big", "--regions", E + "regBig.tsv", "--maf", "0.01"], "ld")
regtable("regEur.tsv", [("e22", 22, 30000000, 30040000, "x"), ("e7", 7, 117500000, 117530000, "x"),
                        ("e1", 1, 155000000, 155030000, "x"), ("e2_small", 2, 60000000, 60004000, "x")])
add("ldEur", ["ld", "--bfile", "{EUR}", "--regions", E + "regEur.tsv", "--maf", "0.01"], "ld")
regtable("regMg.tsv", [("m1", 3, 1, 10 ** 6, "x"), ("m2", 3, 600, 1800, "x")])
add("ldMg", ["ld", "--bfile", E + "mafgrid", "--regions", E + "regMg.tsv", "--maf", "0.05"], "ld")
# tables the program must refuse as a whole
regtable("regBadEnd.tsv", [("b1", 1, 20000, 10000, "x")])
add("ldBadEnd", ["ld", "--bfile", E + "multi", "--regions", E + "regBadEnd.tsv"], "ld")
regtable("regDupId.tsv", [("d1", 1, 1, 20000, "x"), ("d1", 2, 1, 20000, "x")])
add("ldDupId", ["ld", "--bfile", E + "multi", "--regions", E + "regDupId.tsv"], "ld")
regtable("regDec.tsv", [("d1", 1, "1.5", 20000, "x")])
add("ldDecimal", ["ld", "--bfile", E + "multi", "--regions", E + "regDec.tsv"], "ld")
regtable("regSex.tsv", [("s1", 1, 1, 30000, "x"), ("sx", "X", 1, 100000, "x"), ("s23", 23, 1, 100000, "x")])
add("ldSex", ["ld", "--bfile", E + "withsex", "--regions", E + "regSex.tsv"], "ld")
open(D + "/regNoCol.tsv", "w").write("region_id\tchr\tstart\n r1\t1\t5\n")
add("ldNoCol", ["ld", "--bfile", E + "multi", "--regions", E + "regNoCol.tsv"], "ld")
open(D + "/regCols.tsv", "w").write("extra\tend\tstart\tchr\tregion_id\nq\t%d\t%d\t2\tswap\n" % (p2[200], p2[100]))
add("ldColOrder", ["ld", "--bfile", E + "multi", "--regions", E + "regCols.tsv"], "ld")

with open("calls.tsv", "w") as f:
    f.write("id\tkind\targs\n")
    for cid, kind, a in calls:
        f.write("%s\t%s\t%s\n" % (cid, kind, " ".join(a)))
print(len(calls), "calls")
