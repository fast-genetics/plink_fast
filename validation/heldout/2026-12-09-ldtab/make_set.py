#!/usr/bin/env python3
"""Held-out set for the LD reports of PLINK 1.9 in plink_fast (--r/--r2 as a matrix and as a
table, --ld A B). Makes the inputs, the list of calls, PLINK 1.9's output on every call, and the
manifest. Seeded; run from this directory.

  PLINK=<plink 1.9 v1.90b7.2> SIMULATE=<port-tool/references/simulate.py> \
  PANEL=<1000 Genomes phase 3 EUR fileset prefix> python3 make_set.py

Writes data/ (inputs), calls.tsv (name, arguments), runs/orig/<call>/ (PLINK's files; out.log
raw and out.log.norm, the log as compared) and manifest.tsv (SHA-256 of every input and every
expected file)."""
import hashlib, os, random, shutil, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
PLINK, SIM, PANEL = os.environ["PLINK"], os.environ["SIMULATE"], os.environ["PANEL"]
D = "data"
os.makedirs(D, exist_ok=True)


# ---------------------------------------------------------------- filesets
def read_bed(prefix, n, m):
    w = (n + 3) // 4
    raw = np.fromfile(prefix + ".bed", dtype=np.uint8, offset=3).reshape(m, w)
    code = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=2).reshape(m, 4 * w)[:, :n]
    return code.copy()


def write_bed(prefix, code):
    m, n = code.shape
    pad = (-n) % 4
    if pad:
        code = np.concatenate([code, np.zeros((m, pad), dtype=np.uint8)], axis=1)
    packed = code[:, 0::4] | (code[:, 1::4] << 2) | (code[:, 2::4] << 4) | (code[:, 3::4] << 6)
    with open(prefix + ".bed", "wb") as f:
        f.write(bytes([0x6C, 0x1B, 0x01]))
        f.write(packed.astype(np.uint8).tobytes())


def write_bim(prefix, rows):
    with open(prefix + ".bim", "w") as f:
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")


def read_fam(prefix):
    return [l.rstrip("\n").split() for l in open(prefix + ".fam")]


def write_fam(prefix, rows):
    with open(prefix + ".fam", "w") as f:
        for r in rows:
            f.write(" ".join(r) + "\n")


def simulate(name, *args):
    subprocess.run([sys.executable, SIM, "--out", f"{D}/sim_{name}", *map(str, args)],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return f"{D}/sim_{name}"


ALLELES = [("A", "C"), ("G", "T"), ("C", "T"), ("A", "G"), ("AT", "A"), ("T", "TTAG"), ("G", "C"), ("T", "A")]


def layout(rng, m, chroms, gaps=(1, 3000), dup_pos=0.02):
    """bim rows: chromosomes in blocks, increasing positions (some repeated), cM nondecreasing."""
    rows, i = [], 0
    for ch, cnt in chroms:
        pos, cm = int(rng.integers(1000, 100000)), 0.0
        for _ in range(cnt):
            if rng.random() >= dup_pos:
                pos += int(rng.integers(gaps[0], gaps[1] + 1))
            if rng.random() < 0.7:
                cm += round(float(rng.random()) * 0.02, 6)
            a1, a2 = ALLELES[int(rng.integers(len(ALLELES)))]
            rows.append([ch, f"v{i + 1}", f"{cm:.6g}", pos, a1, a2])
            i += 1
    assert i == m
    return rows


def fileset(name, src, n, m, chroms, rng, edit=None, fam_edit=None, gaps=(1, 3000)):
    code = read_bed(src, n, m)
    rows = layout(rng, m, chroms, gaps)
    fam = read_fam(src)
    if edit:
        edit(code, rows)
    if fam_edit:
        fam_edit(fam)
    write_bed(f"{D}/{name}", code)
    write_bim(f"{D}/{name}", rows)
    write_fam(f"{D}/{name}", fam)
    return rows


rng = np.random.Generator(np.random.PCG64(20261209))

# s120: 120 people with families (non-founders), 2% missing, three chromosomes, odd variants
src = simulate("a", "--n", 120, "--m", 1500, "--ld", 0.98, "--k", 2, "--fst", 0.02, "--related", 0.3,
               "--missing", 0.02, "--seed", 11)


def odd_variants(code, rows):
    # monomorphic, all missing, one allele code 0, only heterozygotes, one call only, rare
    code[10, :] = 0                     # all homozygous first allele
    code[600, :] = 3                    # all homozygous second allele (first of chr 2)
    code[25, :] = 1                     # all missing
    rows[40][5] = "0"; code[40, :] = 0  # monomorphic with a missing allele code
    code[55, :] = 2                     # all heterozygous
    code[70, :] = 1; code[70, 3] = 2    # one call
    code[80, :] = 3; code[80, 5] = 2; code[80, 9] = 0   # rare
    code[1200, :] = 1; code[1200, :40] = 0  # many missing


rows120 = fileset("s120", src, 120, 1500, [(1, 600), (2, 500), (7, 400)], rng, edit=odd_variants)
# the same with duplicate names, decreasing cM, unsorted positions, a sex chromosome, chromosome 0
for nm, how in [("sdup", "dup"), ("scmdec", "cm"), ("scm0", "cm0"), ("scmbad", "cmbad"), ("sunsorted", "pos"), ("sx", "x"), ("s0", "zero")]:
    shutil.copy(f"{D}/s120.bed", f"{D}/{nm}.bed"); shutil.copy(f"{D}/s120.fam", f"{D}/{nm}.fam")
    r = [list(x) for x in rows120]
    if how == "dup":
        r[30][1] = "v20"; r[700][1] = "v650"; r[1400][1] = "v5"     # same chr; same chr; other chr
    elif how == "cm":
        r[800][2] = "0.5"
    elif how == "cm0":
        r[800][2] = "0"; r[200][2] = "0"
    elif how == "cmbad":
        r[800][2] = "x1"
    elif how == "pos":
        r[100][3], r[101][3] = r[101][3], r[100][3]
        if r[100][3] == r[101][3]:
            r[100][3] += 7
    elif how == "x":
        for x in r[1100:]: x[0] = "X"
    elif how == "zero":
        for x in r[1100:]: x[0] = "0"
    write_bim(f"{D}/{nm}", r)

# s193: 193 unrelated people, chromosome names with 'chr', long-range LD
src = simulate("b", "--n", 193, "--m", 400, "--ld", 0.995, "--k", 1, "--related", 0, "--duplicates", 0, "--seed", 12)
fileset("s193", src, 193, 400, [("chr3", 250), ("chr22", 150)], rng)
# s64: 64 people, 10% missing
src = simulate("c", "--n", 64, "--m", 300, "--ld", 0.98, "--k", 1, "--related", 0, "--duplicates", 0,
               "--missing", 0.1, "--seed", 13)
fileset("s64", src, 64, 300, [(4, 300)], rng, gaps=(1, 40000))
# s7: 7 people, 3 of them children of others (4 founders), one with parents not in the file
src = simulate("d", "--n", 7, "--m", 60, "--ld", 0.95, "--k", 1, "--related", 0, "--duplicates", 0,
               "--missing", 0.05, "--seed", 14)


def kids(fam):
    fam[4][2], fam[4][3] = fam[0][1], fam[1][1]
    fam[5][2], fam[5][3] = fam[0][1], fam[1][1]
    fam[6][2], fam[6][3] = "nobody1", "nobody2"


fileset("s7", src, 7, 60, [(1, 30), (2, 30)], rng, fam_edit=kids)
shutil.copy(f"{D}/s7.bed", f"{D}/s1f.bed"); shutil.copy(f"{D}/s7.bim", f"{D}/s1f.bim")
fam = read_fam(f"{D}/s7")
for i in range(1, 7):
    fam[i][2], fam[i][3] = fam[0][1], "0"
write_fam(f"{D}/s1f", fam)
# shwe: 15 people, independent loci, for --ld with several phasing solutions
src = simulate("e", "--n", 15, "--m", 200, "--k", 1, "--related", 0, "--duplicates", 0, "--seed", 15)
fileset("shwe", src, 15, 200, [(9, 200)], rng)
# sbig: 400,001 variants of 4 people (the 'yes-really' threshold)
src = simulate("f", "--n", 4, "--m", 400001, "--k", 1, "--related", 0, "--duplicates", 0, "--seed", 16, "--spacing", 3)
for ext in ("bed", "bim", "fam"):
    shutil.copy(f"{src}.{ext}", f"{D}/sbig.{ext}")


# public: 1000 Genomes phase 3 EUR, windows cut with PLINK 1.9 itself
def cut(name, *args):
    if not os.path.exists(f"{D}/{name}.bed"):
        subprocess.run([PLINK, "--bfile", PANEL, *args, "--keep-allele-order", "--make-bed", "--out", f"{D}/{name}"],
                       check=True, stdout=subprocess.DEVNULL)
    for ext in ("log", "nosex"):
        if os.path.exists(f"{D}/{name}.{ext}"):
            os.remove(f"{D}/{name}.{ext}")


cut("p22", "--chr", "22", "--from-bp", "30000000", "--to-bp", "30250000")
cut("p6", "--chr", "6", "--from-bp", "31000000", "--to-bp", "31100000")
with open(f"{D}/pmulti.range", "w") as f:
    f.write("2\t50000000\t50060000\ta\n21\t30000000\t30060000\tb\n22\t40000000\t40060000\tc\n")
cut("pmulti", "--extract", "range", f"{D}/pmulti.range")
os.remove(f"{D}/pmulti.range")


def names(prefix):
    return [l.split()[1] for l in open(f"{D}/{prefix}.bim")]


NAMES = {p: names(p) for p in ["s120", "s193", "s64", "s7", "shwe", "p22", "p6", "pmulti", "sdup", "sbig"]}

# --extract lists and --ld-snp-list files
R = random.Random(2026)


def wlist(fn, items, bom=False):
    with open(f"{D}/{fn}", "w", encoding="utf-8") as f:
        f.write(("﻿" if bom else "") + "".join(x + "\n" for x in items))
    return fn


for p in ["s120", "s193", "s64", "p22", "p6", "pmulti", "sdup"]:
    nm = NAMES[p]
    k = min(len(nm), {"s120": 300, "s193": 150, "s64": 120, "p22": 250, "p6": 300, "pmulti": 250, "sdup": 300}[p])
    pick = sorted(R.sample(range(len(nm)), k))
    lst = [nm[i] for i in pick]
    R.shuffle(lst)
    wlist(f"ex_{p}.txt", lst + ["not_in_panel_1", lst[0]])
    wlist(f"snps_{p}.txt", [nm[i] for i in sorted(R.sample(range(len(nm)), 6))] + ["absent_x"])
wlist("ex_s120_bom.txt", [NAMES["s120"][i] for i in range(0, 1500, 7)], bom=True)
wlist("ex_none.txt", ["nothing1", "nothing2"])
wlist("ex_sbig.txt", NAMES["sbig"][1000:1030])
wlist("snps_empty.txt", [])
wlist("snps_absent.txt", ["absent_a", "absent_b"])
wlist("ex_s120_chr2.txt", NAMES["s120"][600:700] + NAMES["s120"][5:15])

# ---------------------------------------------------------------- calls
calls = []


def add(name, args):
    assert all(" " not in a for a in args) and name not in {c[0] for c in calls}, name
    calls.append((name, args))


def B(p):
    return ["--bfile", f"../../../data/{p}"]


def F(fn):
    return f"../../../data/{fn}"


# 1. matrices: the full grid on s193 and on s120 with --extract
shapes = ["square", "square0", "triangle"]
fmts = [[], ["spaces"], ["bin"], ["bin4"]]
for stat in ["--r", "--r2"]:
    for sh in shapes:
        for fm in fmts:
            for kao in (0, 1):
                tag = f"{stat[2:]}_{sh}_{(fm or ['tab'])[0]}_{'kao' if kao else 'minor'}"
                add(f"mat_s193_{tag}", B("s193") + [stat, sh] + fm + (["--keep-allele-order"] if kao else []) + ["--out", "out"])
                add(f"mat_s120x_{tag}", B("s120") + ["--extract", F("ex_s120.txt")] + [stat] + fm[::-1] + [sh] + (["--keep-allele-order"] if kao else []) + ["--out", "out"])
# bin or bin4 alone, the modifier order, other panels
for stat in ["--r", "--r2"]:
    for fm in ["bin", "bin4"]:
        add(f"mat_s64_{stat[2:]}_{fm}_alone", B("s64") + [stat, fm, "--out", "out"])
        add(f"mat_s7_{stat[2:]}_{fm}_alone", B("s7") + [stat, fm, "--keep-allele-order", "--out", "out"])
for p in ["p22", "p6", "pmulti", "sdup"]:
    for j in range(4):
        stat = R.choice(["--r", "--r2"]); sh = R.choice(shapes); fm = R.choice(fmts)
        kao = R.random() < 0.5
        add(f"mat_{p}_{j}", B(p) + ["--extract", F(f"ex_{p}.txt"), stat, sh] + fm + (["--keep-allele-order"] if kao else []) + ["--out", "out"])
add("mat_s120_full_r_square", B("s120") + ["--r", "square", "--out", "out"])
add("mat_s120_full_r2_bin4_kao", B("s120") + ["--r2", "bin4", "--keep-allele-order", "--out", "out"])
add("mat_s120_bom_extract", B("s120") + ["--extract", F("ex_s120_bom.txt"), "--r", "triangle", "--out", "out"])
add("mat_s7_r_square0", B("s7") + ["--r", "square0", "spaces", "--out", "out"])
add("mat_sbig_extract_yesreally", B("sbig") + ["--extract", F("ex_sbig.txt"), "--r2", "square", "yes-really", "--out", "out"])
add("mat_s193_yesreally", B("s193") + ["--r", "yes-really", "triangle", "bin", "--out", "out"])

# 2. tables: option sets drawn at random
TAB = {"s120": 5, "s193": 3, "s64": 2, "s7": 1, "p22": 3, "p6": 3, "pmulti": 2, "sdup": 1}
pool = [p for p, w in TAB.items() for _ in range(w)]
small = {"s7", "s64", "s193"}
for j in range(170):
    p = R.choice(pool)
    stat = R.choice(["--r", "--r2"])
    mods = []
    inter = R.random() < 0.22
    if inter: mods.append("inter-chr")
    if R.random() < 0.35: mods.append("with-freqs")
    if R.random() < 0.3: mods.append("in-phase")
    if R.random() < 0.55: mods.append(R.choice(["d", "dprime", "dprime-signed"]))
    if R.random() < 0.12: mods.append("yes-really")
    R.shuffle(mods)
    args = B(p)
    ex = R.random() < 0.3
    if ex: args += ["--extract", F(f"ex_{p}.txt")]
    args += [stat] + mods
    if R.random() < 0.5: args.append("--keep-allele-order")
    opts = []
    r2 = None
    if R.random() < 0.6:
        r2 = R.choice(["0", "0", "0.05", "0.2", "0.5", "0.8", "1", "0.123456"])
        opts.append(["--ld-window-r2", r2])
    snp = R.random() < 0.3
    if snp:
        nm = NAMES[p]
        kind = R.choice(["snp", "snps1", "snps2", "list"])
        if kind == "snp":
            opts.append(["--ld-snp", nm[R.randrange(len(nm))]])
        elif kind == "snps1":
            a = R.randrange(len(nm) - 20); opts.append(["--ld-snps", f"{nm[a]}-{nm[a + R.randrange(1, 20)]}"])
        elif kind == "snps2":
            a, b = sorted(R.sample(range(len(nm)), 2)); c = R.randrange(len(nm))
            opts.append(["--ld-snps", f"{nm[a]}-{nm[b]},{nm[c]}"] if b - a < 60 else ["--ld-snps", f"{nm[a]},{nm[c]}"])
        else:
            opts.append(["--ld-snp-list", F(f"snps_{p}.txt")])
    if not inter:
        if R.random() < 0.45: opts.append(["--ld-window", R.choice(["2", "3", "5", "10", "37", "200", "100000"])])
        if R.random() < 0.45: opts.append(["--ld-window-kb", R.choice(["0", "0.001", "0.5", "2", "5", "50", "1000", "99999"])])
        if R.random() < 0.3 and p not in ("p22", "p6", "pmulti"):
            opts.append(["--ld-window-cm", R.choice(["0", "0.001", "0.01", "0.1", "1", "50"])])
    elif not snp and p not in small and not ex and (r2 is None or float(r2) < 0.2 if stat == "--r2" else True):
        # an inter-chr table of every pair of a large panel is too large for the set: restrict it
        args[2:2] = ["--extract", F(f"ex_{p}.txt")]
    R.shuffle(opts) if R.random() < 0.5 else None
    add(f"tab_{j:03d}_{p}", args + [x for o in opts for x in o] + ["--out", "out"])
# tables chosen by hand
add("tab_default_s120", B("s120") + ["--r2", "--out", "out"])
add("tab_default_r_s120", B("s120") + ["--r", "--out", "out"])
add("tab_all_mods_s193", B("s193") + ["--r2", "with-freqs", "in-phase", "dprime-signed", "yes-really", "--ld-window-r2", "0", "--out", "out"])
add("tab_d_r_s7", B("s7") + ["--r", "d", "in-phase", "with-freqs", "--ld-window-r2", "0", "--out", "out"])
add("tab_inter_s7", B("s7") + ["--r", "inter-chr", "dprime", "--ld-window-r2", "0", "--out", "out"])
add("tab_inter_ldsnp_s120", B("s120") + ["--r2", "inter-chr", "--ld-snp", "v650", "--ld-window-r2", "0", "--out", "out"])
add("tab_inter_ldsnps_p22", B("pmulti") + ["--r", "inter-chr", "with-freqs", "--ld-snps", f"{NAMES['pmulti'][3]}-{NAMES['pmulti'][9]}", "--ld-window-r2", "0", "--out", "out"])
add("tab_cm_only_s120", B("s120") + ["--r2", "--ld-window-cm", "0.05", "--ld-window", "100000", "--ld-window-kb", "100000", "--ld-window-r2", "0", "--out", "out"])
add("tab_cm_zero_p22", B("p22") + ["--r2", "--ld-window-cm", "0", "--ld-window-r2", "0", "--out", "out"])
add("tab_cm_zero_s120", B("s120") + ["--r2", "--ld-window-cm", "0", "--ld-window-r2", "0", "--ld-window", "50", "--out", "out"])
add("tab_kb_frac_s120", B("s120") + ["--r", "--ld-window-kb", "0.0015", "--ld-window-r2", "0", "--out", "out"])
add("tab_window_big_s193", B("s193") + ["--r2", "--ld-window", "100000", "--ld-window-kb", "100000", "--ld-window-r2", "0.5", "--out", "out"])
add("tab_snplist_dupnames_s120", B("s120") + ["--r2", "--ld-snp-list", F("snps_s120.txt"), "--ld-window-r2", "0", "--out", "out"])
add("tab_snps_crosschr_s120", B("s120") + ["--r2", "--ld-snps", "v590-v610", "--ld-window-r2", "0", "--out", "out"])
add("tab_snps_reverse_s120", B("s120") + ["--r2", "--ld-snps", "v610-v590", "--out", "out"])
add("tab_snps_spaces_s120", B("s120") + ["--r2", "--ld-snps", "v5", "v9-v12", "v900", "--ld-window-r2", "0", "--out", "out"])
add("tab_extract_chr2_s120", B("s120") + ["--extract", F("ex_s120_chr2.txt"), "--r2", "dprime", "--ld-window-r2", "0", "--out", "out"])
add("tab_s1f_warn", B("s1f") + ["--r2", "--out", "out"])
add("tab_sbig_ldsnp", B("sbig") + ["--r2", "inter-chr", "--ld-snp", "s200000", "--ld-window-r2", "0.9", "--out", "out"])
add("tab_sbig_window", B("sbig") + ["--extract", F("ex_sbig.txt"), "--r", "inter-chr", "yes-really", "--ld-window-r2", "0", "--out", "out"])
add("tab_s0", B("s0") + ["--r2", "--out", "out"])
add("tab_sx", B("sx") + ["--r2", "--out", "out"])
add("mat_sx", B("sx") + ["--r2", "square", "--out", "out"])

# 3. --ld A B
add("ld_s120_basic", B("s120") + ["--ld", "v100", "v101", "--out", "out"])
add("ld_s120_kao", B("s120") + ["--ld", "v100", "v101", "--keep-allele-order", "--out", "out"])
add("ld_s120_reverse", B("s120") + ["--ld", "v101", "v100", "--out", "out"])
add("ld_s120_crosschr", B("s120") + ["--ld", "v300", "v900", "--out", "out"])
add("ld_s120_mono", B("s120") + ["--ld", "v11", "v12", "--out", "out"])
add("ld_s120_mono2", B("s120") + ["--ld", "v12", "v601", "--out", "out"])
add("ld_s120_allmissing", B("s120") + ["--ld", "v26", "v27", "--out", "out"])
add("ld_s120_allele0", B("s120") + ["--ld", "v41", "v42", "--out", "out"])
add("ld_s120_allhet", B("s120") + ["--ld", "v56", "v57", "--out", "out"])
add("ld_s120_onecall", B("s120") + ["--ld", "v71", "v72", "--out", "out"])
add("ld_s120_rare", B("s120") + ["--ld", "v81", "v83", "hwe-midp", "--out", "out"])
add("ld_s120_manymissing", B("s120") + ["--ld", "v1201", "v1202", "--out", "out"])
add("ld_s120_notfound", B("s120") + ["--ld", "v100", "nosuch", "--out", "out"])
add("ld_s120_same", B("s120") + ["--ld", "v100", "v100", "--out", "out"])
add("ld_sdup_same", B("sdup") + ["--ld", "v20", "v20", "--out", "out"])
add("ld_sdup_dup", B("sdup") + ["--ld", "v650", "v651", "--out", "out"])
add("ld_s120_extracted_out", B("s120") + ["--extract", F("ex_s120_chr2.txt"), "--ld", "v100", "v101", "--out", "out"])
add("ld_s120_with_r2", B("s120") + ["--r2", "dprime", "--ld", "v100", "v105", "--out", "out"])
add("ld_s120_with_matrix", B("s120") + ["--extract", F("ex_s120_chr2.txt"), "--r", "square", "--ld", "v610", "v611", "hwe-midp", "--out", "out"])
add("ld_s7", B("s7") + ["--ld", "v2", "v3", "--out", "out"])
add("ld_s7_kao_midp", B("s7") + ["--ld", "v31", "v40", "hwe-midp", "--keep-allele-order", "--out", "out"])
add("ld_s1f", B("s1f") + ["--ld", "v2", "v3", "--out", "out"])
add("ld_bad_param", B("s120") + ["--ld", "v100", "v101", "midp", "--out", "out"])
add("ld_one_param", B("s120") + ["--ld", "v100", "--out", "out"])
add("ld_p6", B("p6") + ["--ld", NAMES["p6"][100], NAMES["p6"][140], "--out", "out"])
add("ld_p22_kao", B("p22") + ["--ld", NAMES["p22"][10], NAMES["p22"][500], "--keep-allele-order", "--out", "out"])
# several phasing solutions: pairs of shwe tried in order, the first twelve of every kind kept
hw = NAMES["shwe"]
for i in range(0, 120, 2):
    for mid in ("", "hwe-midp"):
        add(f"ld_shwe_{i:03d}{'_midp' if mid else ''}", B("shwe") + ["--ld", hw[i], hw[i + 1]] + ([mid] if mid else []) + ["--out", "out"])

# 4. errors and refusals
E = [
    ("err_r_and_r2", B("s120") + ["--r", "--r2", "--out", "out"]),
    ("err_square_d", B("s120") + ["--r2", "square", "d", "--out", "out"]),
    ("err_d_square", B("s120") + ["--r2", "dprime", "square", "--out", "out"]),
    ("err_two_shapes", B("s120") + ["--r2", "square", "triangle", "--out", "out"]),
    ("err_bin_bin4", B("s120") + ["--r2", "bin", "bin4", "--out", "out"]),
    ("err_spaces_bin", B("s120") + ["--r", "square", "spaces", "bin", "--out", "out"]),
    ("err_spaces_alone", B("s120") + ["--r", "spaces", "--out", "out"]),
    ("err_d_dprime", B("s120") + ["--r2", "d", "dprime", "--out", "out"]),
    ("err_inter_square", B("s120") + ["--r2", "inter-chr", "square", "--out", "out"]),
    ("err_withfreqs_bin", B("s120") + ["--r2", "bin", "with-freqs", "--out", "out"]),
    ("err_bad_mod", B("s120") + ["--r2", "squared", "--out", "out"]),
    ("err_single_prec", B("s120") + ["--r2", "square", "single-prec", "--out", "out"]),
    ("err_seven_mods", B("s120") + ["--r2", "with-freqs", "in-phase", "d", "yes-really", "inter-chr", "with-freqs", "in-phase", "--out", "out"]),
    ("err_window_matrix", B("s120") + ["--r2", "square", "--ld-window", "5", "--out", "out"]),
    ("err_windowkb_inter", B("s120") + ["--r2", "inter-chr", "--ld-window-kb", "5", "--out", "out"]),
    ("err_windowr2_matrix", B("s120") + ["--r", "triangle", "--ld-window-r2", "0", "--out", "out"]),
    ("err_ldsnp_matrix", B("s120") + ["--r", "square", "--ld-snp", "v5", "--out", "out"]),
    ("err_window_1", B("s120") + ["--r2", "--ld-window", "1", "--out", "out"]),
    ("err_window_0", B("s120") + ["--r2", "--ld-window", "0", "--out", "out"]),
    ("err_window_neg", B("s120") + ["--r2", "--ld-window-kb", "-1", "--out", "out"]),
    ("err_window_r2_big", B("s120") + ["--r2", "--ld-window-r2", "1.5", "--out", "out"]),
    ("err_window_cm_text", B("s120") + ["--r2", "--ld-window-cm", "abc", "--out", "out"]),
    ("err_window_no_value", B("s120") + ["--r2", "--ld-window", "--out", "out"]),
    ("err_window_without_r", B("s120") + ["--ld-window", "5", "--ld", "v1", "v2", "--out", "out"]),
    ("err_ldsnp_without_r", B("s120") + ["--ld-snp", "v5", "--ld", "v1", "v2", "--out", "out"]),
    ("err_mod_after_flag", B("s120") + ["--r2", "--ld-window-r2", "0", "dprime", "--out", "out"]),
    ("err_ldsnp_notfound", B("s120") + ["--r2", "--ld-snp", "nosuch", "--out", "out"]),
    ("err_ldsnps_notfound", B("s120") + ["--r2", "--ld-snps", "v5-nosuch", "--out", "out"]),
    ("err_ldsnplist_empty", B("s120") + ["--r2", "--ld-snp-list", F("snps_empty.txt"), "--out", "out"]),
    ("err_ldsnplist_absent", B("s120") + ["--r2", "--ld-snp-list", F("snps_absent.txt"), "--out", "out"]),
    ("err_ldsnplist_nofile", B("s120") + ["--r2", "--ld-snp-list", F("no_such_file.txt"), "--out", "out"]),
    ("err_ldsnp_and_list", B("s120") + ["--r2", "--ld-snp", "v5", "--ld-snp-list", F("snps_s120.txt"), "--out", "out"]),
    ("err_ldsnps_and_snp", B("s120") + ["--r2", "--ld-snp", "v5", "--ld-snps", "v7", "--out", "out"]),
    ("err_ldsnp_twice", B("s120") + ["--r2", "--ld-snp", "v5", "--ld-snp", "v7", "--out", "out"]),
    ("dup_ldsnp_dupname", B("sdup") + ["--r2", "--ld-snp", "v20", "--out", "out"]),
    ("dup_ldsnp_dupname_other",
     B("sdup") + ["--r2", "--ld-snp", "v100", "--out", "out"]),
    ("dup_ldsnps_dupname", B("sdup") + ["--r2", "--ld-snps", "v18-v22", "--out", "out"]),
    ("dup_ldsnplist_dupname", B("sdup") + ["--r2", "--ld-snp-list", F("snps_sdup.txt"), "--out", "out"]),
    ("dup_ldsnps_other", B("sdup") + ["--r", "--ld-snps", "v100-v104", "--out", "out"]),
    ("ok_cm_zero_inside", B("scm0") + ["--r2", "--ld-window-cm", "0.05", "--ld-window", "30", "--ld-window-r2", "0", "--out", "out"]),
    ("err_cm_unreadable", B("scmbad") + ["--r2", "--ld-window-cm", "1", "--out", "out"]),
    ("ok_cm_unreadable_nocm", B("scmbad") + ["--r2", "--out", "out"]),
    ("ok_cm_unreadable_matrix", B("scmbad") + ["--extract", F("ex_s120.txt"), "--r", "square", "--out", "out"]),
    ("ok_dupname_table", B("sdup") + ["--r2", "dprime", "--ld-window-r2", "0", "--out", "out"]),
    ("ok_dupname_matrix", B("sdup") + ["--extract", F("ex_sdup.txt"), "--r", "square", "--out", "out"]),
    ("err_cm_decreasing", B("scmdec") + ["--r2", "--ld-window-cm", "1", "--out", "out"]),
    ("ok_cm_decreasing_nocm", B("scmdec") + ["--r2", "--out", "out"]),
    ("err_unsorted_table", B("sunsorted") + ["--r2", "--out", "out"]),
    ("ok_unsorted_matrix", B("sunsorted") + ["--extract", F("ex_s120.txt"), "--r2", "square", "--out", "out"]),
    ("ok_unsorted_inter", B("sunsorted") + ["--r2", "inter-chr", "--ld-window-r2", "0.6", "--out", "out"]),
    ("err_gigantic_matrix", B("sbig") + ["--r2", "square", "--out", "out"]),
    ("err_gigantic_inter", B("sbig") + ["--r", "inter-chr", "--out", "out"]),
    ("err_gigantic_inter_r2_0", B("sbig") + ["--r2", "inter-chr", "--ld-window-r2", "0", "--out", "out"]),
    ("err_extract_none", B("s120") + ["--extract", F("ex_none.txt"), "--r2", "--out", "out"]),
    ("err_extract_nofile", B("s120") + ["--extract", F("nofile.txt"), "--r2", "--out", "out"]),
    ("err_bfile_missing", B("nosuchpanel") + ["--r2", "--out", "out"]),
    ("err_out_twice", B("s120") + ["--r2", "--out", "out", "--out", "out2"]),
    ("ref_gz", B("s120") + ["--r2", "gz", "--out", "out"]),
    ("ref_gz_matrix", B("s120") + ["--r2", "square", "gz", "--out", "out"]),
    ("ref_dprime_flag", B("s120") + ["--r2", "--dprime", "--out", "out"]),
    ("ref_matrix_flag", B("s120") + ["--r2", "--matrix", "--out", "out"]),
    ("ref_filter_maf", B("s120") + ["--r2", "--maf", "0.05", "--out", "out"]),
    ("err_nothing", B("s120") + ["--keep-allele-order", "--out", "out"]),
    ("err_ld_with_clump_window", B("s120") + ["--ld", "v1", "v2", "--ld-window-r2", "0", "--out", "out"]),
]
for nm, a in E:
    add(nm, a)

# what the documents of plink_fast say of each call: ported (the original's result), refused (status
# 2 with a message starting 'plink_fast:'), either (the documents do not settle it: a refusal is
# not counted as a failure, a result must be the original's)
def expect(nm):
    if nm.startswith("ref_") or nm in ("tab_sx", "mat_sx"):
        return "refused"
    if nm == "tab_s0":
        return "either"
    return "ported"


with open("calls.tsv", "w") as f:
    f.write("name\texpect\targs\n")
    for nm, a in calls:
        f.write(nm + "\t" + expect(nm) + "\t" + " ".join(a) + "\n")

# ---------------------------------------------------------------- the original on every call
DROP_PREFIX = ("Hostname: ", "Working directory: ", "Start time: ", "Random number seed: ", "End time: ",
               "Ambiguous sex IDs written to ", "Calculating allele frequencies", "Total genotyping rate",
               "Note: No phenotypes present.", "Using up to ", "Using 1 thread")


def norm_log(text):
    """PLINK's log as compared: from the line after its list of options; without the lines that
    depend on the machine or the clock (host, directory, start and end time with the empty line
    that belongs to each, seed, memory, threads) and without the lines of steps plink_fast does
    not make (the .nosex file, allele frequencies and genotyping rate, the reading of
    phenotypes). Every other line, empty lines included, is kept."""
    lines = text.split("\n")
    if "Options in effect:" in lines:
        i = lines.index("Options in effect:") + 1
        while i < len(lines) and lines[i] != "":
            i += 1
        lines = lines[i + 1:]
    out = []
    for k, l in enumerate(lines):
        if l.startswith(DROP_PREFIX) or (" MB RAM detected; reserving " in l):
            continue
        if l == "" and k > 0 and lines[k - 1].startswith("Start time: "):
            continue
        if l == "" and k + 1 < len(lines) and lines[k + 1].startswith("End time: "):
            continue
        out.append(l)
    return "\n".join(out)


def sha(fn):
    h = hashlib.sha256()
    with open(fn, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def run_orig(nm, a, root="runs/orig"):
    d = f"{root}/{nm}"
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    p = subprocess.run([PLINK] + a, cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(f"{d}/status", "w") as f:
        f.write(f"{p.returncode}\n")
    if os.path.exists(f"{d}/out.log"):
        with open(f"{d}/out.log.norm", "w") as f:
            f.write(norm_log(open(f"{d}/out.log").read()))
    return d


if __name__ == "__main__":
    only = sys.argv[1:]
    for nm, a in calls:
        if only and nm not in only:
            continue
        run_orig(nm, a)
    # reproducibility: a few calls a second time
    for nm, a in calls[::40]:
        d1, d2 = f"runs/orig/{nm}", run_orig(nm, a, "runs/orig_again")
        for fn in sorted(os.listdir(d1)):
            if fn == "out.log":
                continue
            assert sha(f"{d1}/{fn}") == sha(f"{d2}/{fn}"), (nm, fn)
    shutil.rmtree("runs/orig_again")
    with open("manifest.tsv", "w") as f:
        f.write("kind\tname\tfile\tsha256\n")
        f.write(f"original\tplink\t-\t{sha(PLINK)}\n")
        for fn in sorted(os.listdir(D)):
            f.write(f"input\t-\tdata/{fn}\t{sha(f'{D}/{fn}')}\n")
        for nm, a in calls:
            f.write(f"call\t{nm}\t{expect(nm)}: {' '.join(a)}\t-\n")
            d = f"runs/orig/{nm}"
            for fn in sorted(os.listdir(d)):
                if fn in ("out.log", "out.nosex"):
                    continue
                f.write(f"expected\t{nm}\t{fn}\t{sha(f'{d}/{fn}')}\n")
    print(len(calls), "calls")
