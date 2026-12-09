#!/usr/bin/env python3
"""Held-out set for LD pruning (--indep-pairwise, --indep-pairphase) of plink_fast.

Makes the inputs (simulated filesets from simulate.py of the port-tool skill, hand-made
filesets, cuts of the 1000 Genomes phase 3 European panel), the list of calls (calls.tsv),
runs the original (PLINK 1.9 v1.90b7.2) on every call twice and writes manifest.tsv:
every call with its arguments, the SHA-256 of every input it reads and of every file the
original wrote (the log normalised as compare.py does it), and its exit status.

  PLINK=/path/to/plink SIMULATE=/path/to/simulate.py EUR=/path/to/EUR python3 make_set.py

Run from this directory. Seeded: the same originals, numpy and panel give the same set.
"""
import hashlib, os, random, shutil, subprocess, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from normlog import normalise_log

PLINK = os.environ["PLINK"]
SIMULATE = os.environ["SIMULATE"]
EUR = os.environ["EUR"]
ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
EXP = os.path.join(ROOT, "expected")
rnd = random.Random(20261209)

def sh(cmd, cwd=None):
    r = subprocess.run(cmd, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return r.returncode

# ------------------------------------------------------------------ filesets
def read_bim(p):
    return [l.rstrip("\n").split("\t") for l in open(p)]

def write_bim(p, rows):
    with open(p, "w") as f:
        for r in rows:
            f.write("\t".join(r) + "\n")

def copyset(src, dst, bim=None, fam=None, bed=None):
    for ext in ("bed", "bim", "fam"):
        shutil.copyfile(f"{DATA}/{src}.{ext}", f"{DATA}/{dst}.{ext}")
    if bim is not None:
        write_bim(f"{DATA}/{dst}.bim", bim)
    if fam is not None:
        open(f"{DATA}/{dst}.fam", "w").write(fam)
    if bed is not None:
        open(f"{DATA}/{dst}.bed", "wb").write(bed)

def relayout(name, chroms, seed):
    """Give a simulated fileset chromosomes (blocks of the given sizes) and uneven positions
    with ties and large gaps, and random alleles."""
    r = random.Random(seed)
    rows = read_bim(f"{DATA}/{name}.bim")
    assert sum(n for _, n in chroms) == len(rows), (name, len(rows))
    out, i = [], 0
    for c, n in chroms:
        pos = r.randint(1, 50000)
        for _ in range(n):
            u = r.random()
            pos += 0 if u < 0.03 else (r.randint(100000, 400000) if u < 0.04 else r.randint(1, 900))
            a1, a2 = r.sample("ACGT", 2)
            row = rows[i]
            out.append([c, row[1], "0", str(pos), a1, a2])
            i += 1
    write_bim(f"{DATA}/{name}.bim", out)

def bed_matrix(name, n):
    raw = open(f"{DATA}/{name}.bed", "rb").read()[3:]
    bpv = (n + 3) // 4
    a = np.frombuffer(raw, dtype=np.uint8).reshape(-1, bpv)
    codes = np.zeros((a.shape[0], bpv * 4), dtype=np.uint8)
    for k in range(4):
        codes[:, k::4] = (a >> (2 * k)) & 3
    return codes[:, :n]

def write_bed(name, codes):
    m, n = codes.shape
    pad = (-n) % 4
    c = np.concatenate([codes, np.zeros((m, pad), dtype=np.uint8)], axis=1).astype(np.uint8)
    packed = c[:, 0::4] | (c[:, 1::4] << 2) | (c[:, 2::4] << 4) | (c[:, 3::4] << 6)
    open(f"{DATA}/{name}.bed", "wb").write(b"\x6c\x1b\x01" + packed.tobytes())

def simulate(name, args, chroms, seed):
    sh([sys.executable, SIMULATE, "--out", f"{DATA}/{name}", "--seed", str(seed)] + args)
    for ext in ("labs.txt", "pedigree.tsv", "sim.txt"):
        p = f"{DATA}/{name}.{ext}"
        if os.path.exists(p):
            os.remove(p)
    relayout(name, chroms, seed)

def make_data():
    os.makedirs(DATA, exist_ok=True)
    # simulated cohorts
    simulate("S1", ["--n", "300", "--m", "3000", "--k", "1", "--fst", "0.01", "--admixed", "0", "--ld", "0.995",
                    "--related", "0.2", "--duplicates", "0.01", "--missing", "0.01"], [("1", 1200), ("2", 900), ("22", 900)], 11)
    simulate("S2", ["--n", "150", "--m", "2000", "--k", "3", "--fst", "0.05", "--ld", "0.98", "--related", "0",
                    "--spectrum", "sequencing", "--missing", "0.05"], [("0", 150), ("5", 1000), ("7", 850)], 12)
    simulate("S3", ["--n", "37", "--m", "600", "--k", "1", "--fst", "0.01", "--admixed", "0", "--ld", "0.999",
                    "--related", "0.3", "--missing", "0.1", "--founders", "20"], [("3", 600)], 13)
    simulate("S4", ["--n", "6", "--m", "200", "--k", "1", "--fst", "0.01", "--admixed", "0", "--ld", "0.99",
                    "--related", "0", "--founders", "6"], [("4", 120), ("6", 80)], 14)
    # hand-made: copies, allele-swapped copies, copies with missing calls, monomorphic,
    # all-missing, all-heterozygous variants, ties of minor allele frequency
    base = bed_matrix("S1", 300)[:400, :40]
    r = np.random.Generator(np.random.PCG64(15))
    rows = []
    for i in range(60):
        g = base[r.integers(0, 400)].copy()
        rows.append(g)
        kind = r.integers(0, 9)
        if kind == 0: rows.append(g.copy())
        elif kind == 1: rows.append(np.where(g == 0, 3, np.where(g == 3, 0, g)))      # alleles swapped
        elif kind == 2:
            h = g.copy(); h[r.random(40) < 0.2] = 1; rows.append(h)                  # with missing calls
        elif kind == 3: rows.append(np.zeros(40, np.uint8))                          # monomorphic
        elif kind == 4: rows.append(np.ones(40, np.uint8))                           # all missing
        elif kind == 5: rows.append(np.full(40, 2, np.uint8))                        # all heterozygous
        elif kind == 6:
            h = np.full(40, 2, np.uint8); h[r.integers(0, 40)] = 3; rows.append(h)    # one homozygote, rest het
        elif kind == 7: rows.append(r.permutation(g))                                # same frequency, other samples
        else:
            h = np.full(40, 3, np.uint8); h[:r.integers(1, 4)] = 2; rows.append(h)   # very rare
    codes = np.array(rows, dtype=np.uint8)
    write_bed("S6", codes)
    with open(f"{DATA}/S6.fam", "w") as f:
        for j in range(40):
            f.write(f"f{j}\ti{j}\t0\t0\t{1 + j % 2}\t-9\n")
    open(f"{DATA}/S6.bim", "w").write("".join(f"8\tv{i}\t0\t{1000 + 150 * i}\tA\tG\n" for i in range(len(codes))))
    relayout("S6", [("8", len(codes) // 2), ("9", len(codes) - len(codes) // 2)], 16)

    s1bim = read_bim(f"{DATA}/S1.bim")
    s1fam = open(f"{DATA}/S1.fam").read()
    # variants of S1
    b = [r_[:] for r_ in s1bim]
    for i in range(10, 3000, 97): b[i][1] = b[i - 3][1]
    copyset("S1", "S1dup", bim=b)
    b = [r_[:] for r_ in s1bim]
    for i in range(5, 3000, 61): b[i][3] = "-" + b[i][3]
    copyset("S1", "S1neg", bim=b)
    b = [r_[:] for r_ in s1bim]
    b[500][3], b[501][3] = b[501][3], b[500][3]
    if b[500][3] == b[501][3]: b[500][3] = str(int(b[500][3]) + 5)
    copyset("S1", "S1unsorted", bim=b)
    b = [r_[:] for r_ in s1bim]
    for i in range(2400, 3000): b[i][0] = "1"; b[i][3] = str(int(b[i][3]) + 10**8)
    copyset("S1", "S1split", bim=b)                                                 # 1, 2, 1
    copyset("S1", "S1chr", bim=[["chr" + r_[0]] + r_[1:] for r_ in s1bim])
    for code, nm in (("26", "S1mt"), ("25", "S1xy"), ("23", "S1x"), ("Y", "S1y")):
        copyset("S1", nm, bim=[([code] + r_[1:]) if r_[0] == "22" else r_ for r_ in s1bim])
    open(f"{DATA}/S1five.bim", "w").write("".join("\t".join(r_[:2] + r_[3:]) + "\n" for r_ in s1bim))
    for ext in ("bed", "fam"): shutil.copyfile(f"{DATA}/S1.{ext}", f"{DATA}/S1five.{ext}")
    b = [r_[:] for r_ in s1bim]; b[100][2] = "abc"
    copyset("S1", "S1badcm", bim=b)
    b = [r_[:] for r_ in s1bim]
    for i in range(3000): b[i][2] = f"{i * 0.0137:.4f}"
    copyset("S1", "S1cm", bim=b)
    raw = open(f"{DATA}/S1.bed", "rb").read()
    copyset("S1", "S1trunc", bed=raw[:-100])
    copyset("S1", "S1magic", bed=b"\x6c\x1b\x00" + raw[3:])
    b = [r_[:] for r_ in s1bim]
    for i in range(3000): b[i][3] = str(1000 + (i // 40) * 7000)                     # blocks of 40 on one position
    copyset("S1", "S1ties", bim=b)
    # samples: parents named but absent, phenotypes, sexes
    lines = [l.split("\t") for l in s1fam.splitlines()]
    copyset("S1", "S1orph", fam="".join("\t".join(l[:2] + (["px" + l[1], "0"] if i % 3 == 0 else l[2:4]) + l[4:]) + "\n" for i, l in enumerate(lines)))
    copyset("S1", "S1pheno", fam="".join("\t".join(l[:4] + [str(1 + i % 2), ["abc", "1.5", "2", "-9", "0"][i % 5]]) + "\n" for i, l in enumerate(lines)))
    s4fam = [l.split("\t") for l in open(f"{DATA}/S4.fam").read().splitlines()]
    copyset("S4", "S4nofounder", fam="".join("\t".join(l[:2] + ["id1" if i else "id2", "id3" if i else "id4"] + l[4:]) + "\n" for i, l in enumerate(s4fam)))
    copyset("S4", "S4onefounder", fam="".join("\t".join(l[:2] + (["0", "0"] if i == 0 else ["id1", "0"]) + l[4:]) + "\n" for i, l in enumerate(s4fam)))
    copyset("S4", "S4twofounders", fam="".join("\t".join(l[:2] + (["0", "0"] if i < 2 else ["id1", "id2"]) + l[4:]) + "\n" for i, l in enumerate(s4fam)))
    # one variant, and one beside chromosome 0
    s4bim = read_bim(f"{DATA}/S4.bim")
    bedS4 = open(f"{DATA}/S4.bed", "rb").read()
    copyset("S4", "S4one", bim=s4bim[:1], bed=bedS4[:3 + 2])
    copyset("S4", "S4zero", bim=[["0"] + r_[1:] for r_ in s4bim[:119]] + [s4bim[119]], bed=bedS4[:3 + 2 * 120])

    # 1000 Genomes, European samples: cuts made with the original
    cut = lambda nm, extra: sh([PLINK, "--bfile", EUR, "--make-bed", "--out", f"{DATA}/{nm}"] + extra)
    cut("E21", ["--chr", "21", "--from-bp", "30000000", "--to-bp", "30500000"])
    cut("E6", ["--chr", "6", "--from-bp", "32000000", "--to-bp", "32250000"])
    cut("E2", ["--chr", "2", "--from-bp", "136400000", "--to-bp", "136700000"])
    cut("E17", ["--chr", "17", "--from-bp", "43900000", "--to-bp", "44400000"])
    open(f"{DATA}/E_ranges.txt", "w").write("9\t100000000\t100150000\tr1\n15\t48000000\t48150000\tr2\n19\t45300000\t45450000\tr3\n")
    cut("Emulti", ["--extract", "range", f"{DATA}/E_ranges.txt"])
    os.remove(f"{DATA}/E_ranges.txt")
    for nm in ("E21", "E6", "E2", "E17", "Emulti"):
        for ext in ("log", "nosex"):
            p = f"{DATA}/{nm}.{ext}"
            if os.path.exists(p): os.remove(p)
    # a fileset whose samples are partly non-founders, on real genotypes
    lines = open(f"{DATA}/E21.fam").read().split("\n")[:-1]
    ids = [l.split()[1] for l in lines]
    copyset("E21", "E21fam", fam="".join(" ".join(l.split()[:2] + ([ids[i - 1], ids[i - 2]] if i % 4 == 3 else ["0", "0"]) + l.split()[4:]) + "\n" for i, l in enumerate(lines)))

    # --extract lists
    def lst(nm, names, pre="", sep="\n", end="\n"):
        open(f"{DATA}/{nm}", "w", newline="").write(pre + sep.join(names) + end)
    def names(fs):
        return [r_[1] for r_ in read_bim(f"{DATA}/{fs}.bim")] if not fs.startswith("E") else [l.split()[1] for l in open(f"{DATA}/{fs}.bim")]
    for fs in ("S1", "S2", "S3", "E21", "E17", "Emulti", "S6"):
        nm = names(fs)
        sub = sorted(rnd.sample(nm, len(nm) // 2), key=nm.index)
        lst(f"x_{fs}_half.txt", sub)
        sub = rnd.sample(nm, len(nm) // 5) + ["notthere1", "rs0", "x" + nm[0]]
        lst(f"x_{fs}_shuffled.txt", sub)
    nm = names("S1")
    lst("x_S1_crlf.txt", nm[::3], sep="\r\n", end="\r\n")
    lst("x_S1_bom.txt", nm[::2], pre="﻿")
    lst("x_S1_oneline.txt", nm[1::4], sep=" ", end="\n")
    lst("x_S1_twice.txt", nm[::5] + nm[::5])
    lst("x_none.txt", ["nothere", "nope"])
    lst("x_empty.txt", [], end="")
    lst("x_S1_one.txt", nm[:1])
    lst("x_S1dup.txt", [r_[1] for r_ in read_bim(f"{DATA}/S1dup.bim")][:200])

# ------------------------------------------------------------------ calls
SETS = {  # fileset: chromosome sizes (for choosing windows)
    "S1": 1200, "S2": 1000, "S3": 600, "S4": 120, "S6": 60, "E21": 1700, "E6": 3000, "E2": 2000, "E17": 3000, "Emulti": 1500,
}

def rand_window(maxv):
    if rnd.random() < 0.35:
        w = rnd.choice([1, 2, 5, 10, 20, 50, 100, 250, 500, 1000, rnd.randint(1, 300)])
        form = rnd.choice(["{}kb", "{} kb", "{}KB", "{} Kb"])
        if w == 1 and "{}kb" == form: form = "{} kb"
        step = 1 if rnd.random() < 0.75 else rnd.randint(2, 10)
        return form.format(w).split(" "), step
    w = rnd.choice([2, 3, 5, 10, 20, 50, 100, 200, rnd.randint(2, 400)])
    step = rnd.choice([1, 1, 2, 5, w // 2 or 1, w, rnd.randint(1, w)])
    return [str(w)], step

def rand_thresh():
    return rnd.choice(["0", "0.001", "0.05", "0.1", "0.2", "0.5", "0.8", "0.9", "0.99", "0.999", "%.3f" % rnd.random(), "2e-1"])

def make_calls():
    calls = []   # (id, expect, args)
    def add(name, args, expect="ok"):
        calls.append((name, expect, args))
    k = 0
    for fs in SETS:
        reps = 14 if fs.startswith("S") else 8
        for _ in range(reps):
            k += 1
            mode = rnd.choice(["--indep-pairwise", "--indep-pairphase"])
            win, step = rand_window(SETS[fs])
            if win[-1].isdigit() and len(win) == 1 and step > int(win[0]):
                step = int(win[0])
            args = ["--bfile", f"../../data/{fs}", mode] + win + [str(step), rand_thresh()]
            if rnd.random() < 0.3:
                args += ["--keep-allele-order"]
            if fs in ("S1", "S2", "S3", "E21", "E17", "Emulti", "S6") and rnd.random() < 0.3:
                args += ["--extract", f"../../data/x_{fs}_{rnd.choice(['half', 'shuffled'])}.txt"]
            add(f"r{k:03d}_{fs}", args)
    # each fileset with the defaults a user would type, both modes, with and without --keep-allele-order
    for fs in list(SETS) + ["S1dup", "S1neg", "S1chr", "S1cm", "S1ties", "S1orph", "S1pheno", "S4twofounders", "S4zero", "E21fam", "S1split", "S1unsorted"]:
        for mode in ("--indep-pairwise", "--indep-pairphase"):
            add(f"d_{fs}_{mode[8:]}", ["--bfile", f"../../data/{fs}", mode, "50", "5", "0.2"])
            add(f"d_{fs}_{mode[8:]}_kb", ["--bfile", f"../../data/{fs}", mode, "200kb", "1", "0.1"])
        add(f"d_{fs}_kao", ["--bfile", f"../../data/{fs}", "--indep-pairwise", "100", "10", "0.3", "--keep-allele-order"])
    # option order, forms of the window, flags before the command
    b = ["--bfile", "../../data/S1"]
    add("f_order", ["--out", "out", "--keep-allele-order", "--indep-pairphase", "30", "3", "0.4"] + b)
    add("f_k_suffix", b + ["--indep-pairwise", "50k", "5", "0.2"])
    add("f_decimal_window", b + ["--indep-pairwise", "50.5", "5", "0.2"])
    add("f_plus_window", b + ["--indep-pairwise", "+50", "5", "0.2"])
    add("f_1_kb", b + ["--indep-pairwise", "1", "kb", "1", "0.2"])
    add("f_KB_sep", b + ["--indep-pairphase", "20", "KB", "1", "0.2"])
    add("f_thresh_exp", b + ["--indep-pairwise", "50", "5", "1e-1"])
    add("f_thresh_zero_kb", b + ["--indep-pairphase", "10kb", "1", "0"])
    add("f_thresh_near1", b + ["--indep-pairwise", "50", "5", "0.9999999"])
    add("f_window2_step1", b + ["--indep-pairwise", "2", "1", "0.2"])
    add("f_window2_step2", b + ["--indep-pairphase", "2", "2", "0.2"])
    add("f_step_eq_window", b + ["--indep-pairwise", "37", "37", "0.3"])
    add("f_kb_step5", b + ["--indep-pairwise", "100kb", "5", "0.2"])
    add("f_kb_step_big", b + ["--indep-pairphase", "50kb", "60", "0.2"])
    add("f_kb_huge", ["--bfile", "../../data/S3", "--indep-pairwise", "100000kb", "1", "0.5"])
    add("f_window_whole_chrom", ["--bfile", "../../data/S4", "--indep-pairwise", "500", "1", "0.5"])
    add("f_ties_kb0", ["--bfile", "../../data/S1ties", "--indep-pairwise", "1", "kb", "1", "0.2"])
    add("f_ties_pp", ["--bfile", "../../data/S1ties", "--indep-pairphase", "5kb", "1", "0.2"])
    add("f_threads", b + ["--indep-pairwise", "50", "5", "0.2", "--threads", "2"])
    # step above window: on a chromosome no larger than the window (ported) and larger (refused)
    add("s_step_gt_window_small", ["--bfile", "../../data/S4", "--indep-pairwise", "150", "200", "0.2"])
    add("s_step_gt_window_small_pp", ["--bfile", "../../data/S6", "--indep-pairphase", "80", "100", "0.3"])
    add("s_step_gt_window_large", b + ["--indep-pairwise", "50", "60", "0.2"], "refuse")
    add("s_step_gt_window_large_pp", b + ["--indep-pairphase", "10", "11", "0.2"], "refuse")
    # --extract
    for x in ("crlf", "bom", "oneline", "twice", "one"):
        add(f"x_{x}", b + ["--indep-pairwise", "40", "4", "0.25", "--extract", f"../../data/x_S1_{x}.txt"])
    add("x_none", b + ["--indep-pairwise", "40", "4", "0.25", "--extract", "../../data/x_none.txt"])
    add("x_empty", b + ["--indep-pairwise", "40", "4", "0.25", "--extract", "../../data/x_empty.txt"])
    add("x_missing_file", b + ["--indep-pairwise", "40", "4", "0.25", "--extract", "../../data/x_absent.txt"])
    add("x_dup_panel", ["--bfile", "../../data/S1dup", "--indep-pairwise", "40", "4", "0.25", "--extract", "../../data/x_S1dup.txt"])
    add("x_two_files", b + ["--indep-pairwise", "40", "4", "0.25", "--extract", "../../data/x_S1_half.txt", "../../data/x_S1_one.txt"])
    add("x_flag_twice", b + ["--extract", "../../data/x_S1_half.txt", "--indep-pairwise", "40", "4", "0.25", "--extract", "../../data/x_S1_one.txt"])
    # samples
    for fs in ("S4nofounder", "S4onefounder", "S4twofounders"):
        for mode in ("--indep-pairwise", "--indep-pairphase"):
            add(f"n_{fs}_{mode[8:]}", ["--bfile", f"../../data/{fs}", mode, "20", "2", "0.2"])
    # too few variants
    add("v_one", ["--bfile", "../../data/S4one", "--indep-pairwise", "20", "2", "0.2"])
    add("v_one_pp", ["--bfile", "../../data/S4one", "--indep-pairphase", "20", "2", "0.2"])
    add("v_zero_plus_one", ["--bfile", "../../data/S4zero", "--indep-pairwise", "20", "2", "0.2"])
    add("v_zero_plus_one_pp", ["--bfile", "../../data/S4zero", "--indep-pairphase", "20", "2", "0.2"])
    add("v_extract_one", b + ["--indep-pairwise", "20", "2", "0.2", "--extract", "../../data/x_S1_one.txt"])
    # damaged and malformed input
    for fs in ("S1five", "S1badcm", "S1trunc", "S1magic", "S1unsorted", "S1split"):
        add(f"m_{fs}", ["--bfile", f"../../data/{fs}", "--indep-pairwise", "50", "5", "0.2"])
    add("m_missing_fileset", ["--bfile", "../../data/nothere", "--indep-pairwise", "50", "5", "0.2"])
    # chromosomes outside the autosomes: the documents say autosomes only
    for fs in ("S1mt", "S1xy", "S1x", "S1y"):
        add(f"c_{fs}", ["--bfile", f"../../data/{fs}", "--indep-pairwise", "50", "5", "0.2"], "refuse")
    # command lines PLINK refuses
    bad = {
        "e_window1": ["1", "1", "0.2"], "e_1kb": ["1kb", "1", "0.2"], "e_0kb": ["0kb", "1", "0.2"], "e_step0": ["50", "0", "0.2"],
        "e_r2_1": ["50", "5", "1"], "e_r2_neg": ["50", "5", "-0.1"], "e_r2_text": ["50", "5", "0.2x"], "e_two_params": ["50", "5"],
        "e_five_params": ["50", "kb", "5", "0.2", "1"], "e_bad_seq": ["50", "kbx", "5", "0.2"], "e_window_text": ["abc", "5", "0.2"],
        "e_window0": ["0", "5", "0.2"], "e_neg_step": ["50", "-5", "0.2"],
    }
    for nm, p in bad.items():
        add(nm, b + ["--indep-pairwise"] + p)
    add("e_both", b + ["--indep-pairwise", "50", "5", "0.2", "--indep-pairphase", "50", "5", "0.2"])
    add("e_twice", b + ["--indep-pairwise", "50", "5", "0.2", "--indep-pairwise", "40", "5", "0.2"])
    add("e_no_bfile", ["--indep-pairwise", "50", "5", "0.2"])
    # documented as not ported: the program stops
    add("u_maf", b + ["--indep-pairwise", "50", "5", "0.2", "--maf", "0.05"], "refuse")
    add("u_geno", b + ["--indep-pairwise", "50", "5", "0.2", "--geno", "0.1"], "refuse")
    add("u_chr", b + ["--indep-pairwise", "50", "5", "0.2", "--chr", "2"], "refuse")
    add("u_exclude", b + ["--indep-pairwise", "50", "5", "0.2", "--exclude", "../../data/x_S1_one.txt"], "refuse")
    add("u_make_founders", b + ["--indep-pairwise", "50", "5", "0.2", "--make-founders"], "refuse")
    add("u_indep", b + ["--indep", "50", "5", "2"], "refuse")
    add("u_ld_xchr", b + ["--indep-pairwise", "50", "5", "0.2", "--ld-xchr", "2"], "refuse")
    add("u_with_r2", b + ["--indep-pairwise", "50", "5", "0.2", "--r2"], "refuse")
    add("u_allow_extra_chr", b + ["--indep-pairwise", "50", "5", "0.2", "--allow-extra-chr"], "refuse")
    return calls

# ------------------------------------------------------------------ the original
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

def run_original(calls, root):
    status = {}
    for name, _, args in calls:
        d = f"{root}/{name}"
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d)
        a = args if "--out" in args else args + ["--out", "out"]
        try:
            r = subprocess.run([PLINK] + a, cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=120)
            status[name] = r.returncode
        except subprocess.TimeoutExpired:
            status[name] = "timeout"
        if os.path.exists(f"{d}/out.log"):
            open(f"{d}/out.log.norm", "w").write(normalise_log(open(f"{d}/out.log").read()))
            os.remove(f"{d}/out.log")
        if os.path.exists(f"{d}/out.nosex"):
            os.remove(f"{d}/out.nosex")
    return status

def outputs(d):
    return {f: sha(f"{d}/{f}") for f in sorted(os.listdir(d))}

def inputs(args):
    out = []
    for i, a in enumerate(args):
        if a.startswith("../../data/"):
            p = os.path.join(DATA, a[len("../../data/"):])
            if args[i - 1] == "--bfile":
                for ext in ("bed", "bim", "fam"):
                    if os.path.exists(f"{p}.{ext}"): out.append((f"{a[11:]}.{ext}", sha(f"{p}.{ext}")))
            elif os.path.exists(p):
                out.append((a[11:], sha(p)))
    return out

def main():
    make_data()
    calls = make_calls()
    names = [c[0] for c in calls]
    assert len(names) == len(set(names))
    with open(f"{ROOT}/calls.tsv", "w") as f:
        f.write("id\texpect\targs\n")
        for name, expect, args in calls:
            f.write(f"{name}\t{expect}\t{' '.join(args)}\n")
    st1 = run_original(calls, EXP)
    st2 = run_original(calls, f"{ROOT}/expected_again")
    with open(f"{ROOT}/manifest.tsv", "w") as f:
        f.write("id\texpect\tstatus\treproducible\targs\tinputs\toutputs\n")
        for name, expect, args in calls:
            o1, o2 = outputs(f"{EXP}/{name}"), outputs(f"{ROOT}/expected_again/{name}")
            rep = "yes" if (o1 == o2 and st1[name] == st2[name]) else "no"
            ins = ",".join(f"{p}={h}" for p, h in inputs(args))
            outs = ",".join(f"{p}={h}" for p, h in o1.items())
            f.write(f"{name}\t{expect}\t{st1[name]}\t{rep}\t{' '.join(args)}\t{ins}\t{outs}\n")
    shutil.rmtree(f"{ROOT}/expected_again")

if __name__ == "__main__":
    main()
