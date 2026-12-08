#!/usr/bin/env python3
"""Held-out set for plink_fast (phase 1 of a review-port review).

Run from anywhere:  python3 make_set.py [inputs|calls|run|repro|manifest|all]

Everything is relative to the directory of this script (H). PLINK 1.9 v1.90b7.2 is
tools/plink; the public panel is panels/EUR.{bed,bim,fam} (symlinks to the 1000 Genomes EUR
fileset). Every call is run with cwd = H and relative paths, so paths printed in logs are
reproducible.

Kinds of call (calls.tsv):
  clump      PLINK 1.9 --clump      (expected = PLINK's files)
  r          PLINK 1.9 --extract --r square --keep-allele-order (expected = PLINK's files)
  batch      plink_fast clump --in TABLE ... ; expected = PLINK run on each trait's rows alone
  unported   options AGENTS.md says are not available: the tool is expected to stop
             (status 2 for an option, a stop for chrX); PLINK's output is recorded for
             information only.
"""
import hashlib, json, math, os, random, shutil, subprocess, sys, time

SEED = 20261208
H = os.path.dirname(os.path.abspath(__file__))
PLINK = os.path.join(H, "tools", "plink")
os.chdir(H)

R = random.Random(SEED)


def sh(args, cwd=H):
    r = subprocess.run(args, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    return r.returncode, r.stdout


def plink(args):
    """Run PLINK, return exit status and CPU seconds (children)."""
    t0 = os.times()
    p = subprocess.Popen([PLINK] + args, cwd=H, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    out, _ = p.communicate()
    t1 = os.times()
    cpu = (t1.children_user - t0.children_user) + (t1.children_system - t0.children_system)
    return p.returncode, out, cpu


# --------------------------------------------------------------------------- inputs
def read_bim(prefix):
    v = []
    with open(prefix + ".bim") as f:
        for line in f:
            t = line.split()
            v.append((t[0], t[1], int(t[3])))
    return v


def cut(out, extra):
    rc, o = sh([PLINK, "--bfile", "panels/EUR", "--keep-allele-order", "--make-bed",
                "--threads", "1", "--out", out] + extra)
    assert rc == 0, o.decode()


def copy_panel(src, dst):
    for e in ("bed", "bim", "fam"):
        shutil.copyfile(src + "." + e, dst + "." + e)


def make_panels():
    P = "inputs/panels"
    os.makedirs(P, exist_ok=True)
    cut(P + "/r7", ["--chr", "7", "--from-bp", "27000000", "--to-bp", "28500000"])
    cut(P + "/r15", ["--chr", "15", "--from-bp", "48000000", "--to-bp", "50000000"])
    cut(P + "/r3", ["--chr", "3", "--from-bp", "120000000", "--to-bp", "121000000"])
    with open(P + "/multi.ranges", "w") as f:
        f.write("2 60000000 60800000 a\n19 44000000 44700000 b\n22 30000000 30800000 c\n")
    cut(P + "/multi", ["--extract", "range", P + "/multi.ranges"])
    fam = [l.split()[:2] for l in open("panels/EUR.fam")]
    rr = random.Random(SEED + 1)
    k50 = rr.sample(fam, 50)
    with open(P + "/keep50.txt", "w") as f:
        f.writelines(f"{a} {b}\n" for a, b in k50)
    cut(P + "/small50", ["--keep", P + "/keep50.txt", "--chr", "12", "--from-bp", "6000000", "--to-bp", "7200000"])
    k5 = rr.sample(fam, 5)
    with open(P + "/keep5.txt", "w") as f:
        f.writelines(f"{a} {b}\n" for a, b in k5)
    cut(P + "/tiny5", ["--keep", P + "/keep5.txt", "--chr", "20", "--from-bp", "50000000", "--to-bp", "50150000"])

    # missing genotypes: r15 with 4 % of genotypes set missing, 20 variants 90 % missing,
    # 5 variants with no call at all.
    copy_panel(P + "/r15", P + "/miss")
    n = len(open(P + "/miss.fam").readlines())
    m = len(open(P + "/miss.bim").readlines())
    nb = (n + 3) // 4
    bed = bytearray(open(P + "/miss.bed", "rb").read())
    assert len(bed) == 3 + nb * m
    rm = random.Random(SEED + 2)
    heavy = set(rm.sample(range(m), 25))
    allmiss = set(list(heavy)[:5])
    for j in range(m):
        rate = 1.0 if j in allmiss else (0.9 if j in heavy else 0.04)
        base = 3 + j * nb
        for i in range(n):
            if rate >= 1.0 or rm.random() < rate:
                b = base + i // 4
                s = 2 * (i % 4)
                bed[b] = (bed[b] & ~(3 << s)) | (1 << s)
    open(P + "/miss.bed", "wb").write(bytes(bed))

    # non-founders, sexes, phenotypes, other family ids: r3
    copy_panel(P + "/r3", P + "/nonfound")
    rows = [l.split() for l in open(P + "/nonfound.fam")]
    rf = random.Random(SEED + 3)
    for i, r in enumerate(rows):
        r[0] = f"F{i // 3}"
        r[4] = rf.choice(["1", "2", "0"])
        r[5] = rf.choice(["-9", "1", "2", f"{rf.gauss(0, 1):.4f}"])
    for i in range(2, len(rows) - 2, 3):   # every third person a child of the two before
        if rf.random() < 0.6:
            rows[i][0] = rows[i - 1][0] = rows[i - 2][0]
            rows[i][2], rows[i][3] = rows[i - 2][1], rows[i - 1][1]
    for i in rf.sample(range(len(rows)), 15):  # parents named but absent from the file
        rows[i][2] = "ghostdad"
    open(P + "/nonfound.fam", "w").writelines(" ".join(r) + "\n" for r in rows)

    # odd .bim: space-delimited, duplicated IDs, '.' IDs, chr:pos:ref:alt names, cM values
    copy_panel(P + "/r7", P + "/oddbim")
    b = [l.split() for l in open(P + "/oddbim.bim")]
    ro = random.Random(SEED + 4)
    for i in ro.sample(range(len(b)), 30):
        b[i][1] = f"{b[i][0]}:{b[i][3]}:{b[i][4]}:{b[i][5]}"
    b[ro.randrange(len(b))][1] = "."   # one '.' only: PLINK's --clump stops on duplicate IDs
    for i, r in enumerate(b):
        r[2] = f"{int(r[3]) / 1e6:.6g}"
    open(P + "/oddbim.bim", "w").writelines("  ".join(r) + "\n" for r in b)
    # the same with duplicated IDs: several '.' and a neighbour's ID repeated
    copy_panel(P + "/oddbim", P + "/oddbim_dup")
    for i in ro.sample(range(len(b)), 6):
        b[i][1] = "."
    for i in ro.sample(range(1, len(b)), 6):
        b[i][1] = b[i - 1][1]
    open(P + "/oddbim_dup.bim", "w").writelines("\t".join(r) + "\n" for r in b)

    # simulated cohort with families, LD and missingness (simulate.py of the port-tool skill)
    rc, o = sh([sys.executable, "tools/simulate.py", "--n", "400", "--m", "4000", "--out", P + "/sim",
                "--k", "2", "--fst", "0.01", "--related", "0.3", "--missing", "0.01", "--ld", "0.995",
                "--spacing", "250", "--traits", "2", "--causal", "5", "--h2", "0.4", "--seed", str(SEED % 100000)])
    assert rc == 0, o.decode()

    # sex chromosome (not ported): tiny5's variants put on chromosome 23 / X
    copy_panel(P + "/tiny5", P + "/chrx")
    b = [l.split() for l in open(P + "/chrx.bim")]
    for r in b:
        r[0] = "23"
    open(P + "/chrx.bim", "w").writelines("\t".join(r) + "\n" for r in b)

    # damaged filesets
    D = "inputs/damaged"
    os.makedirs(D, exist_ok=True)
    copy_panel(P + "/tiny5", D + "/trunc")
    d = open(D + "/trunc.bed", "rb").read()
    open(D + "/trunc.bed", "wb").write(d[:-7])
    copy_panel(P + "/tiny5", D + "/magic")
    d = bytearray(open(D + "/magic.bed", "rb").read()); d[1] = 0x00
    open(D + "/magic.bed", "wb").write(bytes(d))
    copy_panel(P + "/tiny5", D + "/nofam")
    os.remove(D + "/nofam.fam")
    copy_panel(P + "/tiny5", D + "/shortfam")
    l = open(D + "/shortfam.fam").readlines()
    open(D + "/shortfam.fam", "w").writelines(l[:-1])
    copy_panel(P + "/tiny5", D + "/badbim")
    l = open(D + "/badbim.bim").readlines()
    l[3] = "20\tbroken_line_only_two_fields\n"
    open(D + "/badbim.bim", "w").writelines(l)
    copy_panel(P + "/tiny5", D + "/emptybim")
    open(D + "/emptybim.bim", "w").close()


def eur_windows():
    """Variants of a few windows of the whole panel (read once)."""
    want = {"1": (100000000, 112000000), "6": (31000000, 33500000), "22": (20000000, 26000000),
            "10": (5000000, 5600000), "2": (200000000, 230000000)}
    out = {k: [] for k in want}
    with open("panels/EUR.bim") as f:
        for line in f:
            c, i, _, p, _, _ = line.split("\t")
            if c in want:
                p = int(p)
                lo, hi = want[c]
                if lo <= p <= hi:
                    out[c].append((c, i, p))
    return out


# --------------------------------------------------------------------------- p-values
LOG10_2PI = math.log10(2 * math.pi)


def p_text_from_z(z, fmt, rng):
    """Two-sided p of z, written in the format fmt; below the smallest double from its log."""
    a = abs(z)
    p = math.erfc(a / math.sqrt(2))
    if p < 1e-300 or p == 0.0:
        # log10 p ~ log10(2 phi(a)/a) (Mills ratio), good enough for text
        l10 = math.log10(2) - a * a / 2 / math.log(10) - 0.5 * LOG10_2PI - math.log10(a)
        e = math.floor(l10)
        mant = 10 ** (l10 - e)
        if fmt in ("f8", "f4"):
            return "0." + "0" * int(fmt[1:])
        d = {"g": 6, "e3": 3, "E": 2, "sig2": 2, "r17": 16}.get(fmt, 4)
        s = f"{mant:.{d}f}".rstrip("0").rstrip(".") if fmt in ("g", "sig2") else f"{mant:.{d}f}"
        return f"{s}{'E' if fmt == 'E' else 'e'}{e}"
    return fmt_p(p, fmt)


def fmt_p(p, fmt):
    if fmt == "g":
        return f"{p:g}"
    if fmt == "e3":
        return f"{p:.3e}"
    if fmt == "E":
        return f"{p:.2E}"
    if fmt == "r17":
        return repr(p)
    if fmt == "sig2":
        return f"{p:.2g}"
    if fmt == "f8":
        return f"{p:.8f}"
    if fmt == "f4":
        return f"{p:.4f}"
    raise ValueError(fmt)


FMTS = ["g", "e3", "E", "r17", "sig2", "f8", "f4"]


def simulate_z(rng, vars_, n_causal, amp):
    pos = [v[2] for v in vars_]
    z = [rng.gauss(0, 1) for _ in vars_]
    if not vars_:
        return z
    for _ in range(n_causal):
        c = rng.randrange(len(vars_))
        eff = rng.choice(amp) * rng.choice([-1, 1])
        L = rng.choice([5000, 20000, 60000, 150000])
        for i in range(len(vars_)):
            d = abs(pos[i] - pos[c])
            if d < 6 * L:
                w = math.exp(-d / L) * (1.0 if i == c else rng.uniform(0.2, 1.0))
                z[i] += eff * w
    return z


def write_sumstats(path, rng, vars_, spec):
    """spec keys: frac, causal, amp, fmt ('mixed' allowed), layout, delim, eol, order,
    missing, dups, na, zero, tiny, ties, junk, lastnl, blank."""
    sel = [v for v in vars_ if rng.random() < spec.get("frac", 1.0)]
    if spec.get("maxn") and len(sel) > spec["maxn"]:
        sel = sorted(rng.sample(sel, spec["maxn"]), key=lambda v: (int(v[0]) if v[0].isdigit() else 99, v[2]))
    z = simulate_z(rng, sel, spec.get("causal", 2), spec.get("amp", [6, 10, 20]))
    rows = []
    for v, zz in zip(sel, z):
        f = spec.get("fmt", "g")
        if f == "mixed":
            f = rng.choice(FMTS)
        rows.append([v[0], v[1], str(v[2]), p_text_from_z(zz, f, rng), zz])
    # adversarial additions
    for k in range(spec.get("missing", 0)):
        rows.insert(rng.randrange(len(rows) + 1), [rng.choice(["1", "7", "22"]), f"rs99{rng.randrange(10**7):07d}",
                                                   str(rng.randrange(10**8)), rng.choice(["1e-12", "3e-9", "0.2", "4.5e-30"]), 9.0])
    for k in range(spec.get("dups", 0)):
        if rows:
            r = list(rng.choice(rows))
            r[3] = rng.choice(["1e-10", r[3], "0.5", "2e-8"])
            rows.insert(rng.randrange(len(rows) + 1), r)
    for tok, key in (("NA", "na"), ("0", "zero")):
        for k in range(spec.get(key, 0)):
            if rows:
                rng.choice(rows)[3] = tok if key != "na" else rng.choice(["NA", "nan", "NaN", "NA"])
    for k in range(spec.get("tiny", 0)):
        if rows:
            rng.choice(rows)[3] = rng.choice(["1e-400", "2.5e-320", "4.9e-324", "1e-308", "3.1e-1006", "2.2250738585072014e-308"])
    if spec.get("ties"):
        # several rows share exactly one p-value text
        if rows:
            t = rng.choice(["1e-10", "5e-08", "0.0001", "3.2e-15"])
            for r in rng.sample(rows, min(len(rows), spec["ties"])):
                r[3] = t
    for k in range(spec.get("junk", 0)):
        if rows:
            rng.choice(rows)[3] = rng.choice(["1e-5x", "-", ".", "1,5e-3", "+1e-7", ".5e-6", "1.e-9", "0x1p-30", "1e+0", "00.001"])
    if spec.get("order") == "random":
        rng.shuffle(rows)
    elif spec.get("order") == "p":
        rows.sort(key=lambda r: -abs(r[4]))
    lay = spec.get("layout", "min")
    if lay == "min":
        head = ["SNP", "P"]; cols = lambda r: [r[1], r[3]]
    elif lay == "full":
        head = ["CHR", "SNP", "BP", "A1", "A2", "BETA", "SE", "P"]
        cols = lambda r: [r[0], r[1], r[2], "A", "G", f"{r[4] * 0.01:.4f}", "0.0100", r[3]]
    elif lay == "pfirst":
        head = ["P", "SNP"]; cols = lambda r: [r[3], r[1]]
    elif lay == "extra":
        head = ["SNP", "CHR", "BP", "NMISS", "BETA", "STAT", "P", "NOTE"]
        cols = lambda r: [r[1], r[0], r[2], "503", f"{r[4] * 0.02:.5g}", f"{r[4]:.4f}", r[3], rng.choice(["x", "na", "P", "SNP"])]
    elif lay == "assoc":
        head = ["CHR", "SNP", "BP", "A1", "TEST", "NMISS", "BETA", "STAT", "P"]
        cols = lambda r: [r[0], r[1], r[2], "T", "ADD", "503", f"{r[4] * 0.02:.4g}", f"{r[4]:.4g}", r[3]]
    else:
        raise ValueError(lay)
    delim = spec.get("delim", " ")
    eol = spec.get("eol", "\n")
    lines = []

    def join(fields):
        if delim == "aligned":
            return " " + " ".join(f"{x:>12}" for x in fields) + " "
        if delim == "mixed":
            return "".join(x + rng.choice([" ", "\t", "  ", " \t"]) for x in fields).rstrip()
        if delim == "lead":
            return "   " + "\t".join(fields) + "  "
        return delim.join(fields)
    lines.append(join(head))
    for r in rows:
        lines.append(join(cols(r)))
    if spec.get("blank"):
        lines.insert(rng.randrange(2, len(lines) + 1) if len(lines) > 2 else len(lines), "")
    if spec.get("short") and len(lines) > 3:
        lines.insert(3, rows[0][1] if rows else "rsX")
    txt = eol.join(lines) + (eol if spec.get("lastnl", True) else "")
    with open(path, "w", newline="") as f:
        f.write(txt)
    return len(rows)


# --------------------------------------------------------------------------- calls
CALLS = []   # dicts: name, kind, args(list), extra


def add(name, kind, args, **extra):
    assert not any(c["name"] == name for c in CALLS), name
    CALLS.append(dict(name=name, kind=kind, args=args, **extra))


def opt_set(rng, defaults_ok=True):
    """Draw --clump-p1/r2/kb: each alone, several, or none; values in several spellings."""
    p1s = ["5e-8", "5e-08", "1e-6", "0.0001", "1e-4", "0.001", "0.01", "0.05", "1", "0.5", "1E-5", "5.0e-8", "1e-300", ".01"]
    r2s = ["0.001", "0.01", "0.05", "0.1", "0.2", "0.5", "0.8", "0.99", "0.999999", "0", ".3", "1e-3"]
    kbs = ["1", "10", "50", "250", "500", "1000", "10000", "0.5", "2.5", "1e4", "250.0", "100000", "0.001"]
    mode = rng.random()
    o = []
    use = [rng.random() < 0.6 for _ in range(3)]
    if mode < 0.08 and defaults_ok:
        use = [False, False, False]
    if use[0]: o += ["--clump-p1", rng.choice(p1s)]
    if use[1]: o += ["--clump-r2", rng.choice(r2s)]
    if use[2]: o += ["--clump-kb", rng.choice(kbs)]
    pairs = [o[i:i + 2] for i in range(0, len(o), 2)]
    rng.shuffle(pairs)
    return [x for p in pairs for x in p]


def make_clump_calls(panels):
    S = "inputs/ss"
    os.makedirs(S, exist_ok=True)
    rng = random.Random(SEED + 10)
    layouts = ["min", "full", "pfirst", "extra", "assoc"]
    delims = [" ", "\t", "aligned", "mixed", "lead", "  "]
    k = 0
    panel_names = ["r7", "r15", "r3", "multi", "small50", "tiny5", "miss", "nonfound", "oddbim", "sim"]
    weights = [3, 3, 2, 3, 2, 1, 2, 2, 2, 2]
    for _ in range(170):
        pn = rng.choices(panel_names, weights)[0]
        vars_ = panels[pn]
        spec = dict(
            frac=rng.choice([1.0, 0.5, 0.2, 0.05]),
            causal=rng.choice([0, 1, 2, 3, 6]),
            amp=rng.choice([[4, 6], [6, 10, 20], [30, 45], [10, 40, 60]]),
            fmt=rng.choice(FMTS + ["mixed", "mixed"]),
            layout=rng.choice(layouts),
            delim=rng.choice(delims),
            eol=rng.choice(["\n", "\n", "\n", "\r\n"]),
            order=rng.choice(["panel", "random", "p"]),
            lastnl=rng.random() < 0.85,
        )
        if rng.random() < 0.35: spec["missing"] = rng.choice([1, 3, 20])
        if rng.random() < 0.25: spec["dups"] = rng.choice([1, 4])
        if rng.random() < 0.25: spec["na"] = rng.choice([1, 5])
        if rng.random() < 0.2: spec["zero"] = rng.choice([1, 3])
        if rng.random() < 0.25: spec["tiny"] = rng.choice([1, 4])
        if rng.random() < 0.3: spec["ties"] = rng.choice([2, 5, 30])
        if rng.random() < 0.08: spec["junk"] = 1
        if rng.random() < 0.05: spec["blank"] = True
        if spec["layout"] == "pfirst" and spec["delim"] == "aligned":
            spec["delim"] = " "
        if spec["frac"] < 1 and len(vars_) * spec["frac"] < 5:
            spec["frac"] = 1.0
        if len(vars_) > 3000 and spec["frac"] == 1.0 and rng.random() < 0.5:
            spec["frac"] = 0.5
        k += 1
        name = f"clump_{k:03d}_{pn}"
        f = f"{S}/{name}.txt"
        write_sumstats(f, rng, vars_, spec)
        add(name, "clump", ["--bfile", f"inputs/panels/{pn}", "--clump", f] + opt_set(rng) + ["--out", f"run/{name}", "--threads", "1"],
            category="random", spec=spec, inputs=[f"inputs/panels/{pn}.bed", f"inputs/panels/{pn}.bim", f"inputs/panels/{pn}.fam", f])

    # the whole public panel: windows of chr 1, 2, 6, 10, 22, and several chromosomes in one file
    W = panels["EUR"]
    eur_in = ["panels/EUR.bed", "panels/EUR.bim", "panels/EUR.fam"]
    for j in range(22):
        chs = rng.choice([["1"], ["6"], ["22"], ["10"], ["2"], ["1", "22"], ["6", "10", "22"], ["2", "6"]])
        vs = [v for c in chs for v in W[c]]
        spec = dict(frac=rng.choice([0.3, 0.1, 0.03]), causal=rng.choice([2, 5, 10]), amp=[6, 12, 25, 45],
                    fmt=rng.choice(FMTS + ["mixed"]), layout=rng.choice(layouts), delim=rng.choice([" ", "\t", "aligned"]),
                    order=rng.choice(["panel", "random"]), missing=rng.choice([0, 5]), tiny=rng.choice([0, 2]),
                    ties=rng.choice([0, 0, 10]), maxn=rng.choice([3000, 12000, 25000]))
        name = f"clump_eur_{j + 1:02d}_chr{'-'.join(chs)}"
        f = f"{S}/{name}.txt"
        write_sumstats(f, rng, vs, spec)
        o = opt_set(rng)
        add(name, "clump", ["--bfile", "panels/EUR", "--clump", f] + o + ["--out", f"run/{name}", "--threads", "1"],
            category="eur", spec=spec, inputs=eur_in + [f])

    # targeted cases on r7
    r7 = panels["r7"]
    base = ["--bfile", "inputs/panels/r7"]
    pin = ["inputs/panels/r7.bed", "inputs/panels/r7.bim", "inputs/panels/r7.fam"]

    def t(name, content, opts, cat="targeted", panel=None, binary=False):
        f = f"{S}/{name}.txt"
        with open(f, "wb" if binary else "w", newline="" if not binary else None) as h:
            h.write(content)
        b = base if panel is None else ["--bfile", panel]
        ins = pin if panel is None else [panel + ".bed", panel + ".bim", panel + ".fam"]
        add(name, "clump", b + ["--clump", f] + opts + ["--out", f"run/{name}", "--threads", "1"], category=cat, inputs=ins + [f])

    ids = [v[1] for v in r7]
    blk = ids[1000:1040]
    t("t_ties_all_equal", "SNP P\n" + "".join(f"{i} 1e-10\n" for i in blk), ["--clump-r2", "0.1"])
    t("t_ties_zero", "SNP P\n" + "".join(f"{i} 0\n" for i in blk), ["--clump-r2", "0.1"])
    t("t_ties_zero_and_tiny", "SNP P\n" + "".join(f"{i} {['0', '1e-400', '0.0', '4.9e-324', '1e-330'][n % 5]}\n" for n, i in enumerate(blk)), ["--clump-r2", "0.2"])
    t("t_ties_rev_order", "SNP P\n" + "".join(f"{i} 1e-10\n" for i in reversed(blk)), ["--clump-r2", "0.1"])
    t("t_tie_texts_differ", "SNP P\n" + "".join(f"{i} {['1e-10', '1.0e-10', '1E-10', '0.0000000001', '10e-11'][n % 5]}\n" for n, i in enumerate(blk)), ["--clump-r2", "0.1"])
    t("t_near_ties", "SNP P\n" + "".join(f"{i} {1e-10 * (1 + n * 1e-16)!r}\n" for n, i in enumerate(blk)), ["--clump-r2", "0.1"])
    t("t_p_equal_p1", "SNP P\n" + "".join(f"{i} {['1e-4', '0.0001', '0.00010000000000000001', '0.000100001', '9.9999e-5'][n % 5]}\n" for n, i in enumerate(blk)), [])
    t("t_p_equal_p1_b", "SNP P\n" + "".join(f"{i} 5e-8\n" for i in blk[:5]) + "".join(f"{i} 5e-8\n" for i in ids[2000:2005]), ["--clump-p1", "5e-8"])
    t("t_p_one", "SNP P\n" + "".join(f"{i} 1\n" for i in blk), ["--clump-p1", "1"])
    t("t_p_gt1", "SNP P\n" + f"{blk[0]} 1e-9\n{blk[1]} 1.0000001\n", [], cat="hard_input")
    t("t_p_neg", "SNP P\n" + f"{blk[0]} 1e-9\n{blk[1]} -0.1\n", [], cat="hard_input")
    t("t_p_negzero", "SNP P\n" + f"{blk[0]} 1e-9\n{blk[1]} -0\n", [], cat="targeted")
    t("t_p_inf", "SNP P\n" + f"{blk[0]} 1e-9\n{blk[1]} inf\n", [], cat="hard_input")
    t("t_p_nan_tokens", "SNP P\n" + "".join(f"{i} {['NA', 'nan', 'NaN', '-nan', 'N/A', '.', '-', '', 'na'][n % 9]}\n" for n, i in enumerate(blk[:9])) + f"{blk[20]} 1e-8\n", [])
    t("t_p_junk", "SNP P\n" + "".join(f"{i} {['1e-5x', 'abc', '1,5e-6', '+2e-7', '.3e-6', '1.e-9', '0x1p-30', '1e+0', '00.00001', '1d-5', '5e-8 ', ' 1e-9'][n % 12]}\n" for n, i in enumerate(blk[:24])), ["--clump-p1", "0.01"])
    t("t_p_long_digits", "SNP P\n" + "".join(f"{i} {'0.' + '0' * (n % 9) + '123456789012345678901234567890'}\n" for n, i in enumerate(blk)), ["--clump-p1", "0.5"])
    t("t_p_subnormals", "SNP P\n" + "".join(f"{i} {['5e-324', '2.4e-324', '2.5e-324', '1e-323', '2.225073858507201e-308', '2.2250738585072014e-308', '1e-307', '9.88e-324'][n % 8]}\n" for n, i in enumerate(blk[:16])), ["--clump-r2", "0.05"])
    t("t_p_huge_exponents", "SNP P\n" + "".join(f"{i} {['1e-99999', '1e-2147483649', '1e-4000000000', '0e5', '1e-0400'][n % 5]}\n" for n, i in enumerate(blk[:10])), [])
    t("t_dup_snp_rows", "SNP P\n" + "".join(f"{i} 1e-9\n{i} 1e-12\n" for i in blk[:8]) + f"{blk[0]} 0.5\n", ["--clump-r2", "0.1"])
    t("t_dup_snp_same_p", "SNP P\n" + "".join(f"{i} 1e-9\n{i} 1e-9\n" for i in blk[:8]), ["--clump-r2", "0.1"])
    t("t_none_in_panel", "SNP P\n" + "".join(f"rsZZ{n} 1e-20\n" for n in range(30)), [])
    t("t_some_not_in_panel", "SNP P\n" + "".join(f"rsZZ{n} 1e-20\n" for n in range(3)) + "".join(f"{i} 1e-9\n" for i in blk[:10]) + "".join(f"rsYY{n} 0.5\n" for n in range(3)), [])
    t("t_many_not_in_panel", "SNP P\n" + "".join(f"rsZZ{n} 1e-{(n % 40) + 5}\n" for n in range(400)) + "".join(f"{i} 1e-9\n" for i in blk[:10]), [])
    t("t_empty_result", "SNP P\n" + "".join(f"{i} 0.3\n" for i in blk), [])
    t("t_header_only", "SNP P\n", [])
    t("t_empty_file", "", [], cat="hard_input")
    t("t_only_newline", "\n", [], cat="hard_input")
    t("t_no_snp_col", "ID P\n" + f"{blk[0]} 1e-9\n", [], cat="hard_input")
    t("t_no_p_col", "SNP PVAL\n" + f"{blk[0]} 1e-9\n", [], cat="hard_input")
    t("t_lowercase_cols", "snp p\n" + f"{blk[0]} 1e-9\n", [], cat="hard_input")
    t("t_dup_p_col", "SNP P P\n" + f"{blk[0]} 1e-9 0.5\n", [], cat="hard_input")
    t("t_dup_snp_col", "SNP SNP P\n" + f"{blk[0]} {blk[1]} 1e-9\n", [], cat="hard_input")
    t("t_header_cols_PSNP_like", "SNP P_VALUE P SNPX\n" + "".join(f"{i} 0.9 1e-{n + 5} x\n" for n, i in enumerate(blk[:10])), [])
    t("t_crlf", "SNP\tP\r\n" + "".join(f"{i}\t1e-{n % 9 + 5}\r\n" for n, i in enumerate(blk)), ["--clump-r2", "0.2"])
    t("t_cr_only", "SNP P\r" + "".join(f"{i} 1e-9\r" for i in blk[:5]), [])
    t("t_no_final_newline", "SNP P\n" + "\n".join(f"{i} 1e-{n % 9 + 5}" for n, i in enumerate(blk)), ["--clump-r2", "0.2"])
    t("t_leading_blank_lines", "\n\nSNP P\n" + "".join(f"{i} 1e-9\n" for i in blk[:6]), [])
    t("t_blank_lines_inside", "SNP P\n" + "".join(f"{i} 1e-9\n\n" for i in blk[:6]), [])
    t("t_short_row", "CHR SNP BP P\n7 " + blk[0] + " 1 1e-9\n7 " + blk[1] + "\n7 " + blk[2] + " 1 1e-10\n", [])
    t("t_long_row", "SNP P\n" + f"{blk[0]} 1e-9 extra fields here\n{blk[1]} 1e-10\n", [])
    t("t_tabs_and_spaces", "  SNP \t\t P  \n" + "".join(f"\t {i}  \t  1e-{n % 7 + 5} \t\n" for n, i in enumerate(blk)), [])
    t("t_comment_like", "#SNP P\n" + f"{blk[0]} 1e-9\n", [], cat="hard_input")
    t("t_bom", "﻿SNP P\n" + "".join(f"{i} 1e-9\n" for i in blk[:5]), [])
    t("t_bom_second_col", "﻿P SNP\n" + "".join(f"1e-9 {i}\n" for i in blk[:5]), [])
    t("t_trailing_nul", ("SNP P\n" + "".join(f"{i} 1e-9\n" for i in blk[:5])).encode() + b"\x00\x00", [], binary=True)
    t("t_dot_and_colon_ids", "SNP P\n.\t1e-9\n7:27000000:A:G 1e-9\n" + f"{blk[0]} 1e-9\n", [])
    t("t_long_list", "SNP P\n" + "".join(f"{i} {p_text_from_z(rng.gauss(0, 2.5), 'g', rng)}\n" for i in ids), ["--clump-p1", "0.05", "--clump-r2", "0.05", "--clump-kb", "10000"])
    t("t_window_edge_kb1", "SNP P\n" + "".join(f"{v[1]} 1e-{(n % 13) + 6}\n" for n, v in enumerate(r7[500:700])), ["--clump-kb", "1", "--clump-r2", "0.01"])
    t("t_window_edge_kb_small", "SNP P\n" + "".join(f"{v[1]} 1e-{(n % 13) + 6}\n" for n, v in enumerate(r7[500:700])), ["--clump-kb", "0.25", "--clump-r2", "0.01"])
    t("t_r2_tiny", "SNP P\n" + "".join(f"{v[1]} 1e-{(n % 13) + 6}\n" for n, v in enumerate(r7[500:900])), ["--clump-r2", "1e-9"])
    t("t_r2_zero", "SNP P\n" + "".join(f"{v[1]} 1e-{(n % 13) + 6}\n" for n, v in enumerate(r7[500:900])), ["--clump-r2", "0"])
    t("t_option_repeated", "SNP P\n" + f"{blk[0]} 1e-9\n", ["--clump-r2", "0.1", "--clump-r2", "0.2"], cat="hard_input")
    # options out of range or malformed (PLINK exit 5)
    for nm, o in [("p1_zero", ["--clump-p1", "0"]), ("p1_gt1", ["--clump-p1", "1.5"]), ("p1_tiny", ["--clump-p1", "1e-400"]),
                  ("p1_text", ["--clump-p1", "abc"]), ("r2_one", ["--clump-r2", "1"]), ("r2_neg", ["--clump-r2", "-0.1"]),
                  ("kb_zero", ["--clump-kb", "0"]), ("kb_neg", ["--clump-kb", "-5"]), ("kb_tiny", ["--clump-kb", "0.0005"]),
                  ("p1_missing_value", ["--clump-p1"]), ("p1_nan", ["--clump-p1", "nan"]), ("kb_inf", ["--clump-kb", "inf"]),
                  ("r2_text_suffix", ["--clump-r2", "0.5x"])]:
        t(f"t_opt_{nm}", "SNP P\n" + f"{blk[0]} 1e-9\n", o, cat="hard_input")
    # missing files / panels
    f = f"{S}/t_ok_small.txt"
    open(f, "w").write("SNP P\n" + "".join(f"{i} 1e-9\n" for i in blk[:6]))
    add("t_missing_clump_file", "clump", base + ["--clump", f"{S}/does_not_exist.txt", "--out", "run/t_missing_clump_file", "--threads", "1"], category="hard_input", inputs=pin)
    add("t_missing_panel", "clump", ["--bfile", "inputs/panels/nopanel", "--clump", f, "--out", "run/t_missing_panel", "--threads", "1"], category="hard_input", inputs=[f])
    for d in ["trunc", "magic", "nofam", "shortfam", "badbim", "emptybim"]:
        ins = [p for p in (f"inputs/damaged/{d}.bed", f"inputs/damaged/{d}.bim", f"inputs/damaged/{d}.fam") if os.path.exists(p)]
        ff = f"{S}/t_dmg.txt"
        open(ff, "w").write("SNP P\n" + "".join(f"{v[1]} 1e-9\n" for v in panels["tiny5"][:30]))
        add(f"t_damaged_{d}_clump", "clump", ["--bfile", f"inputs/damaged/{d}", "--clump", ff, "--out", f"run/t_damaged_{d}_clump", "--threads", "1"], category="hard_input", inputs=ins + [ff])
    # no --out: PLINK writes plink.clumped
    add("t_no_out", "clump", base + ["--clump", f, "--threads", "1"], category="targeted", inputs=pin + [f], default_out=True)
    # directory as clump file
    os.makedirs(f"{S}/a_directory", exist_ok=True)
    add("t_clump_is_dir", "clump", base + ["--clump", f"{S}/a_directory", "--out", "run/t_clump_is_dir", "--threads", "1"], category="hard_input", inputs=pin)
    # simulate.py's own summary statistics (GWAS Catalog columns renamed to SNP and P)
    for tr in (1, 2):
        src = f"inputs/panels/sim.trait{tr}.sumstats.tsv"
        rows = [l.rstrip("\n").split("\t") for l in open(src)]
        hd = rows[0]
        ip, isn = hd.index("p_value"), hd.index("rsid")
        hd[ip], hd[isn] = "P", "SNP"
        ff = f"{S}/sim_trait{tr}.txt"
        open(ff, "w").writelines("\t".join(r) + "\n" for r in rows)
        for j, o in enumerate([[], ["--clump-p1", "5e-8", "--clump-r2", "0.1", "--clump-kb", "1000"], ["--clump-p1", "0.01", "--clump-r2", "0.01"]]):
            nm = f"t_simtrait{tr}_{j}"
            add(nm, "clump", ["--bfile", "inputs/panels/sim", "--clump", ff] + o + ["--out", f"run/{nm}", "--threads", "1"],
                category="targeted", inputs=["inputs/panels/sim.bed", "inputs/panels/sim.bim", "inputs/panels/sim.fam", ff])
    # oddbim: duplicated IDs and '.' as index variants
    ob = panels["oddbim_dup"]
    dupids = sorted({v[1] for v in ob if [w[1] for w in ob].count(v[1]) > 1})
    ff = f"{S}/t_oddbim_dups.txt"
    open(ff, "w").write("SNP P\n" + "".join(f"{i} 1e-{n + 8}\n" for n, i in enumerate(dupids)) + "".join(f"{v[1]} 1e-7\n" for v in ob[0:300:7]))
    add("t_oddbim_dups", "clump", ["--bfile", "inputs/panels/oddbim_dup", "--clump", ff, "--clump-r2", "0.1", "--out", "run/t_oddbim_dups", "--threads", "1"],
        category="targeted", inputs=["inputs/panels/oddbim_dup.bed", "inputs/panels/oddbim_dup.bim", "inputs/panels/oddbim_dup.fam", ff])
    ff = f"{S}/t_oddbim_dups_elsewhere.txt"
    open(ff, "w").write("SNP P\n" + "".join(f"{v[1]} 1e-{n % 9 + 6}\n" for n, v in enumerate(ob[2000:2200]) if [w[1] for w in ob].count(v[1]) == 1))
    add("t_oddbim_dups_elsewhere", "clump", ["--bfile", "inputs/panels/oddbim_dup", "--clump", ff, "--out", "run/t_oddbim_dups_elsewhere", "--threads", "1"],
        category="targeted", inputs=["inputs/panels/oddbim_dup.bed", "inputs/panels/oddbim_dup.bim", "inputs/panels/oddbim_dup.fam", ff])
    # miss: all-missing and heavily missing variants as index and as neighbours
    mi = panels["miss"]
    ff = f"{S}/t_miss_all.txt"
    open(ff, "w").write("SNP P\n" + "".join(f"{v[1]} {p_text_from_z(rng.gauss(0, 4), 'g', rng)}\n" for v in mi))
    for j, o in enumerate([["--clump-p1", "0.001", "--clump-r2", "0.05"], ["--clump-p1", "1", "--clump-r2", "0.5", "--clump-kb", "100"]]):
        add(f"t_miss_all_{j}", "clump", ["--bfile", "inputs/panels/miss", "--clump", ff] + o + ["--out", f"run/t_miss_all_{j}", "--threads", "1"],
            category="targeted", inputs=["inputs/panels/miss.bed", "inputs/panels/miss.bim", "inputs/panels/miss.fam", ff])
    # monomorphic variants in a panel of five people, as index variants
    tv = panels["tiny5"]
    ff = f"{S}/t_tiny5_all.txt"
    open(ff, "w").write("SNP P\n" + "".join(f"{v[1]} {['1e-9', '1e-12', '0.01', '1e-30'][n % 4]}\n" for n, v in enumerate(tv)))
    for j, o in enumerate([[], ["--clump-p1", "1", "--clump-r2", "0.01", "--clump-kb", "10000"]]):
        add(f"t_tiny5_all_{j}", "clump", ["--bfile", "inputs/panels/tiny5", "--clump", ff] + o + ["--out", f"run/t_tiny5_all_{j}", "--threads", "1"],
            category="targeted", inputs=["inputs/panels/tiny5.bed", "inputs/panels/tiny5.bim", "inputs/panels/tiny5.fam", ff])


def make_r_calls(panels):
    S = "inputs/ex"
    os.makedirs(S, exist_ok=True)
    rng = random.Random(SEED + 20)
    k = 0
    names = ["r7", "r15", "r3", "multi", "small50", "tiny5", "miss", "nonfound", "oddbim", "sim"]
    for _ in range(70):
        pn = rng.choice(names)
        vs = panels[pn]
        size = rng.choice([1, 2, 3, 10, 40, 150, 400, 800, 1500, 2000]) if rng.random() < 0.85 else len(vs)
        size = min(size, len(vs), 2000)
        mode = rng.choice(["contig", "random", "spread"])
        if mode == "contig":
            s = rng.randrange(len(vs) - size + 1)
            sel = vs[s:s + size]
        elif mode == "random":
            sel = rng.sample(vs, size)
        else:
            step = max(1, len(vs) // size)
            sel = vs[::step][:size]
        idl = [v[1] for v in sel]
        if rng.random() < 0.5:
            rng.shuffle(idl)
        if rng.random() < 0.25:
            idl += rng.sample(idl, min(len(idl), rng.choice([1, 5])))
        if rng.random() < 0.3:
            for n in range(rng.choice([1, 10, 200])):
                idl.insert(rng.randrange(len(idl) + 1), f"rsNOT{rng.randrange(10**8)}")
        style = rng.choice(["plain", "plain", "plain", "crlf", "tabs", "multi", "extra", "nonl"])
        if style == "plain":
            txt = "".join(i + "\n" for i in idl)
        elif style == "crlf":
            txt = "".join(i + "\r\n" for i in idl)
        elif style == "tabs":
            txt = "".join(f"\t {i} \t\n" for i in idl)
        elif style == "multi":
            txt = ""
            j = 0
            while j < len(idl):
                w = rng.choice([1, 2, 3])
                txt += " ".join(idl[j:j + w]) + "\n"
                j += w
        elif style == "extra":
            txt = "".join(f"{i} 7 12345 A G\n" for i in idl)
        else:
            txt = "\n".join(idl)
        k += 1
        name = f"r_{k:03d}_{pn}"
        f = f"{S}/{name}.txt"
        open(f, "w", newline="").write(txt)
        add(name, "r", ["--bfile", f"inputs/panels/{pn}", "--extract", f, "--r", "square", "--keep-allele-order", "--out", f"run/{name}", "--threads", "1"],
            category="random", inputs=[f"inputs/panels/{pn}.{e}" for e in ("bed", "bim", "fam")] + [f], spec=dict(size=size, mode=mode, style=style))
    # option order variants
    eur_in = ["panels/EUR.bed", "panels/EUR.bim", "panels/EUR.fam"]
    W = panels["EUR"]
    for j, (chs, size) in enumerate([(["1"], 1200), (["22"], 2000), (["1", "22"], 900), (["6"], 1500), (["2", "10"], 600),
                                     (["6", "10", "22"], 300), (["1"], 50), (["22"], 2)]):
        vs = [v for c in chs for v in W[c]]
        s = rng.randrange(len(vs) - size)
        sel = vs[s:s + size] if len(chs) == 1 else sorted(rng.sample(vs, size), key=lambda v: rng.random())
        f = f"{S}/r_eur_{j + 1}.txt"
        open(f, "w").write("".join(v[1] + "\n" for v in sel))
        name = f"r_eur_{j + 1}_chr{'-'.join(chs)}"
        order = [["--bfile", "panels/EUR"], ["--extract", f], ["--r", "square"], ["--keep-allele-order"], ["--out", f"run/{name}"], ["--threads", "1"]]
        if j % 2:
            rng.shuffle(order)
        add(name, "r", [x for o in order for x in o], category="eur", inputs=eur_in + [f])
    # a very long list: 60,000 IDs, 1,000 of them in the panel
    sel = W["22"][5000:6000]
    idl = [v[1] for v in sel] + [f"rsFAKE{n}" for n in range(59000)]
    rng.shuffle(idl)
    f = f"{S}/r_eur_longlist.txt"
    open(f, "w").write("".join(i + "\n" for i in idl))
    add("r_eur_longlist", "r", ["--bfile", "panels/EUR", "--extract", f, "--r", "square", "--keep-allele-order", "--out", "run/r_eur_longlist", "--threads", "1"], category="eur", inputs=eur_in + [f])

    def t(name, content, panel="r7", cat="targeted", extra_opts=None):
        f = f"{S}/{name}.txt"
        open(f, "w", newline="").write(content)
        p = f"inputs/panels/{panel}"
        add(name, "r", ["--bfile", p, "--extract", f, "--r", "square", "--keep-allele-order"] + (extra_opts or []) + ["--out", f"run/{name}", "--threads", "1"],
            category=cat, inputs=[f"{p}.bed", f"{p}.bim", f"{p}.fam", f])
    r7 = [v[1] for v in panels["r7"]]
    t("tr_one", r7[10] + "\n")
    t("tr_two_same", r7[10] + "\n" + r7[10] + "\n")
    t("tr_none_in_panel", "rsA\nrsB\n", cat="hard_input")
    t("tr_empty", "", cat="hard_input")
    t("tr_blank_lines", "\n\n" + r7[1] + "\n\n" + r7[2] + "\n\n")
    t("tr_tiny5_mono", "".join(v[1] + "\n" for v in panels["tiny5"]), panel="tiny5")
    t("tr_small50_all", "".join(v[1] + "\n" for v in panels["small50"][:1500]), panel="small50")
    t("tr_miss_heavy", "".join(v[1] + "\n" for v in panels["miss"]), panel="miss") if len(panels["miss"]) <= 2000 else None
    mi = panels["miss"]
    t("tr_miss_first1500", "".join(v[1] + "\n" for v in mi[:1500]), panel="miss")
    t("tr_nonfound_1000", "".join(v[1] + "\n" for v in panels["nonfound"][:1000]), panel="nonfound")
    t("tr_sim_all", "".join(v[1] + "\n" for v in panels["sim"][:2000]), panel="sim")
    ob = panels["oddbim_dup"]
    allid = [v[1] for v in ob]
    dupids = sorted({i for i in allid if allid.count(i) > 1})
    t("tr_oddbim_dups", "".join(i + "\n" for i in dupids) + "".join(v[1] + "\n" for v in ob[100:140]), panel="oddbim_dup")
    t("tr_oddbim_nodups", "".join(v[1] + "\n" for v in ob[:600] if allid.count(v[1]) == 1), panel="oddbim_dup")
    t("tr_multi_all_chr", "".join(v[1] + "\n" for v in panels["multi"][::4][:1800]), panel="multi")
    t("tr_case_mismatch", r7[5].upper() + "\n" + r7[6] + "\n")
    t("tr_bom", "﻿" + r7[5] + "\n" + r7[6] + "\n" + r7[7] + "\n")
    t("tr_cr_only", r7[5] + "\r" + r7[6] + "\r" + r7[7] + "\r")
    t("tr_option_order_extract_last", r7[5] + "\n" + r7[9] + "\n")
    add("tr_missing_extract", "r", ["--bfile", "inputs/panels/r7", "--extract", f"{S}/nofile.txt", "--r", "square", "--keep-allele-order", "--out", "run/tr_missing_extract", "--threads", "1"],
        category="hard_input", inputs=[f"inputs/panels/r7.{e}" for e in ("bed", "bim", "fam")])
    for d in ["trunc", "magic", "nofam", "shortfam", "badbim", "emptybim"]:
        ins = [p for p in (f"inputs/damaged/{d}.bed", f"inputs/damaged/{d}.bim", f"inputs/damaged/{d}.fam") if os.path.exists(p)]
        ff = f"{S}/tr_dmg.txt"
        open(ff, "w").write("".join(v[1] + "\n" for v in panels["tiny5"][:30]))
        add(f"tr_damaged_{d}", "r", ["--bfile", f"inputs/damaged/{d}", "--extract", ff, "--r", "square", "--keep-allele-order", "--out", f"run/tr_damaged_{d}", "--threads", "1"],
            category="hard_input", inputs=ins + [ff])


def make_batch_calls(panels):
    S = "inputs/batch"
    os.makedirs(S, exist_ok=True)
    rng = random.Random(SEED + 30)
    names = ["r7", "r15", "r3", "multi", "small50", "miss", "nonfound", "sim", "oddbim"]
    k = 0

    def trait_rows(vs, n, kind):
        sel = sorted(rng.sample(vs, min(n, len(vs))), key=lambda v: rng.random() if rng.random() < 0.3 else 0)
        z = simulate_z(rng, sel, rng.choice([0, 1, 3]), [5, 10, 30])
        rows = []
        for v, zz in zip(sel, z):
            rows.append([v[1], p_text_from_z(zz, rng.choice(FMTS) if kind == "mixed" else "g", rng)])
        return rows

    for b in range(26):
        pn = rng.choice(names)
        vs = panels[pn]
        ntr = rng.choice([1, 2, 5, 12, 30, 60])
        traits = []
        used = set()
        for t_ in range(ntr):
            tid = rng.choice([f"trait{t_ + 1}", f"ENSG{rng.randrange(10**11):011d}", f"{t_ + 1:03d}", f"{t_ + 1}", f"eqtl-{t_}.x", f"T_{t_}"])
            while tid in used:
                tid += "b"
            used.add(tid)
            kind = rng.choice(["normal", "normal", "normal", "mixed", "one", "empty", "absent", "tiny", "ties", "dups", "na"])
            if kind == "one":
                rows = trait_rows(vs, 1, "normal")
            elif kind == "absent":
                rows = [[f"rsABS{rng.randrange(10**7)}", "1e-30"] for _ in range(rng.choice([1, 4]))]
            elif kind == "empty":
                rows = [[v[1], f"{rng.uniform(0.2, 1):.4f}"] for v in rng.sample(vs, min(20, len(vs)))]
            else:
                rows = trait_rows(vs, rng.choice([5, 50, 300, 1500]), kind)
                if kind == "tiny":
                    for r in rng.sample(rows, min(3, len(rows))):
                        r[1] = rng.choice(["0", "1e-400", "3.3e-350", "5e-324"])
                if kind == "ties":
                    for r in rng.sample(rows, min(10, len(rows))):
                        r[1] = "2e-12"
                if kind == "dups":
                    for r in rng.sample(rows, min(3, len(rows))):
                        rows.append([r[0], rng.choice(["1e-11", r[1]])])
                if kind == "na":
                    for r in rng.sample(rows, min(3, len(rows))):
                        r[1] = "NA"
            traits.append((tid, kind, rows))
        # a trait PLINK stops on (p > 1) in a few batches
        if rng.random() < 0.15:
            traits.append(("bad_p", "error", [[vs[0][1], "1e-9"], [vs[1][1], "1.5"]]))
        layout = rng.choice(["std", "std", "std", "reordered", "custom", "extra"])
        interleave = rng.random() < 0.3
        lines = []
        for tid, kind, rows in traits:
            for r in rows:
                lines.append((tid, r[0], r[1]))
        if interleave:
            rng.shuffle(lines)
        if layout == "std":
            head = ["id", "rsid", "pval"]; fmt = lambda l: [l[0], l[1], l[2]]; cols = []
        elif layout == "reordered":
            head = ["pval", "beta", "rsid", "id"]; fmt = lambda l: [l[2], f"{rng.gauss(0, 0.1):.4f}", l[1], l[0]]; cols = []
        elif layout == "custom":
            head = ["SNP", "exposure", "P", "se"]; fmt = lambda l: [l[1], l[0], l[2], "0.01"]
            cols = ["--id-col", "exposure", "--snp-col", "SNP", "--p-col", "P"]
        else:
            head = ["chr", "id", "pos", "rsid", "pval", "note"]; fmt = lambda l: ["1", l[0], "100", l[1], l[2], "x y"]; cols = []
        k += 1
        name = f"batch_{k:02d}_{pn}"
        os.makedirs(f"{S}/{name}", exist_ok=True)
        tab = f"{S}/{name}/table.tsv"
        with open(tab, "w") as f:
            f.write("\t".join(head) + "\n")
            for l in lines:
                f.write("\t".join(fmt(l)) + "\n")
        o = opt_set(rng)
        # per trait: the file PLINK is run on (rows in table order), in order of first appearance
        order = []
        seen = set()
        for l in lines:
            if l[0] not in seen:
                seen.add(l[0]); order.append(l[0])
        sub = []
        for n, tid in enumerate(order):
            tf = f"{S}/{name}/trait_{n + 1:03d}.txt"
            with open(tf, "w") as f:
                f.write("SNP P\n")
                for l in lines:
                    if l[0] == tid:
                        f.write(f"{l[1]} {l[2]}\n")
            sub.append(dict(id=tid, file=tf, args=["--bfile", f"inputs/panels/{pn}", "--clump", tf] + o + ["--out", f"run/{name}.plink/trait_{n + 1:03d}", "--threads", "1"]))
        add(name, "batch", ["clump", "--bfile", f"inputs/panels/{pn}", "--in", tab] + cols + o + ["--out", f"run/{name}", "--threads", "1"],
            category="batch", inputs=[f"inputs/panels/{pn}.{e}" for e in ("bed", "bim", "fam")] + [tab], sub=sub)
    # batch on the whole panel, 15 traits on several chromosomes
    W = panels["EUR"]
    allv = W["1"] + W["22"] + W["6"]
    lines = []
    for t_ in range(15):
        c = rng.choice(["1", "22", "6"])
        rows = trait_rows(W[c], rng.choice([200, 2000]), "normal")
        lines += [(f"gene{t_}", r[0], r[1]) for r in rows]
    name = "batch_eur"
    os.makedirs(f"{S}/{name}", exist_ok=True)
    tab = f"{S}/{name}/table.tsv"
    open(tab, "w").write("id\trsid\tpval\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in lines))
    o = ["--clump-p1", "1e-6", "--clump-r2", "0.1", "--clump-kb", "1000"]
    sub = []
    order = []
    for l in lines:
        if l[0] not in order:
            order.append(l[0])
    for n, tid in enumerate(order):
        tf = f"{S}/{name}/trait_{n + 1:03d}.txt"
        open(tf, "w").write("SNP P\n" + "".join(f"{l[1]} {l[2]}\n" for l in lines if l[0] == tid))
        sub.append(dict(id=tid, file=tf, args=["--bfile", "panels/EUR", "--clump", tf] + o + ["--out", f"run/{name}.plink/trait_{n + 1:03d}", "--threads", "1"]))
    add(name, "batch", ["clump", "--bfile", "panels/EUR", "--in", tab] + o + ["--out", f"run/{name}", "--threads", "1"],
        category="batch", inputs=["panels/EUR.bed", "panels/EUR.bim", "panels/EUR.fam", tab], sub=sub)


def make_unported_calls(panels):
    S = "inputs/unported"
    os.makedirs(S, exist_ok=True)
    r7 = panels["r7"]
    f = f"{S}/ss.txt"
    open(f, "w").write("SNP P PALT\n" + "".join(f"{v[1]} 1e-{n % 20 + 3} 0.5\n" for n, v in enumerate(r7[300:700])))
    f2 = f"{S}/ss2.txt"
    open(f2, "w").write("SNP P\n" + "".join(f"{v[1]} 1e-{n % 15 + 3}\n" for n, v in enumerate(r7[600:900])))
    ex = f"{S}/ex.txt"
    open(ex, "w").write("".join(v[1] + "\n" for v in r7[100:160]))
    pin = [f"inputs/panels/r7.{e}" for e in ("bed", "bim", "fam")]
    B = ["--bfile", "inputs/panels/r7"]
    cases = [
        ("u_clump_p2", B + ["--clump", f, "--clump-p2", "0.05"]),
        ("u_clump_field", B + ["--clump", f, "--clump-field", "PALT"]),
        ("u_clump_snp_field", B + ["--clump", f, "--clump-snp-field", "SNP"]),
        ("u_clump_two_files", B + ["--clump", f, f2]),
        ("u_clump_two_files_comma", B + ["--clump", f + "," + f2]),
        ("u_clump_allow_overlap", B + ["--clump", f, "--clump-allow-overlap"]),
        ("u_clump_verbose", B + ["--clump", f, "--clump-verbose"]),
        ("u_clump_best", B + ["--clump", f, "--clump-best"]),
        ("u_clump_index_first", B + ["--clump", f, "--clump-index-first"]),
        ("u_r2_square", B + ["--extract", ex, "--r2", "square", "--keep-allele-order"]),
        ("u_r_table", B + ["--extract", ex, "--r", "--keep-allele-order"]),
        ("u_r_square_no_kao", B + ["--extract", ex, "--r", "square"]),
        ("u_r_square_spaces", B + ["--extract", ex, "--r", "square", "spaces", "--keep-allele-order"]),
        ("u_r_square_gz", B + ["--extract", ex, "--r", "square", "gz", "--keep-allele-order"]),
        ("u_r_square_bin4", B + ["--extract", ex, "--r", "square", "bin4", "--keep-allele-order"]),
        ("u_r_square0", B + ["--extract", ex, "--r", "square0", "--keep-allele-order"]),
        ("u_r_triangle", B + ["--extract", ex, "--r", "triangle", "--keep-allele-order"]),
        ("u_r_square_no_extract", ["--bfile", "inputs/panels/tiny5", "--r", "square", "--keep-allele-order"]),
        ("u_clump_with_maf", B + ["--clump", f, "--maf", "0.05"]),
        ("u_clump_with_extract", B + ["--clump", f, "--extract", ex]),
        ("u_clump_with_chr", B + ["--clump", f, "--chr", "7"]),
        ("u_clump_with_keep", B + ["--clump", f, "--keep", "inputs/panels/keep50.txt"]),
        ("u_clump_and_r", B + ["--clump", f, "--extract", ex, "--r", "square", "--keep-allele-order"]),
        ("u_r_with_maf", B + ["--extract", ex, "--r", "square", "--keep-allele-order", "--maf", "0.1"]),
        ("u_bed_bim_fam", ["--bed", "inputs/panels/r7.bed", "--bim", "inputs/panels/r7.bim", "--fam", "inputs/panels/r7.fam", "--clump", f]),
        ("u_nonfounders_r", B + ["--extract", ex, "--r", "square", "--keep-allele-order", "--nonfounders"]),
        ("u_chrX_clump", ["--bfile", "inputs/panels/chrx", "--clump", f"{S}/ssx.txt"]),
        ("u_chrX_r", ["--bfile", "inputs/panels/chrx", "--extract", f"{S}/exx.txt", "--r", "square", "--keep-allele-order"]),
        ("u_unknown_option", B + ["--clump", f, "--no-such-option"]),
        ("u_allow_no_sex", B + ["--clump", f, "--allow-no-sex"]),
    ]
    tv = panels["tiny5"]
    open(f"{S}/ssx.txt", "w").write("SNP P\n" + "".join(f"{v[1]} 1e-{n % 9 + 5}\n" for n, v in enumerate(tv[:40])))
    open(f"{S}/exx.txt", "w").write("".join(v[1] + "\n" for v in tv[:40]))
    for nm, a in cases:
        ins = list(pin)
        if "chrx" in " ".join(a):
            ins = [f"inputs/panels/chrx.{e}" for e in ("bed", "bim", "fam")]
        if "tiny5" in " ".join(a):
            ins = [f"inputs/panels/tiny5.{e}" for e in ("bed", "bim", "fam")]
        for x in a:
            if x.startswith("inputs/unported/") or x.startswith("inputs/panels/keep"):
                for y in x.split(","):
                    ins.append(y)
        add(nm, "unported", a + ["--out", f"run/{nm}", "--threads", "1"], category="unported", inputs=sorted(set(ins)))


def make_inputs_and_calls():
    for d in ("inputs", "run", "expected"):
        if os.path.exists(d):
            shutil.rmtree(d)
    make_panels()
    panels = {n: read_bim("inputs/panels/" + n) for n in
              ["r7", "r15", "r3", "multi", "small50", "tiny5", "miss", "nonfound", "oddbim", "oddbim_dup", "sim"]}
    panels["EUR"] = eur_windows()
    make_clump_calls(panels)
    make_r_calls(panels)
    make_batch_calls(panels)
    make_unported_calls(panels)
    with open("calls.json", "w") as f:
        json.dump(CALLS, f, indent=1)
    print(len(CALLS), "calls")


# --------------------------------------------------------------------------- running
def collect(prefix, dest):
    """Move PLINK's files of prefix into dest; return their names."""
    d, b = os.path.split(prefix)
    got = []
    for fn in sorted(os.listdir(d or ".")):
        if fn.startswith(b + ".") and not os.path.isdir(os.path.join(d, fn)):
            if fn[len(b) + 1:] in ("bed", "bim", "fam"):
                continue
            os.makedirs(dest, exist_ok=True)
            shutil.move(os.path.join(d, fn), os.path.join(dest, fn))
            got.append(fn)
    return got


def run_all(outroot="expected", only=None):
    calls = json.load(open("calls.json"))
    if os.path.exists("run"):
        shutil.rmtree("run")
    os.makedirs("run")
    total = 0.0
    res = {}
    for c in calls:
        if only and c["name"] not in only:
            continue
        dest = f"{outroot}/{c['name']}"
        if os.path.exists(dest):
            shutil.rmtree(dest)
        os.makedirs(dest)
        if c["kind"] == "batch":
            sub = []
            for n, s in enumerate(c["sub"]):
                os.makedirs(os.path.dirname(s["args"][s["args"].index("--out") + 1]), exist_ok=True)
                rc, out, cpu = plink(s["args"])
                total += cpu
                pref = s["args"][s["args"].index("--out") + 1]
                td = f"{dest}/trait_{n + 1:03d}"
                files = collect(pref, td)
                open(f"{td}/exit_status", "w").write(f"{rc}\n")
                open(f"{td}/stdout", "wb").write(out)
                sub.append(dict(id=s["id"], exit=rc, files=files))
            # expected rows of PREFIX.clumped.tsv: id, then the whitespace-split fields of each
            # data line of PLINK's .clumped, traits in order of first appearance
            with open(f"{dest}/expected_rows.tsv", "w") as f:
                for n, s in enumerate(sub):
                    cf = f"{dest}/trait_{n + 1:03d}/trait_{n + 1:03d}.clumped"
                    if os.path.exists(cf):
                        lines = [l.split() for l in open(cf) if l.strip()]
                        for l in lines[1:]:
                            f.write(s["id"] + "\t" + "\t".join(l) + "\n")
            with open(f"{dest}/expected_traits.tsv", "w") as f:
                f.write("id\ttrait_dir\tplink_exit\tn_clumps\n")
                for n, s in enumerate(sub):
                    cf = f"{dest}/trait_{n + 1:03d}/trait_{n + 1:03d}.clumped"
                    nc = sum(1 for l in open(cf) if l.strip()) - 1 if os.path.exists(cf) else 0
                    f.write(f"{s['id']}\ttrait_{n + 1:03d}\t{s['exit']}\t{nc}\n")
            ex = 1 if any(s["exit"] != 0 for s in sub) else 0
            open(f"{dest}/exit_status", "w").write(f"{ex}\n")
            res[c["name"]] = ex
            continue
        rc, out, cpu = plink(c["args"])
        total += cpu
        pref = c["args"][c["args"].index("--out") + 1] if "--out" in c["args"] else "plink"
        collect(pref, dest)
        open(f"{dest}/exit_status", "w").write(f"{rc}\n")
        open(f"{dest}/stdout", "wb").write(out)
        res[c["name"]] = rc
    shutil.rmtree("run")
    return total, res


# --------------------------------------------------------------------------- comparison helpers
EXCLUDE_PREFIXES = ("Hostname:", "Working directory:", "Start time:", "End time:", "Random number seed:")


def log_kept(lines):
    out = []
    for l in lines:
        s = l.rstrip("\n")
        if s.startswith(EXCLUDE_PREFIXES):
            continue
        if s.endswith("MB for main workspace.") and "MB RAM detected" in s:
            continue
        if s.startswith("Using ") and (s.endswith(" thread.") or s.endswith(" threads.") or "threads (no multithreaded" in s):
            continue
        out.append(s)
    return out


def repro():
    calls = json.load(open("calls.json"))
    pick = [c["name"] for c in calls if c["kind"] in ("clump", "r")]
    rr = random.Random(SEED + 99)
    pick = rr.sample(pick, 14)
    pick += [n for n in [c["name"] for c in calls] if n.startswith(("clump_eur_01", "r_eur_1_", "batch_01"))]
    total, _ = run_all("repro", set(pick))
    diffs = []
    for n in pick:
        a, b = f"expected/{n}", f"repro/{n}"
        for root, _, files in os.walk(a):
            for fn in files:
                pa = os.path.join(root, fn)
                pb = os.path.join(b, os.path.relpath(pa, a))
                if not os.path.exists(pb):
                    diffs.append((n, fn, "missing")); continue
                if fn.endswith(".log"):
                    if log_kept(open(pa).readlines()) != log_kept(open(pb).readlines()):
                        diffs.append((n, fn, "log differs"))
                elif fn == "stdout":
                    continue
                elif open(pa, "rb").read() != open(pb, "rb").read():
                    diffs.append((n, fn, "bytes differ"))
    print("repro calls:", len(pick), "cpu", round(total, 1), "diffs:", diffs)
    open("repro_result.txt", "w").write(f"calls\t{len(pick)}\n" + "".join(f"{n}\n" for n in pick) + f"differences\t{len(diffs)}\n" + "".join(f"{d}\n" for d in diffs))


# --------------------------------------------------------------------------- manifest
_hcache = {}


def sha(p):
    rp = os.path.realpath(p)
    if rp not in _hcache:
        h = hashlib.sha256()
        with open(rp, "rb") as f:
            for blk in iter(lambda: f.read(1 << 22), b""):
                h.update(blk)
        _hcache[rp] = h.hexdigest()
    return _hcache[rp]


def manifest():
    calls = json.load(open("calls.json"))
    with open("manifest.tsv", "w") as f:
        f.write("name\tkind\tcategory\texpected_exit\targs\tinputs\texpected_outputs\n")
        for c in calls:
            dest = f"expected/{c['name']}"
            ex = open(f"{dest}/exit_status").read().strip()
            ins = list(c["inputs"])
            if c["kind"] == "batch":
                ins += [s["file"] for s in c["sub"]]
            outs = []
            for root, _, files in os.walk(dest):
                for fn in sorted(files):
                    p = os.path.join(root, fn)
                    outs.append(f"{os.path.relpath(p, H)}={sha(p)}")
            outs.sort()
            f.write("\t".join([c["name"], c["kind"], c["category"], ex, json.dumps(c["args"]),
                               ";".join(f"{p}={sha(p)}" for p in ins), ";".join(outs)]) + "\n")
        f.write("#\ttools/plink=" + sha("tools/plink") + "\tcalls.json=" + sha("calls.json") + "\tmake_set.py=" + sha("make_set.py") + "\n")
    print("manifest.tsv", sha("manifest.tsv"))


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("inputs", "all"):
        make_inputs_and_calls()
    if what in ("run", "all"):
        t0 = time.time()
        total, res = run_all()
        open("cpu_seconds.txt", "w").write(f"{total:.2f}\n")
        print("PLINK CPU seconds", round(total, 1), "wall", round(time.time() - t0, 1))
    if what in ("repro", "all"):
        repro()
    if what in ("manifest", "all"):
        manifest()
