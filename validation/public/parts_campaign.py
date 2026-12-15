#!/usr/bin/env python3
"""The public campaign of the parts added after 0.3.0: the original and plink_fast on the same
public inputs, every file compared byte for byte, every run timed.

  python3 validation/public/parts_campaign.py PART --plink /path/plink --plink2 /path/plink2 \\
      --plink-fast target/release/plink_fast --bfile DATA/panel/EUR --table QTL/work/clumped/in.tsv \\
      --work WORK

PART is one of
  clump    the options of --clump: every N-th trait of the table (--every, default 45) under
           six sets of options, three of them with the trait split into two files (odd and even
           rows, with different column names), on the whole panel; and `plink_fast clump` with
           --clump-p2 on the table of the chosen traits against PLINK's single runs.
  ld       the LD reports of PLINK 1.9: matrices in six shapes and encodings for windows of
           200 to 4,000 consecutive variants; the table for whole chromosomes (default window,
           with-freqs on all 22; dprime-signed on 13 to 22; d with in-phase and a window of
           1,000 kb on 19 to 22), for subsets of
           two chromosomes with inter-chr, and for --ld-snp and --ld-snp-list; --ld for 220
           pairs of variants.
  prune    --indep-pairwise and --indep-pairphase, six settings, on each of the 22 chromosomes
           and on the whole panel.
  plink2   plink2's --r-unphased ... ref-based: single matrices for windows of 500 to 16,000
           variants and for --regions (default 300) regions drawn with a fixed seed, and
           `plink_fast ld` over those regions against plink2 run once per region.

The data are public (README.md here): the 1000 Genomes phase 3 European panel and the table of
variants, p-values and gene ids of mr_fast's public campaign. PLINK has filters and
plink_fast's PLINK 1.9 command line has none but --extract, so where a part needs one
chromosome the script first makes a fileset per chromosome with PLINK itself
(`plink --bfile PANEL --chr N --keep-allele-order --make-bed`, in WORK/chr); both programs then
read that fileset.

Every case is run five ways, one run at a time: the original with --threads 1 and with
--threads 4, and plink_fast with --plain, with --threads 1 and with --threads 4 (for the
`clump` part the original runs with four threads on every fourth trait only). Compared with
the original on one thread: the exit status, every output file, and for the PLINK 1.9 parts
the log (PLINK's without the lines plink_fast does not write: `keep`, the filter of
validation/key/make_key.sh). The original on four threads is compared with itself on one
(files and status). Output files are removed after the comparison unless they differ.

Writes WORK/PART_runs.tsv (one line per run: exit status, wall time, CPU time, peak memory),
WORK/PART_cases.tsv (the command line of every case, relative to its directory),
WORK/PART_summary.tsv, and WORK/PART_differences.txt when there are any; exits 1 on any
difference. Paths in the tables are relative: `panel/NAME` is the panel, `chr/chrN` a fileset
of one chromosome, `in/` the inputs the script wrote.
"""
import argparse, filecmp, json, os, random, re, shutil, subprocess, sys, time

MODES = ("orig1", "orig4", "plain", "threads1", "threads4")
DROP = ("Hostname:", "Working directory:", "Start time:", "Random number seed:", "Ambiguous sex IDs written",
        "Calculating allele frequencies", "Total genotyping rate", "Note: No phenotypes present", "End time",
        "Phenotype data is quantitative.")

def keep(path):
    """The lines of a PLINK log that plink_fast writes: `keep` of validation/key/make_key.sh."""
    try: lines = open(path, encoding="latin-1").read().split("\n")
    except OSError: return None
    out, opts, body, skip = [], False, False, False
    for l in lines:
        if body and l.strip():
            if skip: skip = False
            elif l.startswith("Among remaining phenotypes"): skip = not re.search(r"(controls\.|missing\.\))$", l)
            elif not (l.startswith(DROP) or "RAM detected" in l or re.match(r"Using .*thread", l)
                      or re.search(r" phenotype values? loaded from \.fam\.$", l)):
                out.append(l)
        if l.startswith("Options in effect:"): opts = True
        if opts and not l.strip(): body = True
    return "\n".join(out) + ("\n" if out else "")

RUNNER = None

def timed(cmd, cwd):
    """Run, and return (exit status, wall s, CPU s, peak memory MB) of this one child. The
    child is started by a small helper process, not by this one: the peak memory that wait4
    reports for a child is never below that of the process that started it, and this script
    can hold the variant table of the panel."""
    global RUNNER
    if RUNNER is None:
        RUNNER = subprocess.Popen([sys.executable, os.path.abspath(__file__), "--runner"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    RUNNER.stdin.write(json.dumps([cmd, cwd]) + "\n"); RUNNER.stdin.flush()
    return tuple(json.loads(RUNNER.stdout.readline()))

def runner():
    for line in sys.stdin:
        cmd, cwd = json.loads(line)
        t = time.time()
        p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        _, status, ru = os.wait4(p.pid, 0)
        print(json.dumps([os.waitstatus_to_exitcode(status), time.time() - t, ru.ru_utime + ru.ru_stime, ru.ru_maxrss / 1024]), flush=True)

def same_file(x, y):
    ex, ey = os.path.exists(x), os.path.exists(y)
    return (not ex and not ey) or (ex and ey and filecmp.cmp(x, y, shallow=False))

class Campaign:
    def __init__(self, part, a):
        self.part, self.a = part, a
        self.prog = {"plink": os.path.abspath(a.plink), "plink2": os.path.abspath(a.plink2) if a.plink2 else None,
                     "fast": os.path.abspath(a.plink_fast)}
        v = subprocess.run([self.prog["plink"], "--version"], capture_output=True, text=True).stdout
        if "v1.90b7.2 64-bit" not in v: sys.exit(f"not the pinned PLINK: {v}")
        if part == "plink2":
            if not a.plink2: sys.exit("--plink2 is needed for this part")
            v = subprocess.run([self.prog["plink2"], "--version"], capture_output=True, text=True).stdout
            if "v2.0.0-b.1.4 " not in v: sys.exit(f"not the pinned plink2: {v}")
        self.W = os.path.abspath(a.work)
        timed(["true"], "/")   # start the helper while this process is small
        self.bname = "panel/" + os.path.basename(a.bfile)
        self.top = os.path.join(self.W, part)
        os.makedirs(os.path.join(self.top, "in"), exist_ok=True)
        os.makedirs(os.path.join(self.W, "chr"), exist_ok=True)
        self.dirs = {m: os.path.join(self.top, m) for m in MODES}
        for d in list(self.dirs.values()) + [self.W]:
            if d != self.W:
                shutil.rmtree(os.path.join(d, "out"), ignore_errors=True); os.makedirs(os.path.join(d, "out"))
            for name, target in (("in", os.path.join(self.top, "in")), ("chr", os.path.join(self.W, "chr")),
                                 ("panel", os.path.dirname(os.path.abspath(a.bfile)))):
                link = os.path.join(d, name)
                if d != self.W or name == "panel":
                    if not os.path.lexists(link): os.symlink(target, link)
        self.runs, self.cases, self.wrong, self.files, self.logs, self.self4 = [], [], [], 0, 0, 0
        self.bim = None

    def inp(self, name): return os.path.join(self.top, "in", name)

    def chrom(self, c):
        """The fileset of one chromosome, cut from the panel by PLINK itself."""
        if not os.path.exists(os.path.join(self.W, "chr", f"chr{c}.bed")):
            r = subprocess.run([self.prog["plink"], "--bfile", self.bname, "--chr", str(c), "--keep-allele-order", "--make-bed",
                                "--out", f"chr/chr{c}"], cwd=self.W, capture_output=True)
            if r.returncode: sys.exit(f"PLINK could not cut chromosome {c}")
        return f"chr/chr{c}"

    def panel_bim(self):
        """(chromosome, name, position) of every variant of the panel, by chromosome."""
        if self.bim is None:
            self.bim = {}
            with open(self.a.bfile + ".bim") as f:
                for line in f:
                    x = line.split(); self.bim.setdefault(x[0], []).append((x[1], int(x[3])))
        return self.bim

    def command(self, mode, case):
        orig = mode.startswith("orig")
        prog = self.prog[case["prog"] if orig else "fast"]
        extra = ["--plain"] if mode == "plain" else ["--threads", mode[-1]]
        return [prog] + case["args"] + extra + ["--out", "out/" + case["name"]]

    def run(self, case, modes=MODES, keep_orig=False):
        """One case in every mode, compared with the original on one thread."""
        got = {}
        for m in modes:
            got[m] = timed(self.command(m, case), self.dirs[m])
            self.runs.append((case["group"], case["name"], case["size"], m) + got[m])
        out = lambda m, suffix: os.path.join(self.dirs[m], "out", case["name"] + suffix)
        differs = False
        for m in modes[1:]:
            tag = f"{m} {case['name']}"
            bad = []
            if got[m][0] != got["orig1"][0]: bad.append(f"exit status {got[m][0]}, the original's {got['orig1'][0]}")
            for s in case["files"]:
                if not same_file(out("orig1", s), out(m, s)): bad.append(f"{s} differs")
            if case["log"] and m != "orig4":
                want = keep(out("orig1", ".log"))
                try: have = open(out(m, ".log"), encoding="latin-1").read()
                except OSError: have = None
                if want is not None:
                    self.logs += 1
                    if have != want: bad.append(".log differs")
            if m == "orig4":
                self.self4 += bool(bad)
                for b in bad: self.wrong.append(f"the original against itself, {tag}: {b}: {' '.join(case['args'])}")
            else:
                for b in bad: self.wrong.append(f"{tag}: {b}: plink_fast {' '.join(self.command(m, case)[1:])}")
            differs = differs or bool(bad)
        n_files = sum(os.path.exists(out("orig1", s)) for s in case["files"])
        size = sum(os.path.getsize(out("orig1", s)) for s in case["files"] if os.path.exists(out("orig1", s)))
        self.files += n_files * (len([m for m in modes if not m.startswith("orig")]))
        self.cases.append((case["name"], case["group"], case["size"], case["prog"], " ".join(case["args"]),
                           got["orig1"][0], n_files, size))
        if not differs:
            for m in modes:
                if keep_orig and m == "orig1": continue
                for f in os.listdir(os.path.join(self.dirs[m], "out")):
                    if f.startswith(case["name"] + "."): os.remove(os.path.join(self.dirs[m], "out", f))
        if len(self.cases) % 25 == 0: self.save(); print(f"{self.part}: {len(self.cases)} cases done, {len(self.wrong)} differences", flush=True)

    def extra(self, group, name, size, mode, cmd, cwd):
        r = timed(cmd, cwd); self.runs.append((group, name, size, mode) + r); return r

    def save(self):
        p = lambda s: os.path.join(self.W, f"{self.part}_{s}")
        with open(p("runs.tsv"), "w") as f:
            f.write("group\tcase\tsize\trun\texit\twall_s\tcpu_s\tpeak_mb\n")
            for g, n, size, m, s, wall, cpu, mb in self.runs: f.write(f"{g}\t{n}\t{size}\t{m}\t{s}\t{wall:.3f}\t{cpu:.3f}\t{mb:.0f}\n")
        with open(p("cases.tsv"), "w") as f:
            f.write("case\tgroup\tsize\toriginal\tcommand\texit\tfiles\tbytes\n")
            for c in self.cases: f.write("\t".join(map(str, c)) + "\n")

    def finish(self):
        p = lambda s: os.path.join(self.W, f"{self.part}_{s}")
        self.save()
        groups = list(dict.fromkeys(r[0] for r in self.runs))
        singles = {r[0] for r in self.runs if r[3] == "orig1"}
        total = "all_single" if len(singles) < len(groups) else "all"
        with open(p("summary.tsv"), "w") as f:
            f.write("group\trun\truns\tcpu_s\twall_s\tpeak_mb\n")
            for g in groups + [total]:
                selected = singles if g == total else {g}
                for m in dict.fromkeys(r[3] for r in self.runs):
                    x = [r for r in self.runs if r[0] in selected and r[3] == m]
                    if x: f.write(f"{g}\t{m}\t{len(x)}\t{sum(r[6] for r in x):.2f}\t{sum(r[5] for r in x):.2f}\t{max(r[7] for r in x):.0f}\n")
            stops = sum(1 for c in self.cases if c[5] != 0)
            f.write(f"# cases: {len(self.cases)}; the original stops on {stops}; output files of plink_fast compared: {self.files}, logs: {self.logs}; "
                    f"runs of the original on four threads that differ from one: {self.self4}; differences: {len(self.wrong)}\n")
            for note in getattr(self, "notes", []): f.write(f"# {note}\n")
        print(open(p("summary.tsv")).read())
        if self.wrong:
            with open(p("differences.txt"), "w") as f: f.write("".join(w + "\n" for w in self.wrong))
            for w in self.wrong[:40]: print("DIFFERS", w)
        elif os.path.exists(p("differences.txt")): os.remove(p("differences.txt"))
        sys.exit(1 if self.wrong else 0)

# ---- the options of --clump ----------------------------------------------------------------------
def part_clump(c):
    a, rows = c.a, {}
    with open(a.table) as f:
        h = f.readline().rstrip("\n").split("\t"); ci, cs, cp = h.index("id"), h.index("rsid"), h.index("pval")
        for line in f:
            x = line.rstrip("\n").split("\t"); rows.setdefault(x[ci], []).append((x[cs], x[cp]))
    ids = sorted(rows)[::a.every]
    for i in ids:
        r = rows[i]
        with open(c.inp(i + ".txt"), "w") as f: f.write("SNP P GENE ROW\n" + "".join(f"{s} {p} {i} {k + 1}\n" for k, (s, p) in enumerate(r)))
        with open(c.inp(i + ".a.txt"), "w") as f: f.write("SNP P\n" + "".join(f"{s} {p}\n" for s, p in r[0::2]))
        with open(c.inp(i + ".b.txt"), "w") as f: f.write("RSID PVAL\n" + "".join(f"{s} {p}\n" for s, p in r[1::2]))
    with open(c.inp("chosen.tsv"), "w") as f:
        f.write("id\trsid\tpval\n" + "".join(f"{i}\t{s}\t{p}\n" for i in ids for s, p in rows[i]))
    print(f"{len(rows)} traits in the table; {len(ids)} chosen, {min(len(rows[i]) for i in ids)} to {max(len(rows[i]) for i in ids)} rows", flush=True)
    wide = ["--clump-p1", "1", "--clump-r2", "0.1", "--clump-kb", "10000"]
    p2 = ["--clump-p1", "1e-10", "--clump-p2", "1e-8", "--clump-r2", "0.1", "--clump-kb", "1000"]
    two = ["--clump-snp-field", "SNP", "RSID", "--clump-field", "P", "PVAL"]
    sets = {
        "p2": lambda i: ["--clump", f"in/{i}.txt"] + p2,
        "verbose": lambda i: ["--clump", f"in/{i}.txt"] + wide + ["--clump-p2", "1", "--clump-verbose", "--clump-annotate", "GENE,ROW", "--clump-allow-overlap"],
        "best": lambda i: ["--clump", f"in/{i}.txt"] + wide + ["--clump-best", "--clump-annotate", "ROW"],
        "two_files": lambda i: ["--clump", f"in/{i}.a.txt,in/{i}.b.txt"] + two + wide + ["--clump-p2", "1"],
        "two_replicate": lambda i: ["--clump", f"in/{i}.a.txt", f"in/{i}.b.txt"] + two + wide + ["--clump-p2", "1", "--clump-index-first", "--clump-replicate"],
        "two_best": lambda i: ["--clump", f"in/{i}.a.txt,in/{i}.b.txt"] + two + wide + ["--clump-index-first", "--clump-best", "--clump-verbose"],
    }
    for k, i in enumerate(ids):
        for s, make in sets.items():
            case = dict(name=f"{s}_{i}", group=s, size=len(rows[i]), prog="plink", args=["--bfile", c.bname] + make(i),
                        files=[".clumped", ".clumped.best"], log=True)
            c.run(case, MODES if k % 4 == 0 else tuple(m for m in MODES if m != "orig4"), keep_orig=(s == "p2"))
    # `plink_fast clump` with the four thresholds on the chosen traits: PLINK's file for every trait
    d = os.path.join(c.top, "many"); os.makedirs(os.path.join(d, "out"), exist_ok=True)
    if not os.path.lexists(os.path.join(d, "panel")): os.symlink(os.path.dirname(os.path.abspath(a.bfile)), os.path.join(d, "panel"))
    checked = compared = absent = bad = 0
    for mode, extra in (("plain", ["--plain"]), ("threads1", ["--threads", "1"]), ("threads4", ["--threads", "4"])):
        shutil.rmtree(os.path.join(d, "files"), ignore_errors=True)
        c.extra("clump_many", "chosen_traits", len(ids), mode, [c.prog["fast"], "clump", "--bfile", c.bname, "--in", c.inp("chosen.tsv")] + p2 +
                extra + ["--plink-files", "files", "--out", "out/chosen"], d)
        for i in ids:
            want = os.path.join(c.dirs["orig1"], "out", f"p2_{i}.clumped")
            got = os.path.join(d, "files", i + ".clumped")
            checked += 1
            have_want, have_got = os.path.exists(want), os.path.exists(got)
            if have_want and have_got:
                compared += 1
                if filecmp.cmp(want, got, shallow=False): continue
            elif not have_want and not have_got:
                absent += 1
                continue
            bad += 1
            c.wrong.append(f"plink_fast clump, {mode}, trait {i}: the trait's file differs from PLINK's single run with {' '.join(p2)}")
    c.notes = [f"traits: {len(ids)}; `plink_fast clump` with --clump-p2 on their table, three ways: "
               f"{checked} trait comparisons with PLINK's single runs, {compared} files compared, {absent} absent in both, {bad} differ"]

# ---- the LD reports ------------------------------------------------------------------------------
def part_ld(c):
    bim, rnd = c.panel_bim(), random.Random(20261209)
    def start(ch): return next(k for k, (_, pos) in enumerate(bim[ch]) if ch != "6" or pos >= 29_000_000)
    files_m = lambda args: [".ld.bin"] if ("bin" in args or "bin4" in args) else [".ld"]
    # matrices
    shapes = {"r_square": ["--r", "square"], "r2_square0_spaces": ["--r2", "square0", "spaces"], "r_triangle": ["--r", "triangle"],
              "r2_square_bin": ["--r2", "square", "bin"], "r_triangle_bin4": ["--r", "triangle", "bin4"],
              "r2_square_kao": ["--keep-allele-order", "--r2", "square"]}
    for ch in ("1", "6", "15", "22"):
        fs = c.chrom(ch)
        for n in (200, 1000, 2000, 4000):
            lst = f"win_chr{ch}_{n}.txt"
            with open(c.inp(lst), "w") as f: f.write("".join(v + "\n" for v, _ in bim[ch][start(ch):start(ch) + n]))
            for s, mod in shapes.items():
                c.run(dict(name=f"m_{s}_chr{ch}_{n}", group="matrix_" + str(n), size=n, prog="plink",
                           args=["--bfile", fs, "--extract", "in/" + lst] + mod, files=files_m(mod), log=True))
    # tables of whole chromosomes
    tables = [("table_default", ["--r2"], range(1, 23)),
              ("table_r_freqs", ["--r", "with-freqs", "--ld-window-r2", "0"], range(1, 23)),
              ("table_dprime", ["--r2", "dprime-signed", "with-freqs", "--ld-window", "100", "--ld-window-kb", "500", "--ld-window-r2", "0.5"], range(13, 23)),
              ("table_d_phase", ["--r", "d", "in-phase", "--ld-window", "20", "--ld-window-r2", "0"], (19, 20, 21, 22)),
              ("table_1000kb", ["--r2", "--ld-window-kb", "1000", "--ld-window", "99999", "--ld-window-r2", "0.8"], (19, 20, 21, 22))]
    for g, mod, chroms in tables:
        for ch in chroms:
            c.run(dict(name=f"{g}_chr{ch}", group=g, size=len(bim[str(ch)]), prog="plink", args=["--bfile", c.chrom(ch)] + mod, files=[".ld"], log=True))
    # inter-chr on subsets of two chromosomes, on the whole panel
    for x, y in (("1", "2"), ("6", "7"), ("15", "16"), ("21", "22")):
        lst = f"sub_chr{x}_chr{y}.txt"
        with open(c.inp(lst), "w") as f:
            f.write("".join(v + "\n" for ch in (x, y) for v, _ in bim[ch][start(ch):start(ch) + 1500]))
        for g, mod in (("table_inter_chr", ["--r2", "inter-chr", "--ld-window-r2", "0.2"]),
                       ("table_inter_chr_dprime", ["--r", "inter-chr", "dprime", "with-freqs", "--ld-window-r2", "0"])):
            c.run(dict(name=f"{g}_chr{x}_chr{y}", group=g, size=3000, prog="plink", args=["--bfile", c.bname, "--extract", "in/" + lst] + mod, files=[".ld"], log=True))
    # --ld-snp and --ld-snp-list
    for ch in ("1", "6", "15", "22"):
        fs, v = c.chrom(ch), bim[ch]
        for k in range(10):
            snp = v[rnd.randrange(len(v))][0]
            c.run(dict(name=f"table_ld_snp_chr{ch}_{k}", group="table_ld_snp", size=1, prog="plink",
                       args=["--bfile", fs, "--r2", "--ld-snp", snp, "--ld-window-kb", "1000", "--ld-window", "99999", "--ld-window-r2", "0"], files=[".ld"], log=True))
        lst = f"snplist_chr{ch}.txt"
        with open(c.inp(lst), "w") as f: f.write("".join(v[k][0] + "\n" for k in sorted(rnd.sample(range(len(v)), 100))))
        c.run(dict(name=f"table_ld_snp_list_chr{ch}", group="table_ld_snp_list", size=100, prog="plink",
                   args=["--bfile", fs, "--r2", "in-phase", "--ld-snp-list", "in/" + lst, "--ld-window-kb", "250", "--ld-window", "99999", "--ld-window-r2", "0.2"], files=[".ld"], log=True))
    # --ld for pairs of variants
    for ch in map(str, range(1, 23)):
        fs, v = c.chrom(ch), bim[ch]
        for k in range(10):
            i = rnd.randrange(len(v) - 60); j = i + rnd.randrange(1, 51)
            c.run(dict(name=f"ld_pair_chr{ch}_{k}", group="ld_pair", size=2, prog="plink",
                       args=["--bfile", fs, "--ld", v[i][0], v[j][0]] + (["hwe-midp"] if k % 2 else []), files=[], log=True))

# ---- pruning -------------------------------------------------------------------------------------
def part_prune(c):
    bim, seen = c.panel_bim(), set()
    with open(c.a.table) as f, open(c.inp("table_variants.txt"), "w") as g:
        h = f.readline().rstrip("\n").split("\t"); cs = h.index("rsid")
        for line in f:
            s = line.rstrip("\n").split("\t")[cs]
            if s and s not in seen: seen.add(s); g.write(s + "\n")
    settings = [("pairwise_50_5_0.2", ["--indep-pairwise", "50", "5", "0.2"]),
                ("pairwise_500kb_1_0.2", ["--indep-pairwise", "500kb", "1", "0.2"]),
                ("pairwise_1000_100_0.1", ["--indep-pairwise", "1000", "100", "0.1"]),
                ("pairphase_50_5_0.2", ["--indep-pairphase", "50", "5", "0.2"]),
                ("pairphase_200kb_1_0.5", ["--indep-pairphase", "200", "kb", "1", "0.5"]),
                ("pairwise_100kb_1_0.8_extract", ["--indep-pairwise", "100kb", "1", "0.8", "--extract", "in/table_variants.txt"])]
    for g, mod in settings:
        for ch in list(map(str, range(1, 23))) + ["all"]:
            fs = c.bname if ch == "all" else c.chrom(ch)
            c.run(dict(name=f"{g}_{'panel' if ch == 'all' else 'chr' + ch}", group=g + ("_panel" if ch == "all" else ""),
                       size=sum(map(len, bim.values())) if ch == "all" else len(bim[ch]), prog="plink",
                       args=["--bfile", fs] + mod, files=[".prune.in", ".prune.out"], log=True))

# ---- the LD matrix of plink2 ---------------------------------------------------------------------
def part_plink2(c):
    bim, rnd = c.panel_bim(), random.Random(20261209)
    files = [".unphased.vcor1.bin", ".unphased.vcor1.bin.vars"]
    def start(ch): return next(k for k, (_, pos) in enumerate(bim[ch]) if ch != "6" or pos >= 29_000_000)
    for ch in ("1", "6", "15", "22"):
        s = start(ch)
        for n in (500, 1000, 2000, 4000, 8000) + ((16000,) if ch == "6" else ()):
            win = ["--bfile", c.bname, "--chr", ch, "--from-bp", str(bim[ch][s][1]), "--to-bp", str(bim[ch][s + n - 1][1])]
            kinds = [("bin4", ["--maf", "0.01", "--r-unphased", "square", "bin4", "ref-based"])]
            if n <= 4000: kinds += [("bin", ["--maf", "0.01", "--r-unphased", "square", "bin", "ref-based"]),
                                    ("triangle", ["--maf", "0.05", "--r-unphased", "triangle", "bin4", "ref-based"]),
                                    ("nomaf_square0", ["--r-unphased", "square0", "bin4", "ref-based"])]
            for k, mod in kinds:
                c.run(dict(name=f"w_{k}_chr{ch}_{n}", group=f"window_{k}_{n}", size=n, prog="plink2", args=win + mod, files=files, log=False))
    # regions: drawn with a fixed seed, chromosomes in proportion to their variants
    chroms = list(map(str, range(1, 23))); weights = [len(bim[ch]) for ch in chroms]
    regions = []
    for k in range(c.a.regions):
        ch = rnd.choices(chroms, weights)[0]; length = rnd.choice((100_000, 250_000, 500_000, 1_000_000))
        a0 = rnd.randrange(bim[ch][0][1], bim[ch][-1][1]); regions.append((f"r{k + 1:03d}", ch, a0, a0 + length - 1))
    with open(c.inp("regions.tsv"), "w") as f:
        f.write("region_id\tchr\tstart\tend\n" + "".join(f"{r}\t{ch}\t{x}\t{y}\n" for r, ch, x, y in regions))
    count = {}
    for r, ch, x, y in regions:
        count[r] = sum(1 for _, pos in bim[ch] if x <= pos <= y)
        c.run(dict(name=r, group="region_single", size=count[r], prog="plink2",
                   args=["--bfile", c.bname, "--chr", ch, "--from-bp", str(x), "--to-bp", str(y), "--maf", "0.01", "--r-unphased", "square", "bin4", "ref-based"],
                   files=files, log=False), keep_orig=True)
    status = {x[0]: x[5] for x in c.cases}
    d = os.path.join(c.top, "many"); os.makedirs(os.path.join(d, "out"), exist_ok=True)
    if not os.path.lexists(os.path.join(d, "panel")): os.symlink(os.path.dirname(os.path.abspath(c.a.bfile)), os.path.join(d, "panel"))
    bad = compared = 0
    for mode, extra in (("plain", ["--plain"]), ("threads1", ["--threads", "1"]), ("threads4", ["--threads", "4"])):
        shutil.rmtree(os.path.join(d, "out"), ignore_errors=True); os.makedirs(os.path.join(d, "out"))
        st = c.extra("ld_many", "all_regions", len(regions), mode, [c.prog["fast"], "ld", "--bfile", c.bname, "--regions", c.inp("regions.tsv"),
                                                                    "--maf", "0.01"] + extra + ["--out", "out/many"], d)[0]
        table = {}
        try:
            with open(os.path.join(d, "out", "many.regions.tsv")) as f:
                h = f.readline().rstrip("\n").split("\t")
                for line in f:
                    x = dict(zip(h, line.rstrip("\n").split("\t"))); table[x["region_id"]] = x
        except OSError: pass
        if st != (1 if any(status[r] for r, *_ in regions) else 0):
            bad += 1; c.wrong.append(f"plink_fast ld, {mode}: exit status {st}")
        for r, *_ in regions:
            what = []
            if r not in table or int(table[r]["status"]) != status[r]: what.append(f"status {table.get(r, {}).get('status')}, plink2's {status[r]}")
            for s in files:
                compared += os.path.exists(os.path.join(c.dirs["orig1"], "out", r + s))
                if not same_file(os.path.join(c.dirs["orig1"], "out", r + s), os.path.join(d, "out", "many.ld", r + s)): what.append(f"{s} differs")
            for w in what: bad += 1; c.wrong.append(f"plink_fast ld, {mode}, region {r}: {w} (plink2's single run: see the case {r})")
    shutil.rmtree(os.path.join(d, "out"), ignore_errors=True)
    for m in ("orig1",): shutil.rmtree(os.path.join(c.dirs[m], "out"), ignore_errors=True)
    c.notes = [f"regions: {len(regions)}, {min(count.values())} to {max(count.values())} variants in the window; plink2 stops on {sum(1 for r, *_ in regions if status[r])}; "
               f"`plink_fast ld` three ways: {compared} region files compared with plink2's single runs, {bad} differences"]

def main():
    if sys.argv[1:] == ["--runner"]: return runner()
    a = argparse.ArgumentParser()
    a.add_argument("part", choices=("clump", "ld", "prune", "plink2"))
    for k in ("plink", "plink-fast", "bfile", "table", "work"): a.add_argument("--" + k, required=True)
    a.add_argument("--plink2"); a.add_argument("--every", type=int, default=45); a.add_argument("--regions", type=int, default=300)
    a = a.parse_args()
    c = Campaign(a.part, a)
    {"clump": part_clump, "ld": part_ld, "prune": part_prune, "plink2": part_plink2}[a.part](c)
    c.finish()

if __name__ == "__main__": main()
