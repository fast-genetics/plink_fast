#!/usr/bin/env python3
"""Time and memory against the size of the panel, on simulated cohorts: the original and
plink_fast, one command of every part, on one thread and on four, every run timed and every
file compared.

  python3 validation/synthetic/scaling.py --plink /path/plink --plink2 /path/plink2 \\
      --plink-fast target/release/plink_fast --work WORK [--reps 2] [--only NAME[,NAME]] [--keep] [--cohorts FILE]

The cohorts are the lines of cohorts.tsv beside this script (name, samples, variants, share
of missing genotypes). Each is made by simulate.py here (the reference simulator of the
port-tool skill, with --chromosomes added) with the settings of SETTINGS below: two
subpopulations that differ little, no relatives, common variants, LD between neighbouring
loci, four chromosomes, variants 1 kb apart, two simulated traits with their summary
statistics. Nothing of a cohort is committed; cohorts.tsv holds the SHA-256 of its genotype
file and of its two tables under the numpy version that made them, and the script stops when
a cohort it made under that version has other hashes. A cohort is removed after its runs
unless --keep is given.

The commands, each on the whole cohort (C is its fileset):
  clump          --bfile C --clump C.t1.txt --clump-p1 0.01 --clump-r2 0.1 --clump-kb 1000
  clump_options  --bfile C --clump C.t1.txt,C.t2.txt --clump-p1 0.01 --clump-p2 0.05
                 --clump-r2 0.1 --clump-kb 1000 --clump-verbose
  r_square       --bfile C --extract C.first2000.txt --r square --keep-allele-order
  ld_table       --bfile C --r2 dprime with-freqs --ld-window 50 --ld-window-kb 1000
                 --ld-window-r2 0.2
  prune          --bfile C --indep-pairwise 50 5 0.2
  plink2_matrix  --bfile C --chr 1 --from-bp 1 --to-bp 3999001 --maf 0.01
                 --r-unphased square bin4 ref-based          (plink2; 4,000 variants)
C.t1.txt and C.t2.txt are the variants and p-values of the two simulated traits (columns SNP
and P), C.first2000.txt the names of the first 2,000 variants.

Each command is run --reps times by the original with --threads 1 and --threads 4 and by
plink_fast with --threads 1 and --threads 4, one run at a time. After every run its exit
status, its files and (PLINK 1.9) its log are compared with the first run of the original on
one thread. Writes WORK/scaling_runs.tsv (one line per run: exit status, wall time, CPU time,
peak memory, files compared and files that differ) and WORK/scaling_cohorts.tsv (the cohorts
as made here, with their hashes), and exits 1 on any difference.
"""
import argparse, hashlib, os, re, shutil, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "public"))
from parts_campaign import keep, timed, same_file

SETTINGS = ["--k", "2", "--fst", "0.01", "--admixed", "0.3", "--related", "0", "--duplicates", "0", "--spectrum", "common",
            "--ld", "0.995", "--founders", "200", "--spacing", "1000", "--chromosomes", "4", "--traits", "2", "--causal", "10",
            "--h2", "0.1", "--seed", "1"]
MODES = (("orig1", True, "1"), ("orig4", True, "4"), ("threads1", False, "1"), ("threads4", False, "4"))

def commands(c):
    return [("clump", "plink", ["--bfile", c, "--clump", c + ".t1.txt", "--clump-p1", "0.01", "--clump-r2", "0.1", "--clump-kb", "1000"], [".clumped"]),
            ("clump_options", "plink", ["--bfile", c, "--clump", f"{c}.t1.txt,{c}.t2.txt", "--clump-p1", "0.01", "--clump-p2", "0.05",
                                        "--clump-r2", "0.1", "--clump-kb", "1000", "--clump-verbose"], [".clumped"]),
            ("r_square", "plink", ["--bfile", c, "--extract", c + ".first2000.txt", "--r", "square", "--keep-allele-order"], [".ld"]),
            ("ld_table", "plink", ["--bfile", c, "--r2", "dprime", "with-freqs", "--ld-window", "50", "--ld-window-kb", "1000", "--ld-window-r2", "0.2"], [".ld"]),
            ("prune", "plink", ["--bfile", c, "--indep-pairwise", "50", "5", "0.2"], [".prune.in", ".prune.out"]),
            ("plink2_matrix", "plink2", ["--bfile", c, "--chr", "1", "--from-bp", "1", "--to-bp", "3999001", "--maf", "0.01",
                                         "--r-unphased", "square", "bin4", "ref-based"], [".unphased.vcor1.bin", ".unphased.vcor1.bin.vars"])]

def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()

def main():
    a = argparse.ArgumentParser()
    for k in ("plink", "plink2", "plink-fast", "work"): a.add_argument("--" + k, required=True)
    a.add_argument("--reps", type=int, default=2); a.add_argument("--only"); a.add_argument("--keep", action="store_true")
    a.add_argument("--cohorts", default=os.path.join(HERE, "cohorts.tsv"))
    a = a.parse_args()
    prog = {"plink": os.path.abspath(a.plink), "plink2": os.path.abspath(a.plink2), "fast": os.path.abspath(a.plink_fast)}
    if "v1.90b7.2 64-bit" not in subprocess.run([prog["plink"], "--version"], capture_output=True, text=True).stdout: sys.exit("not the pinned PLINK")
    if "v2.0.0-b.1.4 " not in subprocess.run([prog["plink2"], "--version"], capture_output=True, text=True).stdout: sys.exit("not the pinned plink2")
    import numpy
    W = os.path.abspath(a.work); os.makedirs(os.path.join(W, "data"), exist_ok=True)
    dirs = {m: os.path.join(W, m) for m, _, _ in MODES}
    for d in dirs.values():
        shutil.rmtree(d, ignore_errors=True); os.makedirs(os.path.join(d, "out"))
        os.symlink(os.path.join(W, "data"), os.path.join(d, "data"))
    cohorts = [l.rstrip("\n").split("\t") for l in open(a.cohorts) if l.strip() and not l.startswith("#")]
    head, cohorts = cohorts[0], [dict(zip(cohorts[0], x)) for x in cohorts[1:]]
    if a.only: cohorts = [c for c in cohorts if c["cohort"] in a.only.split(",")]
    runs, made, wrong, n_files = [], [], [], 0
    for co in cohorts:
        name, c = co["cohort"], "data/" + co["cohort"]
        pre = os.path.join(W, "data", name)
        if not os.path.exists(pre + ".sim.txt"):
            r = subprocess.run([sys.executable, os.path.join(HERE, "simulate.py"), "--n", co["samples"], "--m", co["variants"], "--missing", co["missing"],
                                "--out", pre] + SETTINGS, capture_output=True, text=True)
            if r.returncode: sys.exit(f"simulate.py failed for {name}: {r.stderr}")
        got = {"numpy": numpy.__version__, "sha256_bed": sha(pre + ".bed"), "sha256_trait1": sha(pre + ".trait1.sumstats.tsv"),
               "sha256_trait2": sha(pre + ".trait2.sumstats.tsv")}
        made.append({**co, **got})
        if co.get("numpy") == got["numpy"] and any(co.get(k) and co[k] != got[k] for k in got):
            sys.exit(f"{name}: the files are not those of cohorts.tsv (same numpy version)")
        for t in ("1", "2"):
            with open(f"{pre}.trait{t}.sumstats.tsv") as f, open(f"{pre}.t{t}.txt", "w") as g:
                h = f.readline().rstrip("\n").split("\t"); cs, cp = h.index("rsid"), h.index("p_value")
                g.write("SNP P\n")
                for line in f:
                    x = line.rstrip("\n").split("\t")
                    if x[cp] != "NA": g.write(f"{x[cs]} {x[cp]}\n")
        with open(pre + ".bim") as f, open(pre + ".first2000.txt", "w") as g:
            for k, line in enumerate(f):
                if k < 2000: g.write(line.split()[1] + "\n")
        print(f"{name}: made", flush=True)
        for cmd, orig, args, files in commands(c):
            ref = lambda s: os.path.join(dirs["orig1"], "out", f"{name}_{cmd}_ref{s}")
            for rep in range(1, a.reps + 1):
                for mode, is_orig, threads in MODES:
                    out = os.path.join(dirs[mode], "out", f"{name}_{cmd}")
                    st, wall, cpu, mb = timed([prog[orig] if is_orig else prog["fast"]] + args + ["--threads", threads, "--out", f"out/{name}_{cmd}"], dirs[mode])
                    if mode == "orig1" and rep == 1:
                        ref_status = st
                        for s in files + [".log"]:
                            if os.path.exists(out + s): shutil.copyfile(out + s, ref(s))
                    bad = [s for s in files if not same_file(ref(s), out + s)]
                    if st != ref_status: bad.append("exit status")
                    if orig == "plink" and not is_orig:
                        want = keep(ref(".log"))
                        try: have = open(out + ".log", encoding="latin-1").read()
                        except OSError: have = None
                        if want is not None and have != want: bad.append(".log")
                    compared = sum(os.path.exists(ref(s)) for s in files)
                    if not is_orig: n_files += compared
                    for b in bad: wrong.append(f"{name} {cmd} {mode} rep {rep}: {b} differs: {' '.join(args)} --threads {threads}")
                    runs.append((name, co["samples"], co["variants"], co["missing"], cmd, mode, rep, st, wall, cpu, mb, compared, len(bad)))
                    for f in os.listdir(os.path.join(dirs[mode], "out")):
                        if "_ref." not in f and not bad: os.remove(os.path.join(dirs[mode], "out", f))
            for f in os.listdir(os.path.join(dirs["orig1"], "out")):
                if "_ref." in f and not wrong: os.remove(os.path.join(dirs["orig1"], "out", f))
            print(f"{name}: {cmd} done, {len(wrong)} differences", flush=True)
        if not a.keep:
            for f in os.listdir(os.path.join(W, "data")):
                if f.startswith(name + "."): os.remove(os.path.join(W, "data", f))
        with open(os.path.join(W, "scaling_runs.tsv"), "w") as f:
            f.write("cohort\tsamples\tvariants\tmissing\tcommand\trun\trep\texit\twall_s\tcpu_s\tpeak_mb\tfiles\tdiffer\n")
            for r in runs: f.write("\t".join(f"{x:.3f}" if isinstance(x, float) and k in (8, 9) else f"{x:.0f}" if isinstance(x, float) else str(x) for k, x in enumerate(r)) + "\n")
        with open(os.path.join(W, "scaling_cohorts.tsv"), "w") as f:
            cols = ["cohort", "samples", "variants", "missing", "numpy", "sha256_bed", "sha256_trait1", "sha256_trait2"]
            f.write("\t".join(cols) + "\n" + "".join("\t".join(m[k] for k in cols) + "\n" for m in made))
    print(f"runs: {len(runs)}; files of plink_fast compared with the original's: {n_files}; differences: {len(wrong)}")
    for w in wrong[:40]: print("DIFFERS", w)
    sys.exit(1 if wrong else 0)

if __name__ == "__main__": main()
