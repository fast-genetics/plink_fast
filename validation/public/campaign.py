#!/usr/bin/env python3
"""The public campaign of plink_fast: PLINK 1.9 and plink_fast on the same traits of a public
table and the same public panel, every file compared byte for byte, every run timed.

  python3 validation/public/campaign.py --plink /path/plink --plink-fast target/release/plink_fast \\
      --bfile DATA/panel/EUR --table QTL/work/clumped/in.tsv --work WORK [--every 9] [--jobs 4]

The data are public (see validation/public/README.md): the 1000 Genomes phase 3 European panel
that the ieugwasr documentation points to, and the table of variants, p-values and gene ids
that mr_fast's public campaign clumps (eQTL Catalogue; columns rsid, pval, id).

Steps, each for the traits chosen (the ids sorted, every N-th):
  1. PLINK 1.9, one run per trait on one thread (--clump-p1 1 --clump-r2 0.1 --clump-kb 10000,
     as ieugwasr::ld_clump is called there), timed.
  2. plink_fast with the same command line, on the plain path, on one thread and on four:
     exit status, .clumped file and log (PLINK's without the lines that name the machine or
     the clock, as validation/key/make_key.sh keeps them) must be PLINK's.
  3. `plink_fast clump` on the table of the chosen traits: the file of every trait
     (--plink-files) must be PLINK's.
  4. `plink_fast clump` on the whole table, on one thread and on all, timed.
Writes WORK/runs.tsv (one line per run) and WORK/summary.tsv, and exits 1 on any difference.
"""
import argparse, os, resource, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

DROP = ("Hostname:", "Working directory:", "Start time:", "Random number seed:", "Ambiguous sex IDs written",
        "Calculating allele frequencies", "Total genotyping rate", "Note: No phenotypes present", "End time",
        "Phenotype data is quantitative.", "Among remaining phenotypes")

def keep(path):
    """The lines of a PLINK log that plink_fast writes (see validation/key/make_key.sh)."""
    out, opts, body = [], False, False
    try: lines = open(path, encoding="latin-1").read().split("\n")
    except OSError: return None
    for l in lines:
        if body and l.strip():
            if not (l.startswith(DROP) or "RAM detected" in l or (l.startswith("Using ") and "thread" in l)): out.append(l)
        if l.startswith("Options in effect:"): opts = True
        if opts and not l.strip(): body = True
    return "\n".join(out) + ("\n" if out else "")

def timed(cmd, cwd):
    """Run, and return (exit status, wall s, CPU s, peak memory MB) of this one child."""
    t = time.time()
    p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    _, status, ru = os.wait4(p.pid, 0)
    p.returncode = os.waitstatus_to_exitcode(status)
    return p.returncode, time.time() - t, ru.ru_utime + ru.ru_stime, ru.ru_maxrss / 1024

def read(path):
    try: return open(path, "rb").read()
    except OSError: return None

def main():
    a = argparse.ArgumentParser()
    for k in ("plink", "plink-fast", "bfile", "table", "work"): a.add_argument("--" + k, required=True)
    a.add_argument("--every", type=int, default=9); a.add_argument("--jobs", type=int, default=os.cpu_count())
    a = a.parse_args()
    plink, fast, bfile = (os.path.abspath(x) for x in (a.plink, a.plink_fast, a.bfile))
    v = subprocess.run([plink, "--version"], capture_output=True, text=True).stdout
    if "v1.90b7.2 64-bit" not in v: sys.exit(f"not the pinned PLINK: {v}")
    W = os.path.abspath(a.work)
    dirs = {m: os.path.join(W, m) for m in ("plink", "plain", "threads1", "threads4", "many")}
    for d in dirs.values(): os.makedirs(os.path.join(d, "out"), exist_ok=True)
    os.makedirs(os.path.join(W, "in"), exist_ok=True)
    for d in dirs.values():
        if not os.path.exists(os.path.join(d, "in")): os.symlink(os.path.join(W, "in"), os.path.join(d, "in"))

    rows, header = {}, None
    with open(a.table) as f:
        header = f.readline().rstrip("\n").split("\t")
        ci, cs, cp = header.index("id"), header.index("rsid"), header.index("pval")
        for line in f:
            x = line.rstrip("\n").split("\t")
            rows.setdefault(x[ci], []).append((x[cs], x[cp]))
    ids = sorted(rows)[::a.every]
    for i in ids:
        with open(os.path.join(W, "in", i + ".txt"), "w") as f:
            f.write("SNP P\n" + "".join(f"{s} {p}\n" for s, p in rows[i]))
    with open(os.path.join(W, "chosen.tsv"), "w") as f:
        f.write("id\trsid\tpval\n" + "".join(f"{i}\t{s}\t{p}\n" for i in ids for s, p in rows[i]))
    print(f"{len(rows)} traits in the table, {sum(map(len, rows.values()))} rows; {len(ids)} chosen", flush=True)

    opts = ["--clump-p1", "1", "--clump-r2", "0.1", "--clump-kb", "10000"]
    def one(mode, i):
        prog, extra = {"plink": (plink, ["--threads", "1"]), "plain": (fast, ["--plain"]),
                       "threads1": (fast, ["--threads", "1"]), "threads4": (fast, ["--threads", "4"])}[mode]
        return (mode, i) + timed([prog, "--bfile", bfile, "--clump", f"in/{i}.txt"] + opts + extra + ["--out", f"out/{i}"], dirs[mode])
    runs = []
    for mode, jobs in (("plink", a.jobs), ("plain", a.jobs), ("threads1", a.jobs), ("threads4", max(1, a.jobs // 4))):
        with ThreadPoolExecutor(jobs) as ex: runs += list(ex.map(lambda i: one(mode, i), ids))
        print(f"{mode}: {len(ids)} runs done", flush=True)

    wrong, status = [], {(m, i): s for m, i, s, *_ in runs}
    for i in ids:
        want_c, want_l = read(os.path.join(dirs["plink"], "out", i + ".clumped")), keep(os.path.join(dirs["plink"], "out", i + ".log"))
        for m in ("plain", "threads1", "threads4"):
            if status[(m, i)] != status[("plink", i)]: wrong.append(f"{m} {i}: exit status {status[(m, i)]}, PLINK's {status[('plink', i)]}")
            if read(os.path.join(dirs[m], "out", i + ".clumped")) != want_c: wrong.append(f"{m} {i}: .clumped differs")
            got = read(os.path.join(dirs[m], "out", i + ".log"))
            if got is None or got.decode("latin-1") != want_l: wrong.append(f"{m} {i}: .log differs")
    # 3. the many-trait command on the chosen traits: PLINK's file for every trait
    shutil.rmtree(os.path.join(dirs["many"], "files"), ignore_errors=True)
    many = ("many_chosen", "all") + timed([fast, "clump", "--bfile", bfile, "--in", os.path.join(W, "chosen.tsv")] + opts +
                                          ["--plink-files", "files", "--out", "out/chosen"], dirs["many"])
    runs.append(many)
    for i in ids:
        if read(os.path.join(dirs["many"], "files", i + ".clumped")) != read(os.path.join(dirs["plink"], "out", i + ".clumped")):
            wrong.append(f"clump {i}: the trait's file differs from PLINK's")
    # 4. the whole table
    for label, t in (("many_all_threads1", "1"), (f"many_all_threads{a.jobs}", str(a.jobs))):
        runs.append((label, "all") + timed([fast, "clump", "--bfile", bfile, "--in", os.path.abspath(a.table)] + opts +
                                           ["--threads", t, "--out", f"out/{label}"], dirs["many"]))
    same = read(os.path.join(dirs["many"], "out", "many_all_threads1.clumped.tsv")) == read(os.path.join(dirs["many"], "out", f"many_all_threads{a.jobs}.clumped.tsv"))
    if not same: wrong.append("clump on the whole table: the output depends on --threads")

    with open(os.path.join(W, "runs.tsv"), "w") as f:
        f.write("run\ttrait\trows\texit\twall_s\tcpu_s\tpeak_mb\n")
        for m, i, s, wall, cpu, mb in runs:
            f.write(f"{m}\t{i}\t{len(rows[i]) if i in rows else sum(map(len, rows.values()))}\t{s}\t{wall:.3f}\t{cpu:.3f}\t{mb:.0f}\n")
    with open(os.path.join(W, "summary.tsv"), "w") as f:
        f.write("run\truns\tcpu_s\tcpu_s_per_run\tmax_wall_s\tpeak_mb\n")
        for m in dict.fromkeys(r[0] for r in runs):
            x = [r for r in runs if r[0] == m]; cpu = sum(r[4] for r in x)
            f.write(f"{m}\t{len(x)}\t{cpu:.1f}\t{cpu / len(x):.3f}\t{max(r[3] for r in x):.2f}\t{max(r[5] for r in x):.0f}\n")
        clumps = sum((read(os.path.join(dirs['plink'], 'out', i + '.clumped')) or b"").count(b"\n") - 3 for i in ids if status[("plink", i)] == 0 and read(os.path.join(dirs['plink'], 'out', i + '.clumped')))
        f.write(f"# traits compared: {len(ids)}; PLINK stops on {sum(1 for i in ids if status[('plink', i)] != 0)}; index variants (PLINK): {clumps}; differences: {len(wrong)}\n")
    print(open(os.path.join(W, "summary.tsv")).read())
    for w in wrong[:40]: print("DIFFERS", w)
    sys.exit(1 if wrong else 0)

if __name__ == "__main__": main()
