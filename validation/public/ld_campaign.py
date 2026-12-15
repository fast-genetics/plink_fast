#!/usr/bin/env python3
"""The public campaign for the LD matrix: PLINK 1.9 and plink_fast write the matrix of
`--extract FILE --r square --keep-allele-order` for the same lists of variants of the same
public panel; exit status, `.ld` file and log are compared byte for byte, every run timed.

  python3 validation/public/ld_campaign.py --plink /path/plink --plink-fast target/release/plink_fast \\
      --bfile DATA/panel/EUR --table QTL/work/clumped/in.tsv --work WORK [--every 23] [--jobs 4]

Two kinds of list (data as in campaign.py; see README.md here):
  * the variants of a trait of the table (every N-th trait with at least two rows), as
    ieugwasr::ld_matrix_local is given the instruments of an exposure;
  * windows of consecutive variants of the panel, of 100, 500, 1,000, 2,000 and 4,000
    variants, starting at the first variant of chromosomes 1, 6 (inside the MHC: the first
    variant at or after 29 Mb), 15 and 22.
plink_fast runs on the plain path, on one thread and on four. Writes WORK/ld_runs.tsv and
WORK/ld_summary.tsv, and exits 1 on any difference.
"""
import argparse, os, sys
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from campaign import keep, timed, read

def main():
    a = argparse.ArgumentParser()
    for k in ("plink", "plink-fast", "bfile", "table", "work"): a.add_argument("--" + k, required=True)
    a.add_argument("--every", type=int, default=23); a.add_argument("--jobs", type=int, default=os.cpu_count())
    a = a.parse_args()
    plink, fast, bfile = (os.path.abspath(x) for x in (a.plink, a.plink_fast, a.bfile))
    W = os.path.abspath(a.work)
    modes = ("plink", "plain", "threads1", "threads4")
    dirs = {m: os.path.join(W, "ld_" + m) for m in modes}
    os.makedirs(os.path.join(W, "ld_in"), exist_ok=True)
    for d in dirs.values():
        os.makedirs(os.path.join(d, "out"), exist_ok=True)
        if not os.path.exists(os.path.join(d, "in")): os.symlink(os.path.join(W, "ld_in"), os.path.join(d, "in"))

    lists = {}
    rows = {}
    with open(a.table) as f:
        h = f.readline().rstrip("\n").split("\t"); ci, cs = h.index("id"), h.index("rsid")
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[cs]: rows.setdefault(x[ci], []).append(x[cs])
    for i in [i for i in sorted(rows) if len(rows[i]) >= 2][::a.every]: lists["trait_" + i] = rows[i]
    # Holding the entire .bim in this launcher puts a high floor under the
    # child's peak RSS from wait4. Keep only the requested slices, in order.
    del rows
    sizes = (100, 500, 1000, 2000, 4000)
    starts, bim, stop = {}, [], 0
    with open(bfile + ".bim") as f:
        for n, line in enumerate(f):
            x = line.split()
            if x[0] not in starts and x[0] in ("1", "6", "15", "22") and (x[0] != "6" or int(x[3]) >= 29_000_000):
                starts[x[0]] = len(bim)
                stop = n + max(sizes)
            if n < stop: bim.append(x[1])
    for c, n in starts.items():
        for size in sizes: lists[f"window_chr{c}_{size}"] = bim[n:n + size]
    for name, ids in lists.items():
        with open(os.path.join(W, "ld_in", name + ".txt"), "w") as f: f.write("".join(i + "\n" for i in ids))
    names = sorted(lists, key=lambda n: len(lists[n]))
    print(f"{len(names)} lists, {min(map(len, lists.values()))} to {max(map(len, lists.values()))} variants", flush=True)

    def one(mode, n):
        prog, extra = {"plink": (plink, ["--threads", "1"]), "plain": (fast, ["--plain"]),
                       "threads1": (fast, ["--threads", "1"]), "threads4": (fast, ["--threads", "4"])}[mode]
        return (mode, n) + timed([prog, "--bfile", bfile, "--extract", f"in/{n}.txt", "--r", "square", "--keep-allele-order"] + extra + ["--out", f"out/{n}"], dirs[mode])
    runs = []
    for mode in modes:   # one at a time for the windows, so that the timings are clean
        small = [n for n in names if n.startswith("trait_")]; big = [n for n in names if not n.startswith("trait_")]
        with ThreadPoolExecutor(a.jobs if mode != "threads4" else 1) as ex: runs += list(ex.map(lambda n: one(mode, n), small))
        runs += [one(mode, n) for n in big]
        print(f"{mode}: {len(names)} runs done", flush=True)

    wrong, status = [], {(m, n): s for m, n, s, *_ in runs}
    for n in names:
        want, want_l = read(os.path.join(dirs["plink"], "out", n + ".ld")), keep(os.path.join(dirs["plink"], "out", n + ".log"))
        for m in modes[1:]:
            if status[(m, n)] != status[("plink", n)]: wrong.append(f"{m} {n}: exit status {status[(m, n)]}, PLINK's {status[('plink', n)]}")
            if read(os.path.join(dirs[m], "out", n + ".ld")) != want: wrong.append(f"{m} {n}: .ld differs")
            got = read(os.path.join(dirs[m], "out", n + ".log"))
            if got is None or got.decode("latin-1") != want_l: wrong.append(f"{m} {n}: .log differs")
    with open(os.path.join(W, "ld_runs.tsv"), "w") as f:
        f.write("run\tlist\tvariants\texit\twall_s\tcpu_s\tpeak_mb\n")
        for m, n, s, wall, cpu, mb in runs: f.write(f"{m}\t{n}\t{len(lists[n])}\t{s}\t{wall:.3f}\t{cpu:.3f}\t{mb:.0f}\n")
    with open(os.path.join(W, "ld_summary.tsv"), "w") as f:
        f.write("lists\tvariants\tn\t" + "\t".join(f"{m}_cpu_s\t{m}_wall_s" for m in modes) + "\tpeak_mb_plink\tpeak_mb_fast\n")
        groups = [("traits", None)] + [("windows", s) for s in sizes]
        for g, size in groups:
            sel = [n for n in names if (n.startswith("trait_") if size is None else n.endswith(f"_{size}") and n.startswith("window"))]
            if not sel: continue
            cell = lambda m, k: sum(r[k] for r in runs if r[0] == m and r[1] in sel) / len(sel)
            mb = lambda ms: max(r[5] for r in runs if r[0] in ms and r[1] in sel)
            v = f"{min(len(lists[n]) for n in sel)}-{max(len(lists[n]) for n in sel)}" if size is None else str(size)
            f.write(f"{g}\t{v}\t{len(sel)}\t" + "\t".join(f"{cell(m, 4):.2f}\t{cell(m, 3):.2f}" for m in modes) + f"\t{mb(('plink',)):.0f}\t{mb(modes[1:]):.0f}\n")
        f.write(f"# lists compared: {len(names)}; PLINK stops on {sum(1 for n in names if status[('plink', n)] != 0)}; differences: {len(wrong)}\n")
    print(open(os.path.join(W, "ld_summary.tsv")).read())
    for w in wrong[:40]: print("DIFFERS", w)
    sys.exit(1 if wrong else 0)

if __name__ == "__main__": main()
