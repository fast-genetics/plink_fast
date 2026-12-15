#!/usr/bin/env python3
"""The tables and charts of docs/BENCHMARKS.md for the parts added after 0.3.0, from the result
tables in docs/results (parts_*_runs.tsv of validation/public/parts_campaign.py and
scaling_runs.tsv of validation/synthetic/scaling.py). Run from the repository root:

  python3 validation/bench_report.py tables      # the tables, as Markdown, on standard output
  python3 validation/bench_report.py charts      # docs/img/parts_cpu.png, parts_wall4.png,
                                                 # scaling_cpu.png, scaling_wall4.png, scaling_memory.png

`charts` needs matplotlib. Grey is the original, blue is plink_fast, in every chart.
"""
import collections, os, sys

R = "docs/results"
PARTS = (("clump", "The options of --clump"), ("ld", "The LD reports of PLINK 1.9"), ("prune", "Pruning"), ("plink2", "The LD matrix of plink2"))
RUNS = ("orig1", "orig4", "plain", "threads1", "threads4")
GREY, BLUE = "#59636e", "#2a78d6"
COMMANDS = ("clump", "clump_options", "r_square", "ld_table", "prune", "plink2_matrix")

def rows(path):
    with open(path) as f:
        h = f.readline().rstrip("\n").split("\t")
        return [dict(zip(h, l.rstrip("\n").split("\t"))) for l in f if not l.startswith("#")]

def part_groups(part):
    """group -> run -> [runs, CPU s, wall s, peak MB], including partial and batch groups."""
    x = rows(f"{R}/parts_{part}_runs.tsv")
    # A batch has no matching original. For single runs, require the same cases
    # on both sides of each one-thread ratio, even if the row counts agree.
    singles = {r["group"] for r in x if r["run"] == "orig1"}
    def cases(mode):
        return collections.Counter((r["group"], r["case"]) for r in x if r["group"] in singles and r["run"] == mode)
    if cases("orig1") != cases("threads1"):
        raise ValueError(f"{part}: one-thread cases differ between the original and plink_fast")
    out = collections.OrderedDict()
    for r in x:
        g = out.setdefault(r["group"], collections.OrderedDict()).setdefault(r["run"], [0, 0.0, 0.0, 0.0])
        g[0] += 1; g[1] += float(r["cpu_s"]); g[2] += float(r["wall_s"]); g[3] = max(g[3], float(r["peak_mb"]))
    return out

def num(v): return f"{v:,.0f}" if v >= 100 else f"{v:.1f}" if v >= 10 else f"{v:.2f}"

def tables():
    for part, title in PARTS:
        g = part_groups(part)
        print(f"\n### {title}: CPU seconds, summed over the runs of a group\n")
        print("| Group | Runs | Original, 1 thread | Original, 4 threads | `--plain` | `--threads 1` | `--threads 4` | Original / `--threads 1` |")
        print("|---|---:|---:|---:|---:|---:|---:|---:|")
        def cpu_row(label, m):
            n = m["orig1"][0] if "orig1" in m else next(iter(m.values()))[0]
            cell = lambda k: (num(m[k][1]) + ("" if m[k][0] == n else f" ({m[k][0]} runs)")) if k in m else ""
            ratio = f"{m['orig1'][1] / m['threads1'][1]:.2f}" if "orig1" in m and "threads1" in m and m["threads1"][1] > 0 else ""
            print(f"| {label} | {n} | " + " | ".join(cell(k) for k in RUNS) + f" | {ratio} |")
        tot = collections.defaultdict(lambda: [0, 0.0])
        for name, m in g.items():
            cpu_row(f"`{name}`", m)
            if "orig1" not in m: continue
            for k, (count, cpu, _, _) in m.items():
                tot[k][0] += count
                tot[k][1] += cpu
        if tot: cpu_row("all singles", tot)
        print(f"\n### {title}: wall seconds, and peak memory in MB (the largest of the group)\n")
        print("| Group | Original, 1 thread | Original, 4 threads | `--threads 1` | `--threads 4` | Peak MB, original | Peak MB, `--threads 1` | Peak MB, `--threads 4` |")
        print("|---|---:|---:|---:|---:|---:|---:|---:|")
        for name, m in g.items():
            n = m[next(iter(m))][0]
            cell = lambda k, j: (num(m[k][j]) if j == 2 else f"{m[k][j]:,.0f}") + ("" if m[k][0] == n else f" ({m[k][0]} runs)") if k in m else ""
            print(f"| `{name}` | {cell('orig1', 2)} | {cell('orig4', 2)} | {cell('threads1', 2)} | {cell('threads4', 2)} | {cell('orig1', 3)} | {cell('threads1', 3)} | {cell('threads4', 3)} |")
    s = scaling()
    cohorts = list(dict.fromkeys((r["cohort"], int(r["samples"]), int(r["variants"]), r["missing"]) for r in rows(f"{R}/scaling_runs.tsv")))
    for what, j, unit in (("CPU seconds", 1, ""), ("wall seconds", 0, ""), ("peak memory, MB", 2, "")):
        print(f"\n### Scaling, simulated cohorts: {what} (mean of the runs of a point)\n")
        print("| Command | Samples | Variants | Missing | Original, 1 thread | Original, 4 threads | `--threads 1` | `--threads 4` |")
        print("|---|---:|---:|---:|---:|---:|---:|---:|")
        for cmd in COMMANDS:
            for co, n, m, miss in sorted(cohorts, key=lambda c: (c[3] != "0", c[2] != 100000, c[1], c[2])):
                v = [s[(co, cmd, k)][j] for k in ("orig1", "orig4", "threads1", "threads4")]
                print(f"| `{cmd}` | {n:,} | {m:,} | {miss} | " + " | ".join(f"{x:,.0f}" if j == 2 else num(x) for x in v) + " |")

def scaling():
    """(cohort, command, run) -> (wall s, CPU s, peak MB), the mean over the repetitions."""
    acc = collections.defaultdict(list)
    for r in rows(f"{R}/scaling_runs.tsv"): acc[(r["cohort"], r["command"], r["run"])].append((float(r["wall_s"]), float(r["cpu_s"]), float(r["peak_mb"])))
    return {k: tuple(sum(x[j] for x in v) / len(v) for j in range(3)) for k, v in acc.items()}

def charts():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.ticker
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e3e5e8",
                         "grid.linewidth": 0.6, "axes.axisbelow": True, "axes.edgecolor": "#8b949e", "figure.dpi": 150})
    os.makedirs("docs/img", exist_ok=True)
    # per part: one panel each, a pair of bars per group
    for fname, a, b, j, label in (("parts_cpu.png", "orig1", "threads1", 1, "CPU seconds, one thread, summed over the runs of a group (log scale)"),
                                  ("parts_wall4.png", "orig4", "threads4", 2, "wall seconds, four threads, summed over the runs of a group (log scale)")):
        # the sums are over the cases both runs have (the original ran a quarter of the clump cases on four threads)
        data = [(title, same_cases(part, a, b, j)) for part, title in PARTS]
        heights = [max(2, len(d)) for _, d in data]
        fig, axes = plt.subplots(len(data), 1, figsize=(8, 0.36 * sum(heights) + 1.1 * len(data) + 0.6), gridspec_kw={"height_ratios": heights})
        for ax, (title, d) in zip(axes, data):
            y = range(len(d))
            ax.barh([i - 0.2 for i in y], [max(x[1], 1e-3) for x in d], height=0.36, color=GREY, label="original (PLINK 1.9 or plink2)")
            ax.barh([i + 0.2 for i in y], [max(x[2], 1e-3) for x in d], height=0.36, color=BLUE, label="plink_fast")
            ax.set_yticks(list(y)); ax.set_yticklabels([f"{x[0]} ({x[3]})" for x in d]); ax.invert_yaxis(); ax.set_xscale("log")
            ax.set_title(title + "; in brackets the number of runs", loc="left", fontsize=9, fontweight="bold"); ax.grid(axis="y", visible=False)
            ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        axes[0].set_title(axes[0].get_title(loc="left"), loc="left", fontsize=9, fontweight="bold", pad=24)
        axes[0].legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, frameon=False); axes[-1].set_xlabel(label)
        fig.suptitle("Public campaign: the original and plink_fast on the 1000 Genomes European panel", x=0.01, ha="left", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.985)); fig.savefig("docs/img/" + fname); plt.close(fig)
    # scaling: a row of panels by samples, a row by variants
    s = scaling()
    co = {r["cohort"]: (int(r["samples"]), int(r["variants"]), r["missing"]) for r in rows(f"{R}/scaling_runs.tsv")}
    ladders = (("samples (100,000 variants)", sorted((v[0], c) for c, v in co.items() if v[1] == 100000 and v[2] == "0")),
               ("variants (2,000 samples)", sorted((v[1], c) for c, v in co.items() if v[0] == 2000 and v[2] == "0")))
    for fname, a, b, j, label in (("scaling_cpu.png", "orig1", "threads1", 1, "CPU seconds, one thread"),
                                  ("scaling_wall4.png", "orig4", "threads4", 0, "wall seconds, four threads"),
                                  ("scaling_memory.png", "orig1", "threads1", 2, "peak memory, MB, one thread")):
        fig, axes = plt.subplots(2, len(COMMANDS), figsize=(2.55 * len(COMMANDS), 5.6), sharex="row")
        for i, (xlabel, ladder) in enumerate(ladders):
            for k, cmd in enumerate(COMMANDS):
                ax = axes[i][k]
                ax.plot([x for x, _ in ladder], [s[(c, cmd, a)][j] for _, c in ladder], color=GREY, marker="o", markersize=5, linewidth=2, label="original")
                ax.plot([x for x, _ in ladder], [s[(c, cmd, b)][j] for _, c in ladder], color=BLUE, marker="s", markersize=5, linewidth=2, linestyle="--", label="plink_fast")
                ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel(xlabel, fontsize=8)
                ax.set_xticks([x for x, _ in ladder]); ax.set_xticklabels([f"{x // 1000}k" if x >= 1000 else str(x) for x, _ in ladder])
                ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
                ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
                ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
                lo, hi = ax.get_ylim()
                if hi / lo < 10: ax.set_ylim(lo / 2, hi * 2)
                if i == 0: ax.set_title(cmd, fontsize=9, fontweight="bold")
                if k == 0: ax.set_ylabel(label)
        axes[0][0].legend(frameon=False, fontsize=8)
        fig.suptitle(f"Simulated cohorts: {label}, against the size of the panel (both axes log; grey circles the original, blue squares plink_fast)",
                     x=0.01, ha="left", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig("docs/img/" + fname); plt.close(fig)

def same_cases(part, a, b, j):
    """Per group, the sums of two runs over the cases that both have."""
    x = rows(f"{R}/parts_{part}_runs.tsv"); key = "wall_s" if j == 2 else "cpu_s"
    have = collections.defaultdict(dict)
    for r in x: have[(r["group"], r["case"])][r["run"]] = float(r[key])
    out = collections.OrderedDict()
    for (g, _), m in have.items():
        if a in m and b in m:
            o = out.setdefault(g, [0.0, 0.0, 0]); o[0] += m[a]; o[1] += m[b]; o[2] += 1
    return [(g, v[0], v[1], v[2]) for g, v in out.items()]

if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("tables", "charts"): sys.exit(__doc__)
    tables() if sys.argv[1] == "tables" else charts()
