# Benchmarks

One run, on one machine: a cloud virtual machine with 4 cores (Intel Xeon, 2.1 GHz),
Linux x86-64. The numbers are from the public campaign (`docs/VALIDATION.md`), in which
every result was PLINK's; the script, `validation/public/campaign.py`, times each run with
`wait4` (CPU time of the process, user and system; peak resident memory). Every run is in
`docs/results/public_runs.tsv`. Not repeated, so differences of a few per cent mean nothing.

**Data:** the 1000 Genomes phase 3 European panel (503 people, 8.55 million variants), and
traits from a table of 4,564 genes with 709,545 rows. PLINK 1.9 v1.90b7.2 on one thread
(`--threads 1`), four runs side by side, as were the single runs of plink_fast.

## One clumping per run, 508 traits

| Program | CPU seconds, all | per trait | Peak memory |
|---|---|---|---|
| PLINK 1.9 | 1,724 | 3.39 | 440 MB |
| `plink_fast --plain` (PLINK's own steps) | 1,127 | 2.22 | 517 MB |
| `plink_fast --threads 1` | 392 | 0.77 | 413 MB |
| `plink_fast --threads 4` | 626 | 1.23 | 414 MB |

Nearly all of a run, in both programs, is reading the variant table of 8.55 million lines:
a trait has a median of 41 variants. plink_fast on one thread needs 4.4 times less CPU time
than PLINK here. Four threads make a single run shorter on the clock and cost more CPU time;
for many runs side by side, one thread each is the better use of a machine.

## All traits in one run

| Run | Traits | CPU seconds | Wall seconds | Peak memory |
|---|---|---|---|---|
| `plink_fast clump`, 1 thread | 4,564 | 2.0 | 2.1 | 520 MB |
| `plink_fast clump`, 4 threads | 4,564 | 2.4 | 1.0 | 524 MB |
| `plink_fast clump`, 4 threads | 508 | 1.5 | 0.5 | 417 MB |
| PLINK 1.9, one run per trait (measured) | 508 | 1,724 | | 440 MB |
| PLINK 1.9, one run per trait (estimated: 4,564 x 3.39) | 4,564 | about 15,500 | | |

The panel is read once, and that is the whole gain: the clumping itself is a small part.
The figure for PLINK on all traits is an estimate from the 508 that were run, not a
measurement.

## The LD matrix (`--r square`)

`validation/public/ld_campaign.py`, the same panel and machine; mean CPU seconds per run, and
for four threads the wall time. The windows were run one at a time.

| Lists | Variants | Runs | PLINK 1.9 | `--plain` | `--threads 1` | `--threads 4`, CPU | `--threads 4`, wall |
|---|---|---|---|---|---|---|---|
| traits | 2 to 968 | 186 | 1.99 | 2.23 | 0.79 | 1.25 | 0.39 |
| windows | 100 | 4 | 1.89 | 2.33 | 0.78 | 1.20 | 0.38 |
| windows | 500 | 4 | 1.98 | 2.44 | 0.84 | 1.25 | 0.38 |
| windows | 1,000 | 4 | 2.05 | 2.49 | 0.93 | 1.37 | 0.42 |
| windows | 2,000 | 4 | 2.25 | 3.39 | 1.07 | 1.43 | 0.46 |
| windows | 4,000 | 4 | 3.21 | 5.02 | 1.87 | 2.24 | 0.76 |

Up to 1,000 variants a run is the loading of the panel in both programs, and plink_fast on
one thread needs 2.2 to 2.5 times less CPU time. At 4,000 variants it is 1.7 times; where
the rest of the time goes (the correlations, or writing 16 million numbers as text) was not
measured.
Peak memory: 656 MB for PLINK at every size, 656 MB for plink_fast up to 2,000 variants and
839 MB at 4,000. There is no command yet that writes many matrices with the panel read once,
which is where the gain for clumping comes from.

## Where it is not faster, and what was not measured

* **Against a panel cut to the table's variants.** A user can run `plink --extract` once and
  clump on the small fileset; measured by hand before 0.2.0 on 41 traits, PLINK then needs
  about 0.11 CPU seconds per trait, so about 500 for this table, and the results are the
  same when every variant of the table is kept. `plink_fast clump` is still some 200 times
  less CPU time, but the gap is far smaller than against the whole panel. That measurement
  has no script here.
* **plink2.** `plink2 --clump` is faster than PLINK 1.9 per run (about 2.5 CPU seconds per
  trait on this panel, measured by hand on 41 traits) and has no per-trait mode: several
  files given to it are clumped together. It is another program with other output; nothing
  here is compared with it.
* **The parts added after 0.3.0** (the options of `--clump`, the LD reports beyond
  `--r square`, pruning, the plink2 command and `plink_fast ld`) have no benchmark yet. What
  single runs during the port showed, on small synthetic data and not repeated: the options
  of `--clump` run at the speed of the plain path of the released routine; the LD reports
  and pairwise pruning on one thread cost about what PLINK costs, and pruning gains from
  threads only across chromosomes; `bin` of the plink2 command is about as fast as plink2 on
  four threads, `bin4` faster; `--plain` is several times slower throughout.
* **The LD matrix of plink2** (`fast_plink2`) has no benchmark here. Measured
  by hand (fast-genetics/skills, issue 67): half of plink2's CPU time on one thread, and
  slower than plink2 on the clock on four threads, because the kernel does not scale with
  threads.
* **The plain path** (`--plain`) is slower than PLINK for the LD matrix (table above). It is
  there to check the fast path, not to be used.
* **Memory:** plink_fast needs about as much as PLINK, more on the plain path.
* **Large traits.** The largest trait here has 3,169 rows. A GWAS with millions of rows
  below `--clump-p1` was not timed.
