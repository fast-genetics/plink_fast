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

**Peak memory.** The launcher held 8.55 million variant IDs when it started each process.
On Linux, `wait4` includes the resident memory the child inherited before loading the
program. Of 824 runs in `docs/results/public_ld_runs.tsv`, 816 report 655–656 MB, the
launcher's measurement floor. We cannot compare the two programs' memory use from those
figures. Only the eight plink_fast runs with `--threads 1` or `--threads 4` at 4,000
variants rose above that floor (829–839 MB). The script now keeps only the requested
windows. The original measurements are unchanged.

## The parts added after 0.3.0

Another run, on 9 December 2026, on a machine with 4 cores and 15 GB (Intel Xeon, 2.3 GHz),
Linux x86-64, the data on a local disk and in the file cache, nothing else running. The
numbers are from the public campaigns of these parts (`docs/VALIDATION.md`), made by
`validation/public/parts_campaign.py`. The original ran each case on one and four threads,
except that PLINK ran only every fourth clumping trait on four threads. plink_fast ran
each case with `--plain`, `--threads 1` and `--threads 4`. The script ran **one process
at a time** and used `wait4` to record CPU time (user and system) and peak resident
memory. Every run is in `docs/results/parts_*_runs.tsv`; the
tables below are made from those files by `python3 validation/bench_report.py tables`, the
charts by `... charts`. Each case was run once, so differences of a few per cent mean
nothing. A group is a kind of case (its name is the first column of the runs table); the
tables give sums over the cases of a group. The totals compare single runs. The separate
`clump_many` and `ld_many` rows time those same traits or regions in a batch. The charts
show only cases run by both programs at the indicated thread count.
The measuring script imposes a floor of about 20 MB on reported peak memory.

![CPU seconds on one thread, the original against plink_fast, per group of cases of the four parts](img/parts_cpu.png)

![Wall seconds on four threads, the original against plink_fast, per group of cases of the four parts](img/parts_wall4.png)

**In short.** On one thread PLINK used 3.87 times as much CPU time as plink_fast for the
options of `--clump` (3.6 to 4.1 by set of options), 1.41 times as much for the LD reports
(0.67 to 2.7) and 1.23 times as much for pruning (0.90 to 2.2). For single matrices
plink2 used 1.38 times as much (0.84 to 2.1). The original is faster for ratios below 1.
See "Where it is not faster" for those cases. What plink_fast adds for these parts is the same
bytes in one program, threads where PLINK has none (pruning, by chromosome), and
`plink_fast ld`, which reads the panel once for many regions.

### The options of `--clump`

612 cases: 102 traits (1 to 870 rows) under six sets of options, on the whole panel, as
single runs. PLINK with four threads was run on every fourth trait (26 per set).

**CPU seconds, summed over the runs of a group**

| Group | Runs | Original, 1 thread | Original, 4 threads | `--plain` | `--threads 1` | `--threads 4` | Original / `--threads 1` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `p2` | 102 | 231 | 58.3 (26 runs) | 168 | 63.6 | 102 | 3.64 |
| `verbose` | 102 | 261 | 66.2 (26 runs) | 167 | 63.9 | 101 | 4.08 |
| `best` | 102 | 262 | 66.9 (26 runs) | 168 | 63.8 | 102 | 4.10 |
| `two_files` | 102 | 232 | 58.9 (26 runs) | 167 | 64.0 | 102 | 3.63 |
| `two_replicate` | 102 | 232 | 58.7 (26 runs) | 167 | 63.9 | 101 | 3.63 |
| `two_best` | 102 | 262 | 66.5 (26 runs) | 166 | 63.5 | 101 | 4.12 |
| `clump_many` | 1 |  |  | 1.76 | 0.66 | 1.05 |  |
| all singles | 612 | 1,479 | 376 (156 runs) | 1,004 | 383 | 608 | 3.87 |

**Wall seconds, and peak memory in MB (the largest of the group)**

| Group | Original, 1 thread | Original, 4 threads | `--threads 1` | `--threads 4` | Peak MB, original | Peak MB, `--threads 1` | Peak MB, `--threads 4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `p2` | 232 | 58.4 (26 runs) | 63.9 | 29.6 | 442 | 414 | 414 |
| `verbose` | 262 | 66.4 (26 runs) | 64.2 | 29.7 | 572 | 414 | 414 |
| `best` | 262 | 67.1 (26 runs) | 64.1 | 29.6 | 572 | 414 | 414 |
| `two_files` | 233 | 59.1 (26 runs) | 64.3 | 29.7 | 442 | 414 | 414 |
| `two_replicate` | 233 | 58.9 (26 runs) | 64.3 | 29.7 | 442 | 414 | 414 |
| `two_best` | 262 | 66.7 (26 runs) | 63.8 | 29.6 | 572 | 414 | 414 |
| `clump_many` |  |  | 0.66 | 0.31 |  | 414 | 414 |

* **On one thread** plink_fast needs 3.6 to 4.1 times less CPU time than PLINK (383 s
  against 1,479 s over the 612 runs; 0.63 s against 2.4 s per run). A run of either is
  mostly the loading of the panel, and that is where the gain is, as for the released
  `--clump` in the first campaign.
* **`--threads 4`** makes a run shorter on the clock (0.29 s against 0.63 s) and costs 1.6
  times the CPU time of one thread (608 s against 383 s). PLINK gains nothing from its
  threads here: 58 to 67 s for 26 runs with four, the same per run as with one.
* **`--plain`** needs 1.5 times less CPU time than PLINK (1,004 s).
* **Memory:** 414 MB against PLINK's 442 MB (572 MB with `--clump-verbose` or
  `--clump-best`).
* **`plink_fast clump` with `--clump-p2`** on the 102 traits in one table: 0.66 CPU seconds
  on one thread and 0.31 s on the clock with four, against 231 CPU seconds for PLINK's 102
  single runs.

### The LD reports of PLINK 1.9 (`--r`, `--r2`, `--ld`)

430 cases. The matrices and the tables of whole chromosomes run on filesets of one
chromosome (cut from the panel by PLINK), so a run is the computation and the writing, not
the loading of 8.55 million variants; the `inter-chr` tables run on the whole panel.

**CPU seconds, summed over the runs of a group**

| Group | Runs | Original, 1 thread | Original, 4 threads | `--plain` | `--threads 1` | `--threads 4` | Original / `--threads 1` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `matrix_200` | 24 | 1.33 | 1.37 | 1.63 | 0.74 | 0.90 | 1.79 |
| `matrix_1000` | 24 | 2.29 | 2.29 | 3.58 | 1.73 | 2.22 | 1.32 |
| `matrix_2000` | 24 | 5.22 | 5.19 | 9.59 | 4.74 | 5.67 | 1.10 |
| `matrix_4000` | 24 | 17.1 | 17.1 | 33.5 | 16.7 | 18.7 | 1.02 |
| `table_default` | 22 | 10.0 | 9.98 | 30.8 | 9.85 | 15.4 | 1.02 |
| `table_r_freqs` | 22 | 14.2 | 14.2 | 42.5 | 21.1 | 27.8 | 0.67 |
| `table_dprime` | 10 | 35.8 | 35.7 | 41.7 | 30.9 | 32.8 | 1.16 |
| `table_d_phase` | 4 | 3.89 | 3.84 | 5.69 | 4.52 | 8.92 | 0.86 |
| `table_1000kb` | 4 | 99.0 | 98.1 | 169 | 51.9 | 52.3 | 1.91 |
| `table_inter_chr` | 4 | 6.96 | 7.01 | 8.17 | 3.07 | 4.63 | 2.27 |
| `table_inter_chr_dprime` | 4 | 10.4 | 10.3 | 14.0 | 9.29 | 10.4 | 1.12 |
| `table_ld_snp` | 40 | 4.56 | 4.68 | 3.56 | 1.70 | 1.91 | 2.68 |
| `table_ld_snp_list` | 4 | 1.09 | 1.12 | 1.62 | 0.47 | 0.56 | 2.30 |
| `ld_pair` | 220 | 18.6 | 18.7 | 14.4 | 6.99 | 8.17 | 2.66 |
| all singles | 430 | 230 | 230 | 380 | 164 | 190 | 1.41 |

**Wall seconds, and peak memory in MB (the largest of the group)**

| Group | Original, 1 thread | Original, 4 threads | `--threads 1` | `--threads 4` | Peak MB, original | Peak MB, `--threads 1` | Peak MB, `--threads 4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `matrix_200` | 1.34 | 1.37 | 0.75 | 0.39 | 27 | 36 | 36 |
| `matrix_1000` | 2.31 | 1.77 | 1.74 | 0.91 | 27 | 59 | 60 |
| `matrix_2000` | 5.24 | 3.08 | 4.77 | 2.21 | 46 | 127 | 128 |
| `matrix_4000` | 17.1 | 8.35 | 16.8 | 7.05 | 139 | 390 | 391 |
| `table_default` | 10.0 | 7.40 | 9.88 | 7.06 | 514 | 241 | 242 |
| `table_r_freqs` | 14.3 | 11.4 | 21.2 | 14.0 | 514 | 713 | 723 |
| `table_dprime` | 35.8 | 14.5 | 30.9 | 11.1 | 613 | 556 | 563 |
| `table_d_phase` | 3.90 | 2.66 | 4.55 | 3.31 | 154 | 413 | 419 |
| `table_1000kb` | 99.2 | 31.7 | 51.9 | 13.9 | 3,328 | 275 | 284 |
| `table_inter_chr` | 6.98 | 6.56 | 3.08 | 1.39 | 310 | 452 | 452 |
| `table_inter_chr_dprime` | 10.4 | 8.91 | 9.36 | 4.05 | 310 | 1,428 | 1,427 |
| `table_ld_snp` | 4.59 | 4.72 | 1.72 | 1.03 | 204 | 53 | 54 |
| `table_ld_snp_list` | 1.09 | 1.08 | 0.48 | 0.40 | 219 | 75 | 75 |
| `ld_pair` | 18.7 | 18.8 | 7.06 | 3.73 | 45 | 42 | 42 |

* **Matrices:** the gain is in small matrices (1.8 times at 200 variants) and is gone at
  4,000 (1.02): there the time is the correlations and the text, which cost the same in
  both. On four threads both programs halve their wall time (8.4 s for PLINK, 7.1 s for
  plink_fast, over the 24 matrices of 4,000). plink_fast needs 2.8 times PLINK's memory for
  a matrix of 4,000 (390 MB against 139 MB): it holds the matrix before it writes it.
* **Tables:** with the default window PLINK and plink_fast cost the same (10.0 and 9.9 CPU
  seconds for the 22 chromosomes). **With `with-freqs` and every pair written
  (`--ld-window-r2 0`) PLINK is faster: 14.2 CPU seconds against 21.1**, and with
  `d in-phase` 3.9 against 4.5. With a window of 1,000 kb and thousands of variants in it
  (`table_1000kb`, chromosomes 19 to 22) plink_fast needs half of PLINK's CPU time (52 s
  against 99 s) and a twelfth of its memory (0.28 GB against 3.3 GB); on four threads 13.9 s
  against 31.7 s on the clock.
* **`inter-chr` with `dprime with-freqs`** on 3,000 variants: 1.4 GB in plink_fast against
  0.31 GB in PLINK, because the table is held before it is written.
* **`--ld`, `--ld-snp`:** a run is the loading of the fileset; plink_fast needs 2.3 to 2.7
  times less CPU time, as for the other single runs.
* **`--plain`** is 1.7 times slower than PLINK over all cases, and three times slower for
  the default table.

### Pruning (`--indep-pairwise`, `--indep-pairphase`)

138 cases: six settings on each of the 22 chromosomes (one fileset each) and on the whole
panel. This is also the measurement of what PLINK's pruning costs, which the proposal still
owed: **PLINK prunes the whole panel of 8.55 million variants and 503 people with
`--indep-pairwise 50 5 0.2` in 5.2 CPU seconds**;
with a window of 500 kb in 65 seconds, and with `--indep-pairphase 200 kb 1 0.5` in
169 seconds. PLINK's pruning does not use its threads: its times with `--threads 4` are
those with one. The tables are of the second run of the campaign, in which every case gave
PLINK's files (`docs/VALIDATION.md`, "Pruning").

**CPU seconds, summed over the runs of a group**

| Group | Runs | Original, 1 thread | Original, 4 threads | `--plain` | `--threads 1` | `--threads 4` | Original / `--threads 1` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `pairwise_50_5_0.2` | 22 | 5.26 | 5.01 | 23.2 | 4.12 | 4.19 | 1.28 |
| `pairwise_50_5_0.2_panel` | 1 | 5.17 | 5.08 | 23.9 | 4.09 | 4.35 | 1.26 |
| `pairwise_500kb_1_0.2` | 22 | 64.9 | 64.8 | 121 | 71.1 | 71.2 | 0.91 |
| `pairwise_500kb_1_0.2_panel` | 1 | 64.6 | 64.0 | 115 | 71.8 | 71.7 | 0.90 |
| `pairwise_1000_100_0.1` | 22 | 8.59 | 8.63 | 29.1 | 7.73 | 7.81 | 1.11 |
| `pairwise_1000_100_0.1_panel` | 1 | 8.46 | 8.68 | 29.8 | 7.72 | 8.16 | 1.10 |
| `pairphase_50_5_0.2` | 22 | 19.4 | 19.4 | 29.7 | 8.91 | 9.00 | 2.17 |
| `pairphase_50_5_0.2_panel` | 1 | 19.5 | 19.3 | 29.4 | 8.87 | 9.30 | 2.20 |
| `pairphase_200kb_1_0.5` | 22 | 169 | 169 | 198 | 124 | 125 | 1.36 |
| `pairphase_200kb_1_0.5_panel` | 1 | 169 | 169 | 198 | 125 | 126 | 1.35 |
| `pairwise_100kb_1_0.8_extract` | 22 | 2.35 | 2.35 | 3.26 | 1.81 | 1.94 | 1.30 |
| `pairwise_100kb_1_0.8_extract_panel` | 1 | 2.00 | 2.17 | 3.11 | 1.18 | 1.57 | 1.70 |
| all singles | 138 | 539 | 537 | 803 | 437 | 440 | 1.23 |

**Wall seconds, and peak memory in MB (the largest of the group)**

| Group | Original, 1 thread | Original, 4 threads | `--threads 1` | `--threads 4` | Peak MB, original | Peak MB, `--threads 1` | Peak MB, `--threads 4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `pairwise_50_5_0.2` | 5.46 | 5.04 | 4.14 | 3.81 | 34 | 51 | 51 |
| `pairwise_50_5_0.2_panel` | 5.42 | 5.09 | 4.11 | 1.65 | 373 | 574 | 576 |
| `pairwise_500kb_1_0.2` | 65.1 | 64.9 | 71.3 | 70.9 | 34 | 52 | 52 |
| `pairwise_500kb_1_0.2_panel` | 64.8 | 64.0 | 71.9 | 18.6 | 373 | 568 | 573 |
| `pairwise_1000_100_0.1` | 8.62 | 8.66 | 7.76 | 7.37 | 34 | 52 | 52 |
| `pairwise_1000_100_0.1_panel` | 8.46 | 8.69 | 7.74 | 2.26 | 373 | 572 | 572 |
| `pairphase_50_5_0.2` | 19.4 | 19.5 | 8.94 | 8.59 | 34 | 51 | 51 |
| `pairphase_50_5_0.2_panel` | 19.6 | 19.4 | 8.90 | 2.55 | 373 | 574 | 577 |
| `pairphase_200kb_1_0.5` | 170 | 169 | 125 | 125 | 34 | 52 | 52 |
| `pairphase_200kb_1_0.5_panel` | 169 | 169 | 125 | 32.2 | 373 | 576 | 578 |
| `pairwise_100kb_1_0.8_extract` | 2.36 | 2.36 | 1.83 | 1.51 | 30 | 43 | 43 |
| `pairwise_100kb_1_0.8_extract_panel` | 2.00 | 2.18 | 1.18 | 0.71 | 326 | 422 | 423 |

* **On one thread** plink_fast needs 1.1 to 1.3 times less CPU time than PLINK for
  `--indep-pairwise` with a window counted in variants, **9 to 11 % more with a window of
  500 kb** (71.1 s against 64.9 s over the 22 chromosomes, 71.8 s against 64.6 s on the
  whole panel), 2.2 times less for `--indep-pairphase 50 5 0.2` and 1.4 times less for
  `--indep-pairphase 200 kb 1 0.5`.
* **On four threads** the whole panel is pruned 3.1 to 7.6 times faster on the clock than
  by PLINK (1.65 s against 5.09 s for `50 5 0.2`, 18.6 s against 64.0 s for `500kb 1 0.2`),
  for the same CPU time: the chromosomes run side by side. A fileset of one chromosome
  gains nothing from the threads (the rows without `_panel`).
* **Memory:** on the whole panel 0.58 GB against PLINK's 0.37 GB.
* **`--plain`** is 1.2 to 4.6 times slower than PLINK.
* The lists of `pairphase_200kb_1_0.5` are PLINK's, and PLINK's are not the method's where
  a window holds more than 256 variants (`docs/PLINK_NOTES.md`, "Pruning"): the times say
  what PLINK's computation costs in both programs.

### The LD matrix of plink2 (`--r-unphased`, `plink_fast ld`)

369 single runs on the whole panel (69 windows of 500 to 16,000 variants and 300 regions of
0 to 7,181 variants, median 1,112), and `plink_fast ld` once over the 300 regions.
plink2 with `--threads 1` still reads the fileset on further threads: its wall time is below
its CPU time in every row.

**CPU seconds, summed over the runs of a group**

| Group | Runs | Original, 1 thread | Original, 4 threads | `--plain` | `--threads 1` | `--threads 4` | Original / `--threads 1` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `window_bin4_500` | 4 | 3.12 | 3.16 | 2.55 | 2.47 | 2.51 | 1.27 |
| `window_bin_500` | 4 | 3.09 | 3.06 | 2.53 | 2.56 | 2.54 | 1.21 |
| `window_triangle_500` | 4 | 3.06 | 3.10 | 2.46 | 2.45 | 2.46 | 1.25 |
| `window_nomaf_square0_500` | 4 | 3.15 | 3.11 | 2.49 | 2.45 | 2.48 | 1.28 |
| `window_bin4_1000` | 4 | 3.29 | 3.24 | 2.69 | 2.57 | 2.67 | 1.28 |
| `window_bin_1000` | 4 | 3.24 | 3.27 | 2.71 | 2.69 | 2.67 | 1.20 |
| `window_triangle_1000` | 4 | 3.14 | 3.15 | 2.50 | 2.46 | 2.53 | 1.27 |
| `window_nomaf_square0_1000` | 4 | 3.14 | 3.18 | 2.69 | 2.57 | 2.65 | 1.22 |
| `window_bin4_2000` | 4 | 3.69 | 3.70 | 3.32 | 2.77 | 3.27 | 1.34 |
| `window_bin_2000` | 4 | 3.64 | 3.71 | 3.35 | 3.33 | 3.61 | 1.09 |
| `window_triangle_2000` | 4 | 3.20 | 3.19 | 2.75 | 2.60 | 2.72 | 1.23 |
| `window_nomaf_square0_2000` | 4 | 3.40 | 3.48 | 3.32 | 2.75 | 3.21 | 1.24 |
| `window_bin4_4000` | 4 | 5.43 | 5.38 | 5.86 | 3.60 | 5.26 | 1.51 |
| `window_bin_4000` | 4 | 5.47 | 5.63 | 6.12 | 6.49 | 6.24 | 0.84 |
| `window_triangle_4000` | 4 | 3.61 | 3.56 | 3.83 | 2.88 | 3.69 | 1.25 |
| `window_nomaf_square0_4000` | 4 | 4.39 | 4.38 | 5.84 | 3.57 | 5.20 | 1.23 |
| `window_bin4_8000` | 4 | 12.4 | 12.3 | 16.4 | 6.98 | 13.1 | 1.77 |
| `window_bin4_16000` | 1 | 10.9 | 10.2 | 14.9 | 5.27 | 11.3 | 2.08 |
| `region_single` | 300 | 284 | 285 | 240 | 204 | 234 | 1.40 |
| `ld_many` | 1 |  |  | 54.5 | 19.2 | 39.3 |  |
| all singles | 369 | 366 | 366 | 326 | 264 | 312 | 1.38 |

**Wall seconds, and peak memory in MB (the largest of the group)**

| Group | Original, 1 thread | Original, 4 threads | `--threads 1` | `--threads 4` | Peak MB, original | Peak MB, `--threads 1` | Peak MB, `--threads 4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `window_bin4_500` | 2.00 | 2.06 | 2.48 | 2.49 | 442 | 368 | 368 |
| `window_bin_500` | 1.98 | 1.92 | 2.57 | 2.52 | 446 | 369 | 369 |
| `window_triangle_500` | 1.96 | 2.01 | 2.46 | 2.47 | 443 | 366 | 366 |
| `window_nomaf_square0_500` | 2.04 | 2.01 | 2.46 | 2.46 | 434 | 368 | 368 |
| `window_bin4_1000` | 2.16 | 2.06 | 2.58 | 2.55 | 433 | 377 | 376 |
| `window_bin_1000` | 2.16 | 2.10 | 2.71 | 2.58 | 449 | 380 | 380 |
| `window_triangle_1000` | 2.00 | 2.04 | 2.47 | 2.49 | 439 | 371 | 371 |
| `window_nomaf_square0_1000` | 2.05 | 2.05 | 2.58 | 2.53 | 416 | 376 | 376 |
| `window_bin4_2000` | 2.58 | 2.29 | 2.78 | 2.84 | 438 | 411 | 412 |
| `window_bin_2000` | 2.57 | 2.24 | 3.35 | 3.20 | 441 | 426 | 426 |
| `window_triangle_2000` | 2.11 | 2.06 | 2.62 | 2.56 | 436 | 386 | 386 |
| `window_nomaf_square0_2000` | 2.29 | 2.25 | 2.75 | 2.80 | 438 | 411 | 411 |
| `window_bin4_4000` | 4.31 | 2.93 | 3.63 | 3.79 | 465 | 549 | 549 |
| `window_bin_4000` | 4.36 | 3.08 | 6.50 | 4.62 | 544 | 610 | 610 |
| `window_triangle_4000` | 2.53 | 2.23 | 2.88 | 3.04 | 420 | 453 | 453 |
| `window_nomaf_square0_4000` | 3.31 | 2.70 | 3.58 | 3.76 | 496 | 549 | 549 |
| `window_bin4_8000` | 11.3 | 5.54 | 7.00 | 7.50 | 708 | 1,099 | 1,099 |
| `window_bin4_16000` | 10.7 | 4.02 | 5.30 | 5.54 | 1,386 | 3,299 | 3,299 |
| `region_single` | 183 | 158 | 205 | 205 | 643 | 957 | 957 |
| `ld_many` |  |  | 19.3 | 12.1 |  | 1,003 | 1,138 |

* **Single runs.** Over all 369 cases, plink2 used 365.854 CPU seconds on one thread
  and plink_fast used 264.282. For the 300 regions alone, plink_fast used 204 CPU seconds
  against plink2's 284. **plink_fast took more wall time** (205 s against 183 s for
  plink2 with one thread and 158 s with four).
* **Large matrices:** at 8,000 and 16,000 variants plink_fast on one thread needs 1.8 and
  2.1 times less CPU time than plink2 and less wall time than plink2 on one thread (7.0 s
  against 11.3 s for the four of 8,000; 5.3 s against 10.7 s at 16,000). **plink2 on four
  threads is faster on the clock** (5.5 s and 4.0 s), and plink_fast on four threads is no
  faster than on one (7.5 s and 5.5 s) and costs twice the CPU time: the kernel still does
  not scale with threads.
* **`bin` (doubles):** at 4,000 variants plink_fast is slower than plink2 (6.5 CPU seconds
  against 5.5 for the four windows).
* **Memory:** plink_fast needs 3.3 GB for the matrix of 16,000 variants, plink2 1.4 GB; at
  8,000, 1.1 GB against 0.7 GB.
* **Many regions.** Of the 300 regions, 291 produced a matrix and nine had no variants.
  `plink_fast ld` processed the batch in 19.2 CPU seconds on one thread (19.3 s on the
  clock) and in 12.1 s on the clock with four threads (39.3 CPU seconds), with a peak
  of 1.0 to 1.1 GB. Running plink2 once per region used 15 times as much CPU time as
  the one-thread batch. Like `plink_fast clump`, the batch reads the panel once.

## Scaling, on simulated cohorts

Everything above is on one public panel of 503 people. How time and memory grow with the
number of samples can only be seen on other data, so this section is on **simulated
cohorts**, and every number in it is from simulated data. `validation/synthetic/simulate.py`
(the simulator of the port-tool skill, with an option for several chromosomes) makes each
cohort: two subpopulations that differ little (FST 0.01), no relatives, common variants, LD
between neighbouring loci (`--ld 0.995`), four chromosomes, variants 1 kb apart, and two
simulated traits whose summary statistics are the `--clump` files. Its LD is not that of a
real population (no long haplotypes, fewer pairs in near-perfect LD), so clumps and pruned
sets are smaller than on a real panel. The cohorts and the SHA-256 of their files are in
`validation/synthetic/cohorts.tsv`; `validation/synthetic/scaling.py` makes them, runs the
commands and compares every file (0 of 224 files differ: `docs/VALIDATION.md`). Same
machine, one run at a time, every point run twice; the tables give the mean of the two.

Seven cohorts: 500, 2,000, 8,000 and 30,000 samples with 100,000 variants; 2,000 samples
with 20,000 and 500,000 variants; and 2,000 samples and 100,000 variants with 2 % of the
genotypes missing. Six commands (the first and the third are the ones released in 0.3.0):

| Name | Command |
|---|---|
| `clump` | `--clump T1 --clump-p1 0.01 --clump-r2 0.1 --clump-kb 1000` |
| `clump_options` | `--clump T1,T2 --clump-p1 0.01 --clump-p2 0.05 --clump-r2 0.1 --clump-kb 1000 --clump-verbose` |
| `r_square` | `--extract FIRST2000 --r square --keep-allele-order` |
| `ld_table` | `--r2 dprime with-freqs --ld-window 50 --ld-window-kb 1000 --ld-window-r2 0.2` |
| `prune` | `--indep-pairwise 50 5 0.2` |
| `plink2_matrix` | `--chr 1 --from-bp 1 --to-bp 3999001 --maf 0.01 --r-unphased square bin4 ref-based` (4,000 variants; plink2) |

![Simulated cohorts: CPU seconds on one thread against samples and against variants, the original and plink_fast, six commands](img/scaling_cpu.png)

![Simulated cohorts: wall seconds on four threads against samples and against variants](img/scaling_wall4.png)

![Simulated cohorts: peak memory on one thread against samples and against variants](img/scaling_memory.png)

**CPU seconds (mean of the runs of a point)**

| Command | Samples | Variants | Missing | Original, 1 thread | Original, 4 threads | `--threads 1` | `--threads 4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `clump` | 500 | 100,000 | 0 | 0.13 | 0.13 | 0.09 | 0.10 |
| `clump` | 2,000 | 100,000 | 0 | 0.20 | 0.19 | 0.20 | 0.21 |
| `clump` | 8,000 | 100,000 | 0 | 0.63 | 0.66 | 0.80 | 0.83 |
| `clump` | 30,000 | 100,000 | 0 | 1.74 | 1.76 | 2.46 | 2.46 |
| `clump` | 2,000 | 20,000 | 0 | 0.04 | 0.05 | 0.04 | 0.05 |
| `clump` | 2,000 | 500,000 | 0 | 1.02 | 1.03 | 1.04 | 1.12 |
| `clump` | 2,000 | 100,000 | 0.02 | 0.20 | 0.20 | 0.20 | 0.22 |
| `clump_options` | 500 | 100,000 | 0 | 0.21 | 0.20 | 0.16 | 0.16 |
| `clump_options` | 2,000 | 100,000 | 0 | 0.31 | 0.31 | 0.34 | 0.36 |
| `clump_options` | 8,000 | 100,000 | 0 | 0.93 | 0.90 | 1.26 | 1.15 |
| `clump_options` | 30,000 | 100,000 | 0 | 2.87 | 2.92 | 5.47 | 5.10 |
| `clump_options` | 2,000 | 20,000 | 0 | 0.06 | 0.06 | 0.06 | 0.06 |
| `clump_options` | 2,000 | 500,000 | 0 | 1.60 | 1.57 | 1.84 | 1.80 |
| `clump_options` | 2,000 | 100,000 | 0.02 | 0.32 | 0.32 | 0.34 | 0.35 |
| `r_square` | 500 | 100,000 | 0 | 0.25 | 0.24 | 0.18 | 0.20 |
| `r_square` | 2,000 | 100,000 | 0 | 0.58 | 0.57 | 0.27 | 0.29 |
| `r_square` | 8,000 | 100,000 | 0 | 1.93 | 2.02 | 0.67 | 0.66 |
| `r_square` | 30,000 | 100,000 | 0 | 7.20 | 7.51 | 1.91 | 1.91 |
| `r_square` | 2,000 | 20,000 | 0 | 0.58 | 0.59 | 0.27 | 0.27 |
| `r_square` | 2,000 | 500,000 | 0 | 0.63 | 0.65 | 0.29 | 0.32 |
| `r_square` | 2,000 | 100,000 | 0.02 | 0.65 | 0.66 | 0.55 | 0.56 |
| `ld_table` | 500 | 100,000 | 0 | 0.98 | 1.00 | 1.18 | 1.34 |
| `ld_table` | 2,000 | 100,000 | 0 | 1.78 | 1.71 | 1.71 | 1.66 |
| `ld_table` | 8,000 | 100,000 | 0 | 4.68 | 4.71 | 3.21 | 3.24 |
| `ld_table` | 30,000 | 100,000 | 0 | 15.3 | 15.3 | 8.68 | 8.77 |
| `ld_table` | 2,000 | 20,000 | 0 | 0.35 | 0.36 | 0.33 | 0.36 |
| `ld_table` | 2,000 | 500,000 | 0 | 8.98 | 9.00 | 8.28 | 8.32 |
| `ld_table` | 2,000 | 100,000 | 0.02 | 2.08 | 2.09 | 2.16 | 2.34 |
| `prune` | 500 | 100,000 | 0 | 0.04 | 0.04 | 0.03 | 0.03 |
| `prune` | 2,000 | 100,000 | 0 | 0.07 | 0.07 | 0.07 | 0.07 |
| `prune` | 8,000 | 100,000 | 0 | 0.22 | 0.21 | 0.21 | 0.22 |
| `prune` | 30,000 | 100,000 | 0 | 0.68 | 0.71 | 0.74 | 0.80 |
| `prune` | 2,000 | 20,000 | 0 | 0.01 | 0.01 | 0.01 | 0.02 |
| `prune` | 2,000 | 500,000 | 0 | 0.36 | 0.37 | 0.31 | 0.32 |
| `prune` | 2,000 | 100,000 | 0.02 | 0.12 | 0.12 | 0.07 | 0.08 |
| `plink2_matrix` | 500 | 100,000 | 0 | 0.88 | 0.75 | 0.28 | 0.71 |
| `plink2_matrix` | 2,000 | 100,000 | 0 | 1.78 | 1.71 | 0.36 | 0.81 |
| `plink2_matrix` | 8,000 | 100,000 | 0 | 5.28 | 5.10 | 0.53 | 1.01 |
| `plink2_matrix` | 30,000 | 100,000 | 0 | 15.0 | 15.7 | 1.30 | 1.96 |
| `plink2_matrix` | 2,000 | 20,000 | 0 | 1.72 | 1.60 | 0.33 | 0.75 |
| `plink2_matrix` | 2,000 | 500,000 | 0 | 1.70 | 1.62 | 0.37 | 0.77 |
| `plink2_matrix` | 2,000 | 100,000 | 0.02 | 3.59 | 3.40 | 0.39 | 0.41 |

Wall time and peak memory of every point are in `docs/results/scaling_runs.tsv` (and
`python3 validation/bench_report.py tables` prints them). What they show:

* **Clumping grows faster with samples in plink_fast than in PLINK.** At 500 samples
  plink_fast needs less CPU time (0.09 s against 0.13 s), at 2,000 the same, **at 8,000 and
  30,000 more: 0.80 s against 0.63 s, and 2.46 s against 1.74 s.** With the options of
  `--clump` the gap is wider: 5.47 s against 2.87 s at 30,000 samples. On four threads the
  released `--clump` is 2.4 times faster on the clock than PLINK at 30,000 samples (0.74 s
  against 1.77 s); the options run on one thread and stay slower (4.45 s against 2.94 s).
* **Clumping needs far more memory than PLINK on a large panel:** 1.09 GB against 20 MB
  (close to the floor of the measurement) at 30,000 samples and 100,000 variants, 0.43 GB
  against 31 MB at 500,000 variants and 2,000 samples. plink_fast's grows with samples times variants (the size of the `.bed` file,
  0.75 GB at 30,000 samples), PLINK's does not. On the public panel (503 people) the two
  were alike.
* **`--r square`** of 2,000 variants: plink_fast needs 1.4 times less CPU time at 500
  samples and 3.8 times less at 30,000 (1.91 s against 7.20 s); with 2 % missing genotypes
  the gain shrinks to 1.2 times (0.55 s against 0.65 s).
* **The LD table:** the same cost up to 2,000 samples (slower at 500: 1.18 s against
  0.98 s), 1.8 times less CPU time at 30,000 (8.7 s against 15.3 s), and there a fifth of
  PLINK's memory (0.40 GB against 2.24 GB). Against variants both grow in step; at 500,000
  variants plink_fast holds 1.77 GB against PLINK's 1.16 GB.
* **Pruning:** the same CPU time at every size (0.74 s against 0.68 s at 30,000 samples);
  on four threads about 3 times faster on the clock, with four chromosomes.
* **plink2's matrix** of 4,000 variants: plink2's time grows with the samples (15.0 CPU
  seconds at 30,000) and plink_fast's far less (1.30 s), 11 times less CPU time; on four
  threads plink_fast takes 0.65 s on the clock against plink2's 4.05 s. At 500 samples
  plink2 on four threads is the faster one on the clock (0.22 s against 0.30 s). plink_fast
  needs 0.25 GB against 0.16 GB at 30,000 samples.
* **Every run here is short.** The largest takes PLINK 15 seconds. On panels of this size
  none of these commands is a cost worth a new tool; the case for plink_fast is many runs on
  one panel (`clump`, `ld`), not one run.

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
* **The parts added after 0.3.0**, measured above. PLINK or plink2 is as fast or faster
  for: the LD table with `with-freqs` and every pair written (14.2 CPU seconds against 21.1)
  and with `d in-phase`; the default LD table and matrices of 4,000 variants (the same
  cost); `--indep-pairwise` with a window of 500 kb on one thread (65 s against 71 s); one
  matrix of plink2 from the whole panel, on the clock (183 s against 205 s over 300
  regions), and a large one on four threads (4.0 s against 5.5 s at 16,000 variants); the
  `bin` matrix of plink2 at 4,000 variants; and, on simulated cohorts, `--clump` from 8,000
  samples up (1.74 CPU seconds against 2.46 at 30,000), in about 20 MB against 1.09 GB.
* **Memory of the new parts:** plink_fast holds a matrix or an `inter-chr` table before it
  writes it, and the whole `.bed` file for clumping: 2.8 times PLINK's memory for a matrix
  of 4,000 variants, 3.3 GB against plink2's 1.4 GB at 16,000, 1.09 GB against 20 MB for
  clumping 30,000 simulated samples.
* **Pruning with `--indep-pairphase` and more than 256 variants in a window** gives PLINK's
  list, which is not the method's: PLINK overwrites its genotype totals there, and the
  program does the same (`docs/PLINK_NOTES.md`, "Pruning"). Its times above are of that
  computation.
* **Not measured:** each case of the public campaigns was run once; panels of more than 503
  real people; simulated cohorts above 30,000 samples or 500,000 variants; other machines.
* **The plain path** (`--plain`) is slower than PLINK for the LD matrix (table above). It is
  there to check the fast path, not to be used.
* **Memory.** The released `--clump` used about as much as PLINK on this panel, more on
  the plain path. The launcher's memory masked most `--r square` measurements in that run.
* **Large traits.** The largest trait here has 3,169 rows. A GWAS with millions of rows
  below `--clump-p1` was not timed.
