<h1 align="center">plink_fast</h1>

<p align="center"><b>Clumping and LD matrices on a reference panel, for many runs at once.<br>PLINK 1.9's output files, byte for byte, at 4.4× less CPU time per run, and every trait of a table in one run.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/plink_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/plink_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="validated" src="https://img.shields.io/badge/validated-508%20traits%20identical-1baf7a"></a>
</p>

| 4.4× | 0 of 508 | 1 file |
|:---:|:---:|:---:|
| less CPU time for one clumping on a panel of 8.55 million variants; 4,564 traits in 2 CPU seconds in one run | traits differ from PLINK 1.9 v1.90b7.2 | no dependencies, Linux, macOS, Windows |

plink_fast is a rewrite in Rust of the LD work PLINK does on a reference panel: of PLINK 1.9,
clumping (`--clump` with its options), the LD reports (`--r` and `--r2` as a matrix or a
table, `--ld`) and LD pruning (`--indep-pairwise`, `--indep-pairphase`); of plink2, the LD
matrix of `--r-unphased`, for one run or for many regions. The method is PLINK's, operation
for operation, so the files are PLINK's. A run of PLINK spends nearly all its time loading the panel, and a
pipeline pays that once per trait; `plink_fast clump` reads the panel once for every trait
of a table. For a single clumping on a small panel PLINK itself takes a fraction of a
second, and nothing is gained.

It covers LD work on a reference panel, not all of PLINK, and will not: [what is here and what is not](AGENTS.md#what-of-the-original-is-here-and-what-is-not).
Its crates are also the PLINK routines of the other fast-genetics tools (below, "The crates").

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/clump-dark.svg">
  <img alt="CPU seconds per trait for clumping on the 1000 Genomes European panel: PLINK 1.9 3.39, plink_fast with PLINK's command line 0.77, plink_fast clump 0.0004 (2.0 seconds for all 4,564 traits)" src="docs/img/clump-light.svg" width="760">
</picture>

<sub>Grey: PLINK 1.9 v1.90b7.2, one run per trait on one thread (1,724 CPU seconds for 508 traits). Blue, middle: plink_fast run the same way (392). Blue, bottom: `plink_fast clump` on the whole table of 4,564 traits, 2.0 CPU seconds in all, divided by the traits. One run on one machine with 4 cores; [docs/BENCHMARKS.md](docs/BENCHMARKS.md).</sub>

## Install

```bash
curl -L -o plink_fast https://github.com/fast-genetics/plink_fast/releases/latest/download/plink_fast-x86_64-linux
chmod +x plink_fast && ./plink_fast selftest
```

One file, nothing else to install: Linux on Intel or AMD, glibc 2.17 or newer, the reference
platform, where results are identical to PLINK 1.9. On other systems build it from source,
which needs a Rust toolchain and a minute:

```bash
git clone https://github.com/fast-genetics/plink_fast && cd plink_fast
cargo build --release && target/release/plink_fast selftest
```

| System | Results |
|---|---|
| Linux, arm64 | identical on the bundled key |
| macOS on Apple silicon | identical on the bundled key |
| Windows, x86-64 | identical on the bundled key |

(The table is of 0.3.0. The parts added since, the options of `--clump`, the LD reports
beyond `--r square`, pruning and the plink2 command, were run on Linux x86-64 only so far and
compile-checked for the other three.)

`selftest` checks the build on your machine: thirteen runs of the bundled keys (at least one
of every part, one of them of plink2) on the plain path, on one thread and on four, every
byte against the original's. There is one mode, so it has nothing
to choose. Containers: `docker run ghcr.io/fast-genetics/plink_fast:latest` (or
`apptainer pull docker://ghcr.io/fast-genetics/plink_fast:latest`), or the Apptainer image
of the release, `plink_fast-X.Y.Z-x86_64.sif`.

## Quick start

```bash
plink_fast clump --bfile panel --in traits.tsv --clump-p1 1 --clump-r2 0.1 --clump-kb 10000 --out run   # one clumping per id
plink_fast --bfile panel --clump gwas.txt --clump-p1 5e-8 --clump-r2 0.1 --clump-kb 10000 --out run     # as plink
plink_fast --bfile panel --extract ids.txt --r square --keep-allele-order --out run                     # as plink
plink_fast --bfile panel --r2 with-freqs --ld-window-kb 500 --ld-window 1000 --ld-window-r2 0 --out run # as plink: the LD table
plink_fast --bfile panel --indep-pairwise 50 5 0.2 --out run                                            # as plink: pruning
plink_fast --bfile panel --chr 1 --from-bp 109100000 --to-bp 109500000 --maf 0.01 \
           --r-unphased square bin4 ref-based --out run                                                 # as plink2
plink_fast ld --bfile panel --regions regions.tsv --maf 0.01 --out run                                  # that matrix per region
```

In: a PLINK 1 binary fileset, and a table with the columns `id`, `rsid`, `pval` (first
line), PLINK's own `--clump` file or list of variants, or a table of regions with the columns
`region_id`, `chr`, `start`, `end` (last line). Out: `run.clumped.tsv` with the index
variants of every trait, PLINK's `run.clumped`, `run.ld`, `run.prune.in` and
`run.prune.out`, or plink2's `run.unphased.vcor1.bin` with its `.vars` file (per region:
`run.ld/<region_id>.unphased.vcor1.bin`). A runnable copy on the bundled data:
`examples/run.sh`.

There is one mode: PLINK's result. No error of PLINK is corrected here, so there is no
`--exact` to give.

## Is it really the same?

The [independent review of 0.4.0](docs/VALIDATION.md#independent-review-of-040) found
215 differences in 4,224 calls. Version 0.4.1 fixes the 19 clumping results and two
invalid-input checks. The remaining 194 comparisons include 193 unsupported calls and
one log expectation for a missing file. The original results and the replay are both
[available](validation/heldout/2026-12-15).

| What was compared with PLINK 1.9 v1.90b7.2 | How much | Different |
|---|---:|---:|
| `--clump` and `--r square` on a synthetic panel: exit status, `.clumped` or `.ld` file, log; each on the plain path, on one thread and on four | 86 runs | **0** |
| The options of `--clump` (several files, `--clump-p2`, the field names, `--clump-index-first`, `--clump-replicate`, `--clump-allow-overlap`, `--clump-verbose`, `--clump-best`, `--clump-annotate`) on synthetic panels: exit status, `.clumped` and `.clumped.best` files, log; three ways as above | 235 runs | **0** |
| The LD reports (`--r`/`--r2` matrices in every shape and encoding, the table with its modifiers and windows, `--ld`) on synthetic panels: exit status, `.ld` or `.ld.bin` file, log; three ways | 394 runs | **0** |
| `--indep-pairwise` and `--indep-pairphase` on synthetic panels: exit status, `.prune.in`, `.prune.out`, log; three ways | 260 runs | **0** |
| Extra PLINK 1.9 cases covering invalid `--extract`, allele order in clumping and pruning, and five-column LD reports | 11 runs | **0** |
| plink2 2.0.0-b.1.4, `--r-unphased ... ref-based` with its filters on synthetic panels: exit status, the matrix and its `.vars` file; three ways (37 of the runs are command lines the program refuses, and are checked to be refused) | 316 runs | **0** |
| A held-out set made by a reviewer that had not seen the tests (cuts of the public panel, a simulated cohort, damaged filesets, bad command lines): exit status, `.clumped` or `.ld` file; 0.3.0, after the fixes its first run on 0.2.1 asked for | 382 runs and 626 traits | **0** |
| `--clump` on the 1000 Genomes European panel (8.55 million variants), traits from the eQTL Catalogue: exit status, `.clumped` file, log; plain path, one thread, four | 508 traits | **0** |
| `plink_fast clump` on those traits in one run: each trait's `.clumped` file | 508 traits | **0** |
| `--r square` on that panel, for the variants of 186 traits and 20 windows of 100 to 4,000 variants: exit status, `.ld` file, log; plain path, one thread, four | 206 lists | **0** |

The comparison is on Linux x86-64, the reference platform; Linux arm64, macOS and Windows
run the bundled keys before every release and must give the same bytes. The last four rows cover the original
0.3.0 scope. The three public rows can
be repeated from public data alone ([validation/public](validation/public/README.md)). The log
that is compared is PLINK's without the lines plink_fast does not write (those of the machine,
the clock, and steps it does not make). A held-out review of 0.2.1 found one wrong matrix, five exit statuses that were not PLINK's and
a log that held less than was claimed; fixed, and the claim made exact, in 0.3.0:
[docs/VALIDATION.md](docs/VALIDATION.md#held-out-review) has it, and lists what is not validated.

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of PLINK that are fixed here</b></summary>

None is corrected: the one mode is the original's result. What PLINK does that a user may not
expect is reproduced and written down in [docs/PLINK_NOTES.md](docs/PLINK_NOTES.md), above
all this: variants whose p-value is stored as 0 are tied, and PLINK takes them as index
variants in the order of the panel, not by strength. And this: `--indep-pairphase` with
more than 256 variants in a window overwrites its own genotype totals in PLINK and prunes
by tables that do not hold counts; the overwrite is the same in every run, so the program
reproduces it and gives PLINK's list, which is not the method's. Keep such windows at 256
variants or fewer, or use `--indep-pairwise`. Three places were found where PLINK 1.9
reads or writes outside its arrays and its result is not defined (a pruning step above the
window, some centimorgan windows, one form of a `--ld-snps` range): there the program stops
with a message instead of guessing.

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Options | Writes |
|---|---|---|
| `plink_fast --bfile P --clump FILE[,FILE...]` | `--clump-p1` (0.0001), `--clump-p2` (0.01), `--clump-r2` (0.5), `--clump-kb` (250), `--clump-field`, `--clump-snp-field`, `--clump-index-first`, `--clump-replicate`, `--clump-allow-overlap`, `--clump-verbose`, `--clump-best`, `--clump-annotate`, `--keep-allele-order`, `--out` | `OUT.clumped`, with `--clump-best` also `OUT.clumped.best`, `OUT.log` |
| `plink_fast clump --bfile P --in TABLE` | `--clump-p1`, `--clump-p2`, `--clump-r2`, `--clump-kb`, `--id-col`, `--snp-col`, `--p-col`, `--plink-files DIR`, `--out` | `OUT.clumped.tsv`, `OUT.traits.tsv` |
| `plink_fast --bfile P --r` or `--r2` with `square`, `square0` or `triangle` | `spaces`, `bin`, `bin4`, `--extract FILE`, `--keep-allele-order`, `--out` | `OUT.ld`, or `OUT.ld.bin` with `bin` and `bin4`; `OUT.log` |
| `plink_fast --bfile P --r` or `--r2` (the table) | `inter-chr`, `with-freqs`, `in-phase`, `d`, `dprime`, `dprime-signed`, `yes-really`, `--ld-window` (10), `--ld-window-kb` (1000), `--ld-window-cm`, `--ld-window-r2` (0.2), `--ld-snp`, `--ld-snps`, `--ld-snp-list`, `--extract FILE`, `--keep-allele-order`, `--out` | `OUT.ld`, `OUT.log` |
| `plink_fast --bfile P --ld ID1 ID2` | `hwe-midp`, `--extract FILE`, `--keep-allele-order`, `--out` | lines of `OUT.log` |
| `plink_fast --bfile P --indep-pairwise W S T`, `--indep-pairphase W S T` | the window as `Wkb` or `W kb`, `--extract FILE`, `--keep-allele-order`, `--out` | `OUT.prune.in`, `OUT.prune.out`, `OUT.log` |
| `plink_fast --bfile P --r-unphased square bin4 ref-based` (plink2) | `square0`, `triangle`, `bin`, `--maf` (none), `--chr`, `--from-bp`, `--to-bp`, `--extract FILE...`, `--force-intersect`, `--out` | `OUT.unphased.vcor1.bin`, `OUT.unphased.vcor1.bin.vars`, `OUT.log` (the program's own log) |
| `plink_fast ld --bfile P --regions TABLE` | `--maf`, `--extract FILE...`, `{chr}` in `P`, `--out` | `OUT.ld/<region_id>.unphased.vcor1.bin` and `.vars`, `OUT.regions.tsv` |
| `plink_fast selftest`, `version`, `--help` | | |

Everywhere: `--threads N` (default all) and `--plain` (the original's own steps on one
thread); neither changes a byte that is written. Each selected column in a batch clump
table must occur exactly once. The two plink2 commands accept plain and Zstandard
`--extract` lists. Not available, and the program stops when
asked: `--clump-range`, a gzip-compressed `--clump` file, the `gz` modifier of `--r`/`--r2`,
`--indep`, `--clump` with `--extract`, PLINK's filters other than `--extract`, plink2's text matrix and table of pairs,
`--r-unphased` without `ref-based`, the sex chromosomes, and every other option of PLINK and
plink2 ([the list](AGENTS.md#what-of-the-original-is-here-and-what-is-not)). Nothing is
ignored. Defaults a user may not expect, all the original's: a table of `--r` or `--r2`
leaves out pairs with r2 below 0.2 unless `--ld-window-r2 0` is given; without
`--keep-allele-order` the sign of r follows each variant's rarer allele; the plink2 command
filters by `--maf` only when `--maf` is given
([AGENTS.md, "Things that go wrong"](AGENTS.md#things-that-go-wrong)).

</details>

<details>
<summary><b>How it was validated</b></summary>

[Independent review](docs/VALIDATION.md#independent-review-of-040) found 215 differences
in 4,224 calls on 0.4.0 and 194 on the unchanged set after the fixes in 0.4.1.

A bundled answer key made by PLINK 1.9 itself on a synthetic panel (86 runs, 38 of which
PLINK stops on: ties, duplicates, p-values of 0, variants not in the panel, broken files,
options out of range, bad command lines), run on every platform; and a public campaign in which PLINK and
plink_fast clump the same 508 traits on the 1000 Genomes European panel and every file is
compared. `python3 validation/public/campaign.py` repeats it. mr_fast's whole answer key,
which clumps through ieugwasr, passes on the same code.

The parts added after 0.3.0 each have a bundled key made by the original itself, run three
ways (plain path, one thread, four): 235 runs of the options of `--clump`, 394 of the LD
reports, 260 of pruning and 11 added cases (986 PLINK 1.9 runs including the first 86),
and 316 runs of
plink2 2.0.0-b.1.4 for its LD matrix. During the port each part was also compared with the
original on random inputs (numbers in [docs/VALIDATION.md](docs/VALIDATION.md)), and each
has a held-out review, stored in `validation/heldout/` and reported there.

The public campaign of these parts (9 December 2026, the 1000 Genomes European panel,
`python3 validation/public/parts_campaign.py PART` repeats it): every case run by the
original and by plink_fast three ways (plain path, one thread, four), exit status, every
file and the log compared.

| Part | Cases | Runs of plink_fast | Files compared | Cases that differ |
|---|---:|---:|---:|---:|
| The options of `--clump` (102 traits, six sets of options) | 612 | 1,836 | 2,193 | 0 |
| The LD reports (96 matrices, 114 tables, 220 runs of `--ld`) | 430 | 1,290 | 630 | 0 |
| Pruning (six settings, 22 chromosomes and the whole panel) | 138 | 414 | 828 | 0 |
| The LD matrix of plink2 (69 windows, 300 regions) | 369 | 1,107 | 2,160 | 0 |
| `plink_fast ld` on the same 300 regions | 300 | 3 | 1,746 | 0 |

**The first run of the pruning campaign did not pass, and found an error of PLINK.** With
`--indep-pairphase 200 kb 1 0.5` the lists of the program as it then was differed from
PLINK's on 12 chromosomes and on the whole panel, by 2 to 26 variant names each; the five
other settings, `--indep-pairphase 50 5 0.2` among them, gave PLINK's lists on every
chromosome. The cause is in PLINK: with more than 256 variants in a window,
`--indep-pairphase` clears bits past the end of an array of flags and so overwrites the
genotype totals of the first variants of the window, and pairs are then pruned by tables
that do not hold counts. With `500 1 0.2` on the first 3,000 variants of chromosome 21
PLINK keeps 82 variants where the same walk without the overwrite keeps 507. There is one
mode here, the original's result, so the program now does what PLINK does, bit for bit,
and the campaign was run again on the same day: 138 cases, none differs. For a result
that is the method's, keep the window of `--indep-pairphase` at 256 variants or fewer
(with a kb window: fewer than 257 variants within it anywhere in the fileset), or use
`--indep-pairwise`, which does not have the error, in PLINK and here
([docs/PLINK_NOTES.md](docs/PLINK_NOTES.md), "Pruning";
[docs/VALIDATION.md](docs/VALIDATION.md)).

On simulated cohorts (500 to 30,000 samples, 20,000 to 500,000 variants) six commands were
run by the original and by plink_fast, twice each: 224 files of plink_fast compared, 0
differ.

A held-out review (8 December 2026): a reviewer that had not seen the tests made 439 calls
with PLINK 1.9 and ran 0.2.1 on them once. It did not pass. All 626 traits of the tables
were PLINK's, and 381 of the 382 runs of `--clump` and `--r square` had PLINK's data file;
one `.ld` file was wrong without an error, five exit statuses were not PLINK's, and the
logs lacked lines that the documents said they held (in 24 runs, PLINK's lines on
phenotypes). 0.3.0 fixes the file and the statuses and states exactly what the log holds;
on it every run of the set has PLINK's file and status
([docs/VALIDATION.md](docs/VALIDATION.md#held-out-review)).

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

On the public panel a clumping costs about as much as loading the panel, so
the gain of `plink_fast clump` grows with the number of traits, and the single run's gain
(4.4 times) with the size of the panel's variant table. Both programs used 0.4 to 0.5 GB
to clump on 8.55 million variants. Loading the panel accounts for most of the time for
LD matrices up to 1,000 variants. PLINK used 2.2 to 2.5 times as much CPU time as
plink_fast for these matrices and 1.7 times as much at 4,000 variants.

The parts added after 0.3.0, on the same panel, CPU seconds on one thread summed over the
cases of the public campaign (9 December 2026, a machine with 4 cores and 15 GB; each case
run once):

| Part | Original | plink_fast | Original / plink_fast | Where the original is as fast or faster |
|---|---:|---:|---:|---|
| The options of `--clump`, 612 runs | 1,479 | 383 | 3.9 | none on this panel |
| The LD reports, 430 runs | 230 | 164 | 1.4 | table with `with-freqs` and every pair (14.2 against 21.1), `d in-phase`; the same cost for the default table and matrices of 4,000 |
| Pruning, 138 runs | 539 | 437 | 1.23 | window of 500 kb (65 against 71) |
| The LD matrix of plink2, 369 single runs | 366 | 264 | 1.38 | wall time of single runs (183 s against 205 s for 300 regions), large matrices on four threads, `bin` at 4,000 variants |
| `plink_fast ld`, 300 regions in one run | 284 | 19.2 | 15 | |

PLINK prunes the whole panel with `--indep-pairwise 50 5 0.2` in 5.2 CPU seconds, so
pruning is not a cost worth porting for its speed; plink_fast on four threads does it in
1.65 s on the clock against 5.09 s.

As the number of samples grows (simulated cohorts, 100,000 variants, every point run
twice): **clumping in plink_fast becomes slower than PLINK from 8,000 samples (2.46 CPU
seconds against 1.74 at 30,000) and needs 1.09 GB there against PLINK's 20 MB**, because it
holds the whole `.bed` file; `--r square` of 2,000 variants goes from 1.4 to 3.8 times less
CPU time than PLINK between 500 and 30,000 samples; the LD table costs the same up to 2,000
samples and 1.8 times less at 30,000; pruning costs the same throughout; plink2's matrix of
4,000 variants costs 11 times less CPU time at 30,000 samples (1.30 s against 15.0 s).
Tables and charts: [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

![CPU seconds on one thread against samples and variants, simulated cohorts](docs/img/scaling_cpu.png)

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

* The panel is opened once for all traits, and only the genotypes a run needs are read.
* The variant table is read on several threads, into the same panel as PLINK's loader gives.
* Clumps are formed chromosome by chromosome on the threads; with many traits, each trait
  runs on one thread and the traits side by side.
* `--plain` runs PLINK's own steps on one thread; the tests require the same bytes from both.

</details>

<details>
<summary><b>Limitations</b></summary>

PLINK 1 binary filesets only, sorted by position, autosomes only. Of PLINK's filters only
`--extract` (and for the plink2 command `--maf`, `--chr`, `--from-bp`, `--to-bp`,
`--extract`). No `--clump-range`, no gzip input or output, no `--indep`; of plink2 the binary
matrix with `ref-based` only. `plink_fast clump` takes the four thresholds, not the other
options of `--clump`. The LD reports and pruning on one thread cost about what PLINK costs
(1.4 and 1.23 times less CPU time over the public campaign, more in some cases and less
in others); they are here for the same bytes in one program and for the threads.
`--indep-pairphase` with more than 256 variants in a window gives PLINK's list, which is
not the method's (an error of PLINK that is reproduced). Clumping holds the whole `.bed` file in memory. `plink_fast ld` has no
memory budget. A released binary for Linux x86-64 only. On public data, LD matrices of
PLINK 1.9 were compared up to 4,000 variants and those of plink2 up to 16,000.

</details>

## The crates

Other tools take PLINK's routines from here, pinned by tag. A released routine never changes
a bit.

| Crate | Holds | Its answer key |
|---|---|---|
| `fast_plink` (`crates/plink`) | a PLINK 1 binary fileset as PLINK 1.9 loads it (`Panel`), with PLINK's reading of numbers and wrapping of log lines | 40 synthetic filesets as PLINK 1.9 v1.90b7.2 loads them: errors, counts, variants in order, the counted allele, every founder's genotype (`validation/panel/make_key.py`) |
| `fast_plink_ld` (`crates/ld`) | PLINK 1.9 `--clump` and `--r square --keep-allele-order`: the `.clumped` and `.ld` files and the log, a plain path beside a fast one; beside them the options of `--clump`, the LD reports (`--r`, `--r2`, `--ld`) and pruning | through the program: 986 runs of PLINK 1.9 v1.90b7.2 on synthetic panels, status, files and log (`tests/key`, `validation/key/make_key.sh`); and mr_fast's key, which runs the routines released before |
| `fast_plink2` (`crates/plink2`) | the LD matrix of `plink2 --r-unphased square bin4 ref-based` and plink2's `--maf` filter, from the 2-bit genotype rows of a PLINK 1 fileset; AVX-512, AVX2 or plain loops with the same bytes | 11 synthetic filesets with the matrices and kept variants of plink2 2.0.0-b.1.4 at `--maf 0.01` and `0` (`validation/plink2/make_key.sh`) |

For the 0.4.1 behavior, use `clump_opts::plink_clump_opts_v2` with the allele-order
argument, `ldrep::plink_ld_v2`, and `Genotypes::maf_v2` or `passes_maf_v2`.
The earlier entry points keep the 0.4.0 behavior. Pin the crates by tag.

```toml
fast_plink  = { git = "https://github.com/fast-genetics/plink_fast", tag = "v0.4.1" }
fast_plink2 = { git = "https://github.com/fast-genetics/plink_fast", tag = "v0.4.1" }
```

## Upstream and licence

| | |
|---|---|
| Original | [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) v1.90b7.2, by Shaun Purcell and Christopher Chang; for the crate `fast_plink2`, [PLINK 2](https://www.cog-genomics.org/plink/2.0/) 2.0.0-b.1.4, by Christopher Chang |
| Which PLINK 1.9 | v1.90b7.2, the last beta. PLINK 1.9 has since left beta (v1.9.0 to v1.9.2, December 2026), and a PLINK 1.9 downloaded today is one of these. They changed `--clump-replicate` and `--clump-best` to follow PLINK's documentation (v1.9.1), so with those two options their files can differ from plink_fast's; the other parts were not compared with them |
| Licence of the original | GPL-3 (PLINK 1.9), GPL-3.0-or-later (PLINK 2) |
| What was ported | `crates/plink` follows PLINK 1.9's loading of a fileset and its writing of numbers; `crates/ld` follows `--clump`, the LD reports and pruning of `plink_ld.c`; `crates/plink2` follows plink2's `--r-unphased` and `--maf`; all operation for operation. The plink2 command around that crate (filters, stops, file names) follows no source: it was made from runs of the pinned plink2 |
| Other code followed | none (files and notices in [THIRD_PARTY.md](THIRD_PARTY.md)) |
| Licence of plink_fast | GPL-3.0-or-later |

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents, and how to work on this repository
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): what was timed, and where it is not faster
- [docs/PLINK_NOTES.md](docs/PLINK_NOTES.md): what PLINK does that a user may not expect, p-values of 0 above all
- [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute
- The proposal and its measurements: [fast-genetics/skills, issue 67](https://github.com/fast-genetics/skills/issues/67)

Written by Claude (Anthropic's AI model) under the direction of camwolford.

## How to cite

PLINK is the work of Shaun Purcell, Christopher Chang and colleagues. Please cite their
papers:

* Purcell S, Neale B, Todd-Brown K, et al. (2007). [PLINK: a tool set for whole-genome
  association and population-based linkage analyses](https://doi.org/10.1086/519795).
  *American Journal of Human Genetics* 81:559-575.
* Chang CC, Chow CC, Tellier LCAM, Vattikuti S, Purcell SM, Lee JJ (2015). [Second-generation
  PLINK: rising to the challenge of larger and richer datasets](https://doi.org/10.1186/s13742-015-0047-8).
  *GigaScience* 4:7.

A sentence to copy if you have used plink_fast:

> Clumping was performed as in PLINK 1.9 ([Purcell et al., 2007](https://doi.org/10.1086/519795); [Chang et al., 2015](https://doi.org/10.1186/s13742-015-0047-8)) using plink_fast v0.3.0, a reimplementation of `--clump` of PLINK v1.90b7.2 that reproduces its results exactly.
