# Validation

A result is right when it is PLINK's, byte for byte: the exit status, the `.clumped` or `.ld`
file, and the log. The log that is compared is PLINK's from the line after its list of
options on, without the lines that depend on the machine or the clock (host, directory,
times, seed, memory, threads) and without the lines of steps plink_fast does not make: the
`.nosex` file, the pass over all genotypes for allele frequencies and the genotyping rate,
and the reading of phenotypes. `keep` in `validation/key/make_key.sh` is that filter, and
plink_fast writes exactly what it leaves. No comparison has a tolerance. For the parts added
after 0.3.0 the files are `.clumped` and `.clumped.best`, `.ld` and `.ld.bin`, `.prune.in` and
`.prune.out`, under the same rule and the same filter. For the plink2 command the result is
plink2's exit status, its matrix and its `.vars` file; plink2's log is not compared (the
program writes its own).

The sections "The public campaign" and "Held-out review" below are of `--clump` with its three
thresholds and `--r square --keep-allele-order`, the program of 0.3.0. The parts added since
have their own sections further down, each with its key, its public campaign (run on 9
December 2026 with `validation/public/parts_campaign.py`) and its held-out review. All four
campaigns passed. The first run of the pruning campaign did not: it found an error of PLINK
in `--indep-pairphase` with more than 256 variants in a window, which the program now
reproduces ("Pruning" below).

## Independent review of 0.4.0

On 15 December 2026, the director of [the port review](https://github.com/fast-genetics/skills/issues/65)
requested an independent check of the published tool and its crates, followed by fixes and a
release. A separate session from the one that wrote the port made the set before reading
the implementation, tests or key. The first run used the published Linux x86-64 binary
of 0.4.0 (`55d0f29`). The [scripts and results](../validation/heldout/2026-12-15/)
include the manifest frozen before that run, SHA-256
`3dbc6b07bcdabbf02388b379dd94dfb50a02d056bd187b1cbeedb46968c86475`.

The set contains 3,449 calls of PLINK 1.9 and 775 calls of plink2. It uses 243 variants
from chromosomes 9 and 14 of the public HapMap III tutorial panel (165 people), three
seeded cohorts, and constructed or damaged filesets. It covers clumping, LD matrices
and tables, two-locus reports, both pruning commands, and plink2's filtered matrices.
Two additional batch checks compare six traits and five regions with the original single
runs. No complete panel was reused from the bundled key. One no-input case (`t0409`,
a missing fileset) repeats the check in `cl_bfile_absent`.

The two original executables matched the recipe hashes. The review ran the pinned
programs and libraries in Debian bookworm-slim under Docker. The plink2 runtime needed
`libquadmath.so.0` added. Five repeated reference cases agreed. A one-byte change in a
copy of a pruning result failed the comparison at the altered byte. The comparison checks
statuses, data files byte for byte, PLINK's log after the documented omissions, and
plink2 log and diagnostic conventions. It does not require the text of plink2's own log.

| Version | PLINK 1.9 differences | plink2 differences | Total different | Total matching |
|---|---:|---:|---:|---:|
| [0.4.0 first run](../validation/heldout/2026-12-15/first-differences.tsv) | 211 | 4 | 215 | 4,009 |
| [0.4.1 replay](../validation/heldout/2026-12-15/after-differences.tsv) | 192 | 2 | 194 | 4,030 |

Each row gives the count in **each** mode. Default and `--plain` agreed on every
single call, and both batch checks passed in both modes. The replay changed only the
21 results below.

* In 19 clumping calls, the program accepted `--keep-allele-order` but still reordered
  alleles. Fifteen verbose files and seven best-proxy files differed, with three calls
  in both groups. For example, in `t0603` the proxy of s93 was s105 (r² 0.243) instead
  of s94 (0.711). The CLI now uses the requested order for phase and proxy selection.
  A six-founder example also changes clump membership.
* In `t0361` and `t0362`, plink2 stopped with 6 at a malformed centimorgan field.
  The program wrote matrices of 137 and four variants. Validation now precedes
  `--extract`, even if that list omits the damaged row.

The remaining 194 differences stay in the counts. The program explicitly refuses
`--clump` with `--extract` (192 calls) and a fractional `--from-bp` (`t0454`).
For `t0447` both programs return 3 for a missing list. The frozen rule expected a
log for that status. The program checks for the file during command-line processing,
prints the diagnostic and writes no log.

### Checks after the first run

* A five-column PLINK 1.9 `.bim` omits cM. The LD table had used base pairs as cM,
  dropping all three pairs of a small example. The new routine uses zero cM.
* For 1,000 founders and `--maf 0.0005`, the old filter selected a and c instead of b
  and c. The command now follows plink2's order of operations for the A2 frequency.
  The single and batch matrices agree with plink2, including the variant names.
* plink2 checks IID 0, malformed alleles and centimorgan values, and stops with 7
  if every selected position is negative. The CLI now checks these cases and reads
  Zstandard ID lists, including mixed plain and compressed files. The old reader could
  silently drop the IDs from a compressed file.
* Repeating a selected batch clump column could silently change the index variant
  when the two columns were exchanged. The program now reports the ambiguous header.
* Both PLINK and the program change their pruning lists with `--keep-allele-order`
  in `prune_big_pp_order` (1,784 retained versus 1,764 without the flag). The earlier
  description was wrong. The two runs are now in the key.
* Regenerating the plink2 crate's synthetic panels depended on the thread count of
  `--dummy`. With four threads fixed, all 77 files reproduced. The original's recipe
  now installs the missing runtime library.
* Recounting saved public results separated single and batch CPU totals, file
  comparisons and expected absences. The [benchmark notes](BENCHMARKS.md) explain
  the memory floor from the Python launcher. No timing run was repeated.

The command keys gained seven cases from PLINK 1.9 and 15 from plink2. The Rust
tests also cover the batch errors and compare released crate routines with the new
entry points. The earlier campaign and held-out numbers below describe their
original runs.

## The bundled answer key

`tests/key` holds 986 runs of PLINK 1.9 v1.90b7.2 (`cases.tsv`), all made by PLINK itself
(`validation/key/make_key.sh`) on synthetic filesets: the 86 of 0.3.0 described here, and
235, 394 and 260 of the parts added since (their sections below), and 4 added after their
held-out reviews (`usage_extract_two*`, `usage_extract_three`), plus seven in 0.4.1
(four clump, two LD table and one pruning case). `cargo test --release`
runs every one on the plain path, on one thread and on four (2,958 runs). `tests/key2` holds
316 runs of plink2 (below).

**PLINK against itself.** In the earlier thread check the then-current key was also run by PLINK with `--threads 2`
and with `--threads 4` (the key is made with one): 0 of the 2,646 files of the key differ,
`--clump` with its three thresholds and `--r square` included. PLINK's results here do not
depend on its threads.


The 86 of 0.3.0, on a synthetic
panel of 900 variants and 120 people: 47 of `--clump`, 18 of
`--extract ... --r square --keep-allele-order` and 21 of command lines PLINK refuses or has
nothing to do for, with ordinary inputs and with the ones PLINK
has rules of its own for (ties, duplicates, p-values of 0 and below the smallest double, variants not in the panel, lines that are short,
blank or tab-separated, missing columns, a missing file, options out of range, an empty
list). 43 of them were added after the held-out review below: bytes outside ASCII in a list,
a table and a `.bim` file, line ends of Windows and of old Macs, p-values that are not
numbers, option values at the edge of what PLINK takes, filesets with sexes, phenotypes and
non-founders, with names that occur twice, and with a `.bed` file that does not start with
PLINK's bytes, a directory in the place of a file, and bad command lines. 38 of the 86 are
runs PLINK stops on or has nothing to do in. They are run three ways (258 runs), and
`plink_fast clump` against the single runs.
CI runs it on Linux x86-64 on every pull request and on Linux arm64, macOS on Apple silicon
and Windows x86-64 before a release. The crates `fast_plink` and `fast_plink2` have keys of
their own (see the README).

mr_fast's whole answer key, which holds clumping and LD matrices against PLINK through
ieugwasr, passes on `fast_plink_ld` as well (159 tests; run in mr_fast).

## The public campaign

PLINK 1.9 and plink_fast on public data: the 1000 Genomes phase 3 European panel (503 people,
8,550,156 variants) and a table of gene expression in blood from the eQTL Catalogue (4,564
genes as traits, 709,545 rows). How to get both and run it: `validation/public/README.md`.

Every ninth trait of the sorted ids was run, 508 traits with 1 to 3,169 rows (median 41),
with `--clump-p1 1 --clump-r2 0.1 --clump-kb 10000`, as `ieugwasr::ld_clump()` is called on
this table:

| Compared with PLINK's one run per trait | Runs | Differences |
|---|---|---|
| `plink_fast --clump ... --plain`: exit status, `.clumped`, log | 508 | 0 |
| the same with `--threads 1` | 508 | 0 |
| the same with `--threads 4` | 508 | 0 |
| `plink_fast clump` on the table of the 508 traits: each trait's `.clumped` file | 508 | 0 |
| `plink_fast clump` on all 4,564 traits, one thread against four: the output file | 1 | 0 |

PLINK formed 717 clumps in the 508 traits and stopped on none. Every run is in
`docs/results/public_runs.tsv`.

### The LD matrix (`validation/public/ld_campaign.py`)

`--extract FILE --r square --keep-allele-order` on the same panel, for 206 lists of variants:
the variants of 186 traits of the table (every 23rd trait with at least two rows; 2 to 968
variants, median 74), and 20 windows of 100, 500, 1,000, 2,000 and 4,000 consecutive
variants on chromosomes 1, 6 (from 29 Mb, inside the MHC), 15 and 22.

| Compared with PLINK's run | Lists | Differences |
|---|---|---|
| `plink_fast ... --plain`: exit status, `.ld`, log | 206 | 0 |
| the same with `--threads 1` | 206 | 0 |
| the same with `--threads 4` | 206 | 0 |

PLINK stops on 8 of the lists (traits with 2 to 15 variants, none of which is in the panel: "No variants remaining after --extract", status 12), and plink_fast stops with the same status and log.
Every run is in `docs/results/public_ld_runs.tsv`.

## Held-out review

The bundled key and the campaigns above were made by the session that wrote the port, which
can fit a port to its own cases. On 8 December 2026 a second agent was started with a brief
alone and judged version 0.2.1 on a set of its own.

* **Who.** Directed by the maintainer who directs this work. The port was written, and the
  review made, in Claude Code; the reviewer ran on another model of the same maker than the
  porter, in a context of its own. The names of the two models are left for the maintainer
  to add: a session may not write its own model into a repository.
* **What the reviewer saw before the set was fixed:** PLINK's documentation and executable,
  the sections of `AGENTS.md` on what is covered and how the program is used, and the recipe
  of the original. Not the tests, the validation scripts, the documents, the source, or the
  issues. It was not told where the program was until the hash of its set had been posted
  ([issue 67](https://github.com/fast-genetics/skills/issues/67#issuecomment-7524934937)):
  SHA-256 of `manifest.tsv` `143e7de871f0022aa4c2e3c441db7fb7edd76a248a14a257692f0ab1660b37f3`.
* **The set** (`validation/heldout/2026-12-08/`, seed 20261208): 439 calls. 279 of `--clump`,
  103 of `--extract --r square --keep-allele-order`, 27 of `plink_fast clump` on tables (626
  traits, each run through PLINK on its own), 30 of options that are not ported. On cuts of
  the public panel (one and several chromosomes), the whole panel, panels of 5 and 50
  people, panels with missing genotypes, non-founders, phenotypes, odd `.bim` files and
  names that occur twice, a simulated cohort with families, and damaged filesets; with ties,
  p-values of 0 and below the smallest double, text that is not a number, other line ends, a
  byte order mark, long lists, options out of range and bad command lines. The porter's key
  of 43 runs had none of the panels and about a third of the classes. PLINK run twice on 17
  of the calls wrote the same files. To run it again: `validation/heldout/2026-12-08/README.md`.

**The first run, on 0.2.1** (`first_run.tsv`), did not pass:

| Kind | Calls | Data file and exit status as PLINK's | Data file differs | Exit status differs |
|---|---:|---:|---:|---:|
| `--clump` | 279 | 275 | 0 | 4 |
| `--extract --r square` | 103 | 101 | 1 | 1 |
| `plink_fast clump` | 27 (626 traits) | 27 | 0 | 0 |
| not ported | 30 | all stop with status 2 | | |

| Finding | What became of it |
|---|---|
| A list for `--extract` that starts with a UTF-8 byte order mark lost its first variant, without an error: PLINK ends a name at every byte of 0x80 or above, the port did not | fixed in 0.3.0 (`_v2` routines of `fast_plink_ld`); cases `ld_bom`, `ld_high_byte`, `ld_high_byte_panel` |
| The log lacked lines the documents said it held: the banner, the list of options, the lines of a pass over all genotypes, and (in 24 calls on a panel with phenotypes, which no test reached) PLINK's lines on phenotypes | the log is unchanged; the documents now say exactly what it holds (top of this page), the key's filter drops the phenotype lines, and the key has filesets with phenotypes, sexes and non-founders. Under the reviewer's own rule, fixed before the run, every log still differs for that reason |
| An option given twice, or without its value: status 2 where PLINK gives 5, and other words | fixed: PLINK's order of checks, messages and statuses; the `usage_` cases |
| A directory as the `--clump` file: status 2 "Failed to open" where PLINK gives 7 "File read failure." | fixed; `clump_directory`, `ld_directory` |
| A `.bed` file with wrong first bytes was called "not ported" (2) where PLINK stops with 3 | fixed: the rule of `plink.c`; `clump_bad_magic`, `ld_bad_magic`. The four older layouts PLINK reads are still refused, and said to be |
| The key of the panel reader was made with Ubuntu's package of the same PLINK version, not the pinned executable | made again with the pinned executable: the same files |
| Several `--clump` files and `--r square` with a modifier stopped with a message that read like a parse error | they stop with a `plink_fast:` message |

**The second run, on 0.3.0** (`second_run.tsv`), by the same reviewer on the unchanged set:
all 382 runs of `--clump` and `--r square` have PLINK's data file (or none where PLINK
writes none) and PLINK's exit status, all 626 traits of the tables are PLINK's, the 30 calls
of what is not ported stop with status 2 and a `plink_fast:` message, and all 381 logs are
PLINK's under the filter described at the top of this page. `--plain`, `--threads 1` and
`--threads 4` wrote the same bytes on a sample of 40 calls, in both runs. In the changed
code the reviewer found two more differences (`--threads +2`, which PLINK takes, and
`--extract` with nothing to compute, where PLINK ends with status 10); both are fixed and in
the key (`usage_threads_plus`, `usage_extract_only`). It also compared 96 `.bed` files with
wrong first bytes or sizes and 26 bad command lines with PLINK: the same stops.

What the review does not show: anything about speed, the other platforms, or the lines of
PLINK's log that the program does not write.

## The options of `--clump`

* **The key:** 235 cases named `co_*` in `tests/key/cases.tsv`, on the panel of the first 86
  and on three further synthetic filesets (`tests/key/panel/co_mix.*`: 123 people of whom 9
  are children, 360 variants on chromosomes 1, 3 and 5, alleles of several letters, missing
  calls, variants with one allele and variants without a call, long names; `co_nofounders.*`;
  `co_unsorted.*`). They cover several files (comma and space, the same file twice, odd
  commas, files with different headers), `--clump-p2` (the default, ties with both
  thresholds, values PLINK refuses, `nan`), `--clump-field` and `--clump-snp-field` with
  several names, `--clump-index-first`, `--clump-replicate`, `--clump-allow-overlap`,
  `--clump-verbose`, `--clump-best`, `--clump-annotate` and their combinations, variants on
  several lines, files that are missing, empty or malformed, the refusals, and PLINK's
  command-line errors. Status, `.clumped`, `.clumped.best` and log, each three ways.
* **Held to the released routine:** `crates/cli/tests/clump_opts.rs` requires the new routine,
  given one file and no option, to give the status, log and file of the released one on
  every input of the key, on two filesets, with four sets of parameters; and
  `plink_fast clump` with `--clump-p2` to write for each trait the file of the single run.
* **Random runs against PLINK:** `validation/clumpopt/compare_random.py` (in the repository;
  it needs PLINK and is not run by `cargo test`) runs PLINK and plink_fast on random files
  and random options and compares the status, both files and the log. During the port it
  found one difference (a warning of `--clump-index-first` that the port left out before a
  later error of the command line); after that was corrected, 7,300 runs gave none. The runs
  themselves are not stored.
* **PLINK at 1, 2 and 4 threads** on cases with `--clump-verbose`, `--clump-best`,
  `--clump-annotate` and `--clump-allow-overlap`: the same bytes.
* **Platforms:** tests run on Linux x86-64; the three other targets were compile-checked.
* **Public campaign** (9 December 2026, `validation/public/parts_campaign.py clump`): 612 cases on
  the 1000 Genomes European panel: every 45th trait of the table of the first campaign (102
  traits of 1 to 870 rows), each under six sets of options, run by PLINK with one thread (and
  every fourth trait also with four) and by plink_fast on the plain path, with one thread
  and with four. The sets: `--clump-p1 1e-10 --clump-p2 1e-8 --clump-r2 0.1 --clump-kb 1000`;
  `--clump-p2 1 --clump-verbose --clump-annotate GENE,ROW --clump-allow-overlap`;
  `--clump-best --clump-annotate ROW`; and, with the trait split into two files whose
  columns have different names (`--clump-snp-field SNP RSID --clump-field P PVAL`), the two
  files alone, with `--clump-index-first --clump-replicate`, and with
  `--clump-index-first --clump-best --clump-verbose` (the last five with
  `--clump-p1 1 --clump-r2 0.1 --clump-kb 10000`). PLINK wrote 731 files and stopped on
  none.

  | Compared with PLINK on one thread | Runs | Files | Logs | Differences |
  |---|---:|---:|---:|---:|
  | `--plain`, `--threads 1`, `--threads 4`: exit status, `.clumped`, `.clumped.best`, log | 1,836 | 2,193 | 1,836 | 0 |
  | PLINK with `--threads 4`: exit status and files | 156 | | | 0 |
  | `plink_fast clump` with `--clump-p2` on the 102 traits in one table, three ways (198 files and 108 expected absences) | 3 | 198 | | 0 |

  The cases, with their commands, are in `docs/results/parts_clump_cases.tsv`, the runs in
  `parts_clump_runs.tsv`, the counts in `parts_clump_summary.tsv`. `--clump-range` and
  `--clump-range-border` were not run in this campaign; they are in the bundled key.
* **Held-out review** (9 December 2026, `validation/heldout/2026-12-09-clumpopt`; manifest
  SHA-256 `6599159889e880a3b8a87f18809460f2363fc8023d1e88bd7755f1e1a1482c66`): an independent
  reviewer on another model made 389 calls before reading the port's tests (a simulated
  panel of 400 people and 6,000 variants, two windows of the 1000 Genomes European panel
  with indels; 300 option sets drawn at random, 77 chosen, 12 of `plink_fast clump`) and
  ran the port once, three ways. 385 calls identical to PLINK, 3 refused as documented, 1 on
  input where PLINK's result is not defined (it matched too). No difference.

## The LD reports (`--r`, `--r2`, `--ld`)

* **The key:** 394 cases named `ldt_*`: 71 matrices (`ldt_m_`: `--r` and `--r2`, `square`,
  `square0`, `triangle`, `spaces`, `bin`, `bin4`, with and without `--keep-allele-order` and
  `--extract`), 176 tables (`ldt_t_`: the modifiers, the four windows, the three kinds of
  list), 77 runs of `--ld` (`ldt_l_`) and 70 command-line and other errors (`ldt_e_`). 994
  expected files: 183 `.ld`, 23 `.ld.bin`, 393 logs, 394 statuses, one standard error. PLINK
  ends 264 of them with status 0, 117 with 5, 6 with 3, 3 with 2, 2 with 12, one with 10 and
  one with 7. On twelve further synthetic filesets (`tests/key/panel/ldt_*`: several
  chromosomes and chromosome 0, missing calls, non-founders, no founder and one, positions
  and centimorgans out of order, unreadable centimorgans, names that occur twice, a negative
  position) and the filesets of the earlier cases. 13 of the cases use `bin4`. Each three
  ways.
* **Random runs against PLINK, made during the port and not stored in the repository:** 9,000
  random command lines on the key's panels (matrices, tables with random modifiers, windows
  and lists, `--ld`), each run by the pinned PLINK and by plink_fast with a random number of
  threads or `--plain`: no difference in a file, a log or a status; a handful were refused by
  plink_fast (the two cases where PLINK's result is not defined, docs/PLINK_NOTES.md). And a
  random panel of 3,000 variants and 701 samples with missing calls: ten matrix and table
  commands and two of `--ld` gave PLINK's bytes with 4 threads and with `--plain`.
* **PLINK at 1, 2 and 4 threads:** all 394 cases run by PLINK with `--threads 2` and
  `--threads 4` and compared with the key (made with one thread): no difference.
* **Not measured:** PLINK's computation in several blocks under low memory (read from the
  source to give the same numbers; PLINK was not forced into small blocks).
* **Platforms:** tests run on Linux x86-64; the three other targets were compile-checked.
* **Public campaign** (9 December 2026, `validation/public/parts_campaign.py ld`): 430 cases on
  the 1000 Genomes European panel, each run by PLINK with one thread and with four and by
  plink_fast on the plain path, with one thread and with four. 96 matrices: windows of 200,
  1,000, 2,000 and 4,000 consecutive variants on chromosomes 1, 6 (from 29 Mb), 15 and 22,
  each as `--r square`, `--r2 square0 spaces`, `--r triangle`, `--r2 square bin`,
  `--r triangle bin4` and `--r2 square --keep-allele-order`. 62 tables of whole chromosomes:
  `--r2` with its defaults and `--r with-freqs --ld-window-r2 0` on each of the 22,
  `--r2 dprime-signed with-freqs --ld-window 100 --ld-window-kb 500 --ld-window-r2 0.5` on
  13 to 22, `--r d in-phase --ld-window 20 --ld-window-r2 0` and
  `--r2 --ld-window-kb 1000 --ld-window 99999 --ld-window-r2 0.8` on 19 to 22. 8 tables with
  `inter-chr` (with and without `dprime with-freqs`) on 3,000 variants of two chromosomes,
  on the whole panel. 40 tables with `--ld-snp` and 4 with `--ld-snp-list` of 100 variants.
  220 runs of `--ld` on two variants up to 50 apart, ten per chromosome, half with
  `hwe-midp`. PLINK wrote 21.3 GB in 210 files (the largest 668 MB) and stopped on none.

  | Compared with PLINK on one thread | Runs | Files | Logs | Differences |
  |---|---:|---:|---:|---:|
  | `--plain`, `--threads 1`, `--threads 4`: exit status, `.ld` or `.ld.bin`, log | 1,290 | 630 | 1,290 | 0 |
  | PLINK with `--threads 4`: exit status and files | 430 | 210 | | 0 |

  A whole chromosome is a fileset that PLINK itself cut from the panel
  (`--chr N --keep-allele-order --make-bed`), given to both programs: plink_fast has no
  `--chr` with PLINK's command line. Every run is in `docs/results/parts_ld_runs.tsv`, every
  command line in `parts_ld_cases.tsv`.
* **Held-out review** (9 December 2026, `validation/heldout/2026-12-09-ldtab`; manifest
  SHA-256 `e546410bae61b3e2345cc89a44451eb3799ae6b68e247f39a2c1fd084ea20cba`): 529 calls
  (simulated filesets with families, missing calls and odd variants, three windows of the
  1000 Genomes European panel; the whole grid of matrices, 194 tables, 146 calls of `--ld`,
  66 errors and refusals), each run three ways. Every file and every exit status was
  PLINK's, but for two calls refused where a result was expected (`--ld-window-cm 0` on a
  chromosome that starts at 0 centimorgans, now named in `AGENTS.md`). In the 116 calls of
  `--ld` that report, the log lacked PLINK's empty lines and nothing else: the program
  writes none of them in any command, which the documents now say. One statement of the
  documents was wrong (`--ld-snp` does not need unique names) and is corrected.

## Pruning (`--indep-pairwise`, `--indep-pairphase`)

* **The key:** 260 cases named `prune_*`, on synthetic filesets under `tests/key/prune`
  (made by `prune_filesets()` of `validation/key/make_inputs.py`): non-founders and missing
  calls, founders only, 2,000 people, one and two founders, one, two and three variants,
  chromosome 0 alone and beside one variant, negative positions, unsorted, split, a `.bed`
  cut short, and the fileset `big` (chromosomes of 640, 300 and 1,150 variants, 84 people
  of whom 80 are founders) for windows of more than 256 variants. They cover the window
  in variants and in kb, the four-parameter form, steps from
  1 to above the window (where PLINK stays within its buffers), thresholds 0, small, near 1,
  `nan`, hexadecimal, 1 and out of range, chromosomes in a file order that is not numerical,
  single-variant chromosomes, monomorphic, all-missing and all-heterozygous variants, copies
  and flipped copies, `--extract`, `--keep-allele-order`, and the errors of the command line.
  The 23 cases `prune_big_*` were added after the first run of the public campaign (below):
  they hold PLINK's overwrite of its genotype totals in `--indep-pairphase`, and nine of
  them give another list without it.
  Status, both lists and log, each three ways; `crates/cli/tests/prune.rs` adds the refusals
  and runs the pruning cases again with the counts made without the population-count
  instruction (`PLINK_FAST_PLAIN_COUNTS=1`).
* **Random runs against PLINK, made during the port and not stored in the repository:** 5,040
  runs on random filesets (3 to 1,100 people, 1 to 4 chromosomes, missing calls,
  non-founders, both flags, windows in variants and kb), on the plain path, one thread and
  four: no difference in status, lists or the pruning lines of the log.
* **PLINK at 1, 2 and 4 threads:** 4 filesets and 5 settings, 40 comparisons with the run on
  one thread: no difference.
* **Tested, not proved:** PLINK's choice among several solutions of the EM estimate
  (docs/PLINK_NOTES.md, "Pruning") agrees with the program's on every table searched and
  every run made.
* **Platforms:** tests run on Linux x86-64; the three other targets were compile-checked.
* **Public campaign** (9 December 2026, `validation/public/parts_campaign.py prune`): it
  passed on its second run. Six settings on each of the 22 chromosomes of the 1000 Genomes
  European panel (filesets cut from it by PLINK with `--chr N --keep-allele-order
  --make-bed`) and on the whole panel, 138 cases, each run by PLINK with one thread and with
  four and by plink_fast three ways.

  | Setting | Cases | Identical three ways | Differ |
  |---|---:|---:|---:|
  | `--indep-pairwise 50 5 0.2` | 23 | 23 | 0 |
  | `--indep-pairwise 500kb 1 0.2` | 23 | 23 | 0 |
  | `--indep-pairwise 1000 100 0.1` | 23 | 23 | 0 |
  | `--indep-pairphase 50 5 0.2` | 23 | 23 | 0 |
  | `--indep-pairwise 100kb 1 0.8 --extract` (the 512,329 variant names of the table) | 23 | 23 | 0 |
  | `--indep-pairphase 200 kb 1 0.5` | 23 | 23 | 0 |

  In all 138 cases the exit status, both lists and the log are PLINK's on the plain path,
  on one thread and on four (828 files, 414 logs). PLINK on four threads wrote the lists of
  PLINK on one in all 138. Every run is in `docs/results/parts_prune_runs.tsv`, every
  command line in `parts_prune_cases.tsv`.

  **The first run, on the same day, did not pass.** With `--indep-pairphase 200 kb 1 0.5`
  the lists of the program as it then was were not PLINK's in 13 of the 23 cases: on
  chromosomes 1, 3, 5, 6, 9, 10, 12, 15, 16, 17, 18 and 21 and on the whole panel. Between
  0 and 9 names were only in PLINK's `.prune.in` and between 1 and 17 only in plink_fast's,
  of 19,024 to 97,717 kept on a chromosome (on the whole panel 2 and 3 of 1,204,340):
  `docs/results/parts_prune_first_run_difference_counts.tsv`, with the commands in
  `docs/results/parts_prune_first_run_differences.txt`. The plain path, one thread and four
  threads wrote the same lists, and the five other settings agreed in all their 115 cases.
  Trials by hand on chromosome 21 (not stored as a script) gave the smallest command found:
  the first 331 variants of the chromosome as an `--extract` list, `--indep-pairphase 318 1
  0.5`, where PLINK keeps 203 variants and the program kept 204. On the first 3,000
  variants with `500 1 0.2` PLINK keeps 82 and the program kept 507. `--indep-pairwise`
  with the same windows gave PLINK's lists.

  **The cause is an error of PLINK**, not of the port: with more than 256 variants in a
  window, `--indep-pairphase` clears bits past the end of an array of flags and so
  overwrites the genotype totals of the first variants of the window, and pairs are pruned
  by tables made from those totals (`docs/PLINK_NOTES.md`, "Pruning"). The program before
  the fix was the same walk without the overwrite, so the two stored files of the first run
  now say how far PLINK's lists are from the lists of that walk. The program now reproduces
  the overwrite bit for bit, and the campaign was run again with it (the table above). The
  error also explains what the first run showed of PLINK alone: its lists for a chromosome
  were not the same when it pruned the chromosome as a fileset of its own and when it
  pruned the whole panel (on the twelve chromosomes above, 32 variants that PLINK keeps in
  the run of one chromosome are not kept in its run of the panel). With a kb window the
  window size PLINK uses is the largest of any chromosome of the fileset, and which totals
  are overwritten depends on it.

  The bundled key and the held-out set had no window above 256 variants, which is why both
  passed before the fix; the key now has the `prune_big_*` cases. A random sweep made during
  the fix and not stored: 70 random settings of `--indep-pairphase` with windows of 200 to
  1,300 variants or kb on the fileset `big`, with and without `--extract` and
  `--keep-allele-order`, each on the plain path, on one thread and on three: 210 runs, none
  differs from PLINK.
* **Held-out review** (9 December 2026, `validation/heldout/2026-12-09-prune`; manifest
  SHA-256 `9575c9c97d0dcad61376e41d6bf28f6dda81b02ad978d4713884c24dcddad6ca`): 301 calls
  (four simulated cohorts, a hand-made fileset of special variants, six cuts of the 1000
  Genomes European panel), each run four ways. 284 identical to PLINK, 15 refused as
  documented, 2 refused where the documents did not say so, no result that differs. Of
  the two, `--extract A B` now gives PLINK's own error (four cases of the key), and a
  sample-major `.bed` file is now named among what is refused.

## The LD matrix of plink2 as a command (`--r-unphased`, `ld`)

* **The pinned plink2:** 2.0.0-b.1.4, the bioconda package named in
  `container/original/plink2_original.def`, with its checksums. Before the key was made, it
  wrote the matrices of the crate's own key (`crates/plink2/tests/fixtures`) again, byte for
  byte (three panels, both `--maf` values).
* **The key:** `tests/key2`, 316 runs of plink2: 278 lines of `cases.tsv` and 38 of
  `cases_regions.tsv` (the regions of the tables as single runs), made by
  `validation/plink2/make_cmd_inputs.py` (the synthetic filesets and lists) and
  `make_cmd_key.sh` (plink2 on every line: its exit status, its files but the log, its
  standard error where it stops). Of 279 direct comparisons, plink2 writes a matrix in
  165 and stops in 114. The other 37 are explicit refusals (plink2 succeeds in 22 and
  stops in 15). For these, the test requires status 2, a message and no matrix.
  They cover whole panels and windows;
  `--maf` absent, 0, 0.01, at and around a variant's frequency, above 0.5; variants without
  a call and monomorphic variants; windows with no variant and with one; several chromosomes
  in one matrix; non-founders; 1, 2, 3, 63, 64, 65, 67, 130 and 1,100 samples; variants with
  1,023 to 1,100 missing calls of 1,100; duplicate names and positions; coordinates 0 and
  2,147,483,646; chromosome names with `chr`; filesets that are not sorted; damaged filesets
  and files with odd lines; and every stop of the command line that was found.
* **The tests:** `crates/cli/tests/key2.rs` runs every case on the plain path, on one thread
  and on four (948 runs): plink2's exit status and every byte of the matrix and of the
  `.vars` file. `many_regions_are_single_runs` runs `plink_fast ld` seven ways in each of the
  three modes and compares every region with plink2's single run for it, also from one
  fileset per chromosome.
* **Larger panels, run during the port and not stored in the repository** (made with
  `plink2 --dummy`: 503 to 11,863 samples, 1,200 to 8,000 variants, up to 30 % missing
  calls): the whole matrix with `--maf` absent, 0.01 and 0.2 on one thread and on four (24
  runs), `bin` and the plain path (10 runs), and 60 random windows through `ld` on one
  thread, on four and plain, each against a run of plink2: every byte the same.
* **Against `susie_fast ld`:** the same bytes as its `.ld.f32` for a window of a panel of
  2,504 samples and for a region of the key (run during the port, not stored).
* **plink2 at 1, 2 and 4 threads:** the key made with `THREADS=2` and `THREADS=4` is the key
  made with one: the same files and statuses.
* **Not compared:** the log and the wording of messages (the program's own). **Not sure of:**
  the three points at the end of docs/PLINK_NOTES.md.
* **Platforms:** tests run on Linux x86-64; the three other targets were compile-checked.
* **Public campaign** (9 December 2026, `validation/public/parts_campaign.py plink2`): 369
  single runs on the whole 1000 Genomes European panel, each by plink2 with one thread and
  with four and by plink_fast three ways, and `plink_fast ld` three ways.
  * 69 windows: 500, 1,000, 2,000, 4,000 and 8,000 consecutive variants from the first
    variant of chromosomes 1, 6 (from 29 Mb), 15 and 22, and 16,000 on chromosome 6, given as
    `--chr`, `--from-bp`, `--to-bp`, with `--maf 0.01 --r-unphased square bin4 ref-based`;
    up to 4,000 also with `bin` (doubles), with `--maf 0.05 ... triangle bin4` and without
    `--maf` as `square0 bin4`.
  * 300 regions drawn with a fixed seed (chromosomes in proportion to their variants, start
    anywhere on the chromosome, 100 kb, 250 kb, 500 kb or 1 Mb long; 0 to 7,181 variants,
    median 1,112), each as a single run with `--maf 0.01`, and all of them through
    `plink_fast ld --regions ... --maf 0.01`.

  | Compared with plink2 on one thread | Runs | Files | Differences |
  |---|---:|---:|---:|
  | single runs, `--plain`, `--threads 1`, `--threads 4`: exit status, matrix, `.vars` | 1,107 | 2,160 | 0 |
  | `plink_fast ld` on the 300 regions, three ways: each region's status, matrix and `.vars` against plink2's single run | 3 | 1,746 | 0 |
  | plink2 with `--threads 4`: exit status and files | 369 | 720 | 0 |

  plink2 stops on 9 of the regions (no variant in the window, status 13); plink_fast stops
  with the same status in the single run and reports it for the region in
  `PREFIX.regions.tsv`. plink2 wrote 7.8 GB (the largest matrix, of 16,000 variants, 1.02
  GB). Every run is in `docs/results/parts_plink2_runs.tsv`, every command line in
  `parts_plink2_cases.tsv`.
* **Held-out review** (9 December 2026, `validation/heldout/2026-12-09-plink2cmd`; manifest
  SHA-256 `39fde09de5d3bf2fe31a76decb9b2313148ca70a22ebaf12289a776c9fb7b13b`): 293 calls
  (273 single runs, 20 runs of `ld` over 126 regions; simulated cohorts, `plink2 --dummy`,
  windows of the 1000 Genomes European panel, the whole panel, a region of 4,400
  variants), each run four ways. 253 single runs and 124 regions identical to plink2, 16
  and 2 refused as documented, no number that differs. Two calls with a valid mode of
  `--maf` were answered with plink2's message for an invalid one: now refused as not
  ported (four cases of the key). Two calls with `--chr` outside the autosomes are refused
  where plink2 gives status 7: kept, and named in `AGENTS.md`. The reviewer made the key
  of `tests/key2` again with plink2: identical.

## What is not validated

* **That PLINK's result is the method's.** What is validated is identity with PLINK. For
  `--indep-pairphase` with more than 256 variants in a window the validated result is
  PLINK's own, which is not the method's: PLINK overwrites its genotype totals there
  ("Pruning" above; `docs/PLINK_NOTES.md`). `--indep-pairwise` does not have the error.
* **Public campaigns on macOS, Windows or Linux arm64.** The campaigns ran on Linux x86-64.
* **`--clump-range`, the `gz` modifier, `--indep`** and the rest of "Not here" in
  `AGENTS.md`: refused, so nothing to compare.

* **The lines of PLINK's log that plink_fast does not write** (see the top of this page),
  and PLINK's empty lines, which the key drops and the program does not write.

* **Larger LD matrices** than 4,000 variants (PLINK 1.9) and 16,000 (plink2).
* **The other 4,056 traits of the table** against PLINK (about four CPU hours of PLINK;
  `--every 1` runs them).
* **Other panels**: more people, missing genotypes at scale, other chromosomes' layouts than
  this panel has.
* **`fast_plink2`** (plink2's `--r-unphased` and `--maf`) is validated through its own key,
  through the key of the command (`tests/key2`), through the public campaign of the command
  above and through susie_fast's campaign.
* **macOS, Windows and Linux arm64** run the bundled key before a release, not the campaign.
  0.2.1 alone was released without that run; the program's `selftest` and `clump` paths of
  0.2.1 are first run there at the next release.

## Simulated cohorts (an additional check)

Identity with the originals rests on the keys and the public campaigns above. The scaling
runs of `docs/BENCHMARKS.md` are on simulated cohorts (`validation/synthetic/scaling.py`:
seven cohorts of 500 to 30,000 samples and 20,000 to 500,000 variants, one of them with 2 %
of the genotypes missing), and every run there is compared as well: six commands (`--clump`
with the three thresholds, `--clump` with two files and `--clump-p2 --clump-verbose`,
`--extract ... --r square --keep-allele-order`, `--r2 dprime with-freqs` as a table,
`--indep-pairwise 50 5 0.2`, and plink2's matrix of 4,000 variants), each run twice by the
original and by plink_fast with one thread and with four. Of the 168 runs of plink_fast, 0
differ from the original's first run on one thread in the exit status, in a file (224
compared) or, for PLINK 1.9, in the log. The runs are in `docs/results/scaling_runs.tsv`.
