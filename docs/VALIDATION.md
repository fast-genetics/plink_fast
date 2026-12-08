# Validation

A result is right when it is PLINK's, byte for byte: the exit status, the `.clumped` or `.ld`
file, and the log. The log that is compared is PLINK's from the line after its list of
options on, without the lines that depend on the machine or the clock (host, directory,
times, seed, memory, threads) and without the lines of steps plink_fast does not make: the
`.nosex` file, the pass over all genotypes for allele frequencies and the genotyping rate,
and the reading of phenotypes. `keep` in `validation/key/make_key.sh` is that filter, and
plink_fast writes exactly what it leaves. No comparison has a tolerance.

## The bundled answer key

`tests/key`, made by PLINK 1.9 v1.90b7.2 itself (`validation/key/make_key.sh`) on a synthetic
panel of 900 variants and 120 people: 86 runs, 47 of `--clump`, 18 of
`--extract ... --r square --keep-allele-order` and 21 of command lines PLINK refuses or has
nothing to do for, with ordinary inputs and with the ones PLINK
has rules of its own for (ties, duplicates, p-values of 0 and below the smallest double, variants not in the panel, lines that are short,
blank or tab-separated, missing columns, a missing file, options out of range, an empty
list). 43 of them were added after the held-out review below: bytes outside ASCII in a list,
a table and a `.bim` file, line ends of Windows and of old Macs, p-values that are not
numbers, option values at the edge of what PLINK takes, filesets with sexes, phenotypes and
non-founders, with names that occur twice, and with a `.bed` file that does not start with
PLINK's bytes, a directory in the place of a file, and bad command lines. 38 of the 86 are
runs PLINK stops on or has nothing to do in. `cargo test --release` runs every one on the plain
path, on one thread and on four (258 runs), and `plink_fast clump` against the single runs.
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

## What is not validated

* **PLINK against itself**, beyond 17 calls of the held-out set run twice (the same files).
  PLINK was not run with other thread counts; one thread was used throughout.
* **The lines of PLINK's log that plink_fast does not write** (see the top of this page).

* **Larger LD matrices** than 4,000 variants.
* **The other 4,056 traits of the table** against PLINK (about four CPU hours of PLINK;
  `--every 1` runs them).
* **Other panels**: more people, missing genotypes at scale, other chromosomes' layouts than
  this panel has.
* **`fast_plink2`** (plink2's `--r-unphased` and `--maf`) has no command here; it is
  validated through its own key and through susie_fast's campaign.
* **macOS, Windows and Linux arm64** run the bundled key before a release, not the campaign.
  0.2.1 alone was released without that run; the program's `selftest` and `clump` paths of
  0.2.1 are first run there at the next release.
