# Validation

A result is right when it is PLINK's, byte for byte: the exit status, the `.clumped` or `.ld`
file, and the lines of the log that do not name the machine or the clock. No comparison has
a tolerance.

## The bundled answer key

`tests/key`, made by PLINK 1.9 v1.90b7.2 itself (`validation/key/make_key.sh`) on a synthetic
panel of 900 variants and 120 people: 43 runs, 33 of `--clump` and 10 of
`--extract ... --r square --keep-allele-order`, with ordinary inputs and with the ones PLINK
has rules of its own for (ties, duplicates, p-values of 0 and below the smallest double, variants not in the panel, lines that are short,
blank or tab-separated, missing columns, a missing file, options out of range, an empty
list). 13 of them are runs PLINK stops on. `cargo test --release` runs every one on the plain
path, on one thread and on four (129 runs), and `plink_fast clump` against the single runs.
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

## What is not validated

* **A held-out review.** The port-tool skill asks for a set of calls made and run by another
  agent that has not seen the key. It has not been made.
* **PLINK against itself.** PLINK was not run twice, or with other thread counts, to show
  that its own output is stable; one thread was used throughout.

* **Larger LD matrices** than 4,000 variants, and matrices of variants on several
  chromosomes at once.
* **The other 4,056 traits of the table** against PLINK (about four CPU hours of PLINK;
  `--every 1` runs them).
* **Other panels**: more people, missing genotypes at scale, other chromosomes' layouts than
  this panel has.
* **`fast_plink2`** (plink2's `--r-unphased` and `--maf`) has no command here; it is
  validated through its own key and through susie_fast's campaign.
* **macOS, Windows and Linux arm64** run the bundled key before a release, not the campaign.
  0.2.1 alone was released without that run; the program's `selftest` and `clump` paths of
  0.2.1 are first run there at the next release.
