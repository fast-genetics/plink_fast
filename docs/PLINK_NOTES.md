# Notes on PLINK 1.9

What a result of plink_fast rests on, what PLINK 1.9 v1.90b7.2 does that a user may not
expect, and its errors. plink_fast has one mode: it does what PLINK does, in every case
below. Each statement here is a run of the bundled key (`tests/key`), named in brackets.

## Errors of PLINK that are fixed here

None. No error of PLINK's `--clump` or `--r square` was found that the program corrects, so
there is no second mode and no `--exact`: the one mode is PLINK's result. Two things that
mr_fast changes in its own default mode (below, "p-values stored as 0" and "a trait with one
row") are choices made in mr_fast and are not made here.

## p-values stored as 0

A very large study has p-values below the smallest double (4.9e-324). A table stores them as
`0`, or as text such as `1e-400` that every parser reads as 0. No command of plink_fast
other than `--clump` and `clump` reads a p-value, so this is the whole list of what a value
of 0 does:

* **`--clump`, and `clump` for every trait.** PLINK reads `0`, `0.0`, `1e-400` and `2e-324`
  as 0 and keeps the variant: it is below every `--clump-p1`. `4.9e-324` and `1e-320`
  (subnormal numbers) keep their value [`clump_zero_p`].
* **The order of the index variants.** PLINK takes index variants from the smallest p-value
  up. Variants with p = 0 are tied, and PLINK takes tied variants in the order of the panel
  (chromosome, then position), not in the order of the file and not by the strength of the
  association, which the file no longer holds [`clump_zero_p`, `clump_zero_p_wide`,
  `clump_ties`]. Where several such variants are in LD, the index variant of the clump is
  therefore the first in the panel, which need not be the strongest. This is PLINK's result
  and plink_fast reproduces it; it is not corrected here.
* **What a user can do.** Nothing within PLINK's file format: the information is lost when
  the p-value is written. mr_fast's `clump` has a default-mode change for it (it orders such
  variants by beta and standard error, or by the text of the p-value); use that when the
  order among them matters.
* **The `P` column of `.clumped`** prints such a value as `0`.
* **`--r square`** reads no p-value.

A p-value above 1 stops PLINK with an error that names the line; `NA`, `nan` and `1e-400`
on the lines before it do not [`clump_odd_p`]. That file's later lines (a negative value,
text, `inf`) are not reached, so the key says nothing about them.

## What PLINK does that is odd but intended, and reproduced

* **A trait with one row** is clumped like any other [`clump_one`]. When no variant of the
  file is in the panel, PLINK writes no file, warns "No significant --clump results.
  Skipping." and ends with status 0 [`clump_none_in_panel`]; so does a file with a header
  and no rows [`clump_header_only`], while an empty file stops it [`clump_empty`]. (`ieugwasr::ld_clump()` never calls PLINK for a single row and
  returns it as it is; that is ieugwasr's rule, and mr_fast holds it.)
* **A variant named twice in the file** is one top variant, without a warning: 55 lines
  with 15 repeats give 40 top variants [`clump_duplicates`].
* **Variants missing from the panel** are left out, each named in a warning
  [`clump_not_in_panel`].
* **A line with fewer fields than the header** is skipped [`clump_short_line`].
* **The header decides the columns**: `SNP` and `P` are found by name among any number of
  columns, separated by spaces or tabs; a file without one of them, or with two `P`
  columns, stops PLINK [`clump_more_columns`, `clump_tabs`, `clump_no_p`, `clump_no_snp`,
  `clump_two_p`].
* **`--clump-r2 1`, `--clump-kb 0`, `--clump-p1 0`** are refused, with exit status 5
  [`clump_bad_r2`, `clump_bad_kb`, `clump_bad_p1`].
* **`--r square` without `--keep-allele-order`** makes PLINK count, for each variant, its
  rarer allele, so the sign of a correlation depends on the allele frequencies in the panel.
  That is not ported: plink_fast asks for `--keep-allele-order`, with which the sign follows
  the alleles of the `.bim` file.
* **`--extract` with names that are not in the panel**, twice in the file, or in another
  order: the matrix is of the variants found, once each, in the panel's order
  [`ld_some_absent`, `ld_duplicated`, `ld_shuffled`].
* **A matrix of one variant** is written; with none, or an empty list, PLINK stops with
  status 12 [`ld_one`, `ld_none`, `ld_empty`].

* **A byte outside ASCII ends a name in a list for `--extract`, and nowhere else.** PLINK
  reads that list token by token and ends a token at a `char` that is not above the space;
  `char` is signed, so every byte of 0x80 or above ends it too. A list saved with a UTF-8
  byte order mark works by accident (the mark is a token of its own that names nothing), and
  a name with an accented letter is two tokens and is never found. The readers of the `.bim`
  file, the `.fam` file and the table for `--clump` compare unsigned bytes: there such a byte
  is part of a name, and a byte order mark before the header `SNP` makes PLINK stop ("No
  variant ID field") [`ld_bom`, `ld_high_byte`, `ld_high_byte_panel`, `clump_bom`,
  `clump_high_byte`, `clump_high_byte_panel`]. Up to 0.2.1 plink_fast ended a name in the
  list at the bytes up to the space only; the held-out review found it (docs/VALIDATION.md).
* **Line ends**: a table for `--clump` with the line ends of Windows is read as any other; one
  with carriage returns alone is one long line to PLINK [`clump_crlf`, `clump_cr_only`].
* **A p-value that is not a number** is read as far as it is one: `1e-5x` is 1e-5, `1,5e-6`
  is 1; `-0` and `nan` are taken, `inf` is "above 1" [`clump_p_junk`, `clump_odd_p`].
* **The command line.** PLINK first looks for a flag given twice (status 5, before it opens
  its log), then reads `--out`, opens the log, and reads the flags in alphabetical order,
  each with its own message for a missing or surplus value (status 5). A flag may start
  with one dash. `--clump-r2 -0.1`, `--clump-kb inf` and `--clump-p1 nan` are taken;
  `--clump-r2 1`, `--clump-kb 0`, `--clump-p1 0` are not. A directory in the place of a file
  opens and cannot be read (status 7). With a fileset and nothing to do PLINK ends with
  status 10 [the `usage_` cases, `clump_r2_negative`, `clump_kb_inf`, `clump_p1_nan`,
  `clump_directory`, `ld_directory`].
* **The first bytes of the `.bed` file decide which size it must have.** PLINK reads five
  layouts: the one of today (`6c 1b 01`), the sample-major one (`6c 1b 00`), two of version
  0.99 with one byte in front (`01`, `00`), and one without any. A file whose size does not
  fit its layout stops PLINK with "Invalid .bed file size"; a file that fits none with
  "Invalid header bytes in .bed file" (status 3). plink_fast reads the first layout, stops
  as PLINK does where PLINK stops, and says "not ported" for a file in one of the four old
  layouts that PLINK would read [`clump_bad_magic`, `ld_bad_magic`].
* **Names that occur twice in the `.bim` file** stop `--clump` (status 3, "Duplicate ID"),
  whichever variants the table names, and do not stop `--r square` [`clump_dup_ids`,
  `ld_dup_ids`].
* **Sexes, phenotypes and parents in the `.fam` file** change two things only: the counts in
  the log, and who is a founder (LD is computed on founders: people whose two parents are
  both `0`) [`clump_pheno`, `ld_pheno`, `clump_case_control`, `ld_case_control`]. PLINK's
  lines on the phenotypes themselves are not written by plink_fast.

## What a result rests on

* The fileset as PLINK loads it (`fast_plink`): the allele PLINK counts, founders only, the
  order of the `.bim` file.
* The correlation of two variants in PLINK's integer counts and its one division, and for
  clumping PLINK's haplotype frequencies by the cubic of `em_phase_hethet`.
* Numbers written as PLINK's `dtoa_g` writes them.
* `exp`, `log` and `pow` from fast_core's `fast_libm` (glibc's), so every platform gives the
  same bytes.
* The log: the lines after the list of options, without those that name the machine, the
  clock or a pass over all genotypes (`validation/key/make_key.sh` lists them).
