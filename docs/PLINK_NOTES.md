# Notes on PLINK 1.9 and plink2

What a result of plink_fast rests on, what PLINK 1.9 v1.90b7.2 and plink2 2.0.0-b.1.4 do that
a user may not expect, and their errors. plink_fast has one mode: it does what the original
does, in every case below but the few where the original's own result is not defined, which
are refused and marked "not reproduced". A statement here is a run of the bundled key
(`tests/key`; for plink2 `tests/key2`), named in brackets, or a line of PLINK's source, named
by file and number (plink-ng at v1.90b7.2, directory `1.9`).

## Errors of PLINK that are fixed here

None. No error of PLINK is corrected by the program, so there is no second mode and no
`--exact`: the one mode is PLINK's result. Two things that mr_fast changes in its own default
mode (below, "p-values stored as 0" and "a trait with one row") are choices made in mr_fast
and are not made here.

Errors were found in the parts added after 0.3.0, and none is corrected. Where PLINK reads
or writes outside its arrays, its result depends on what its memory holds, and the program
stops with a `plink_fast:` message (status 2) instead: a pruning step above the window
("Pruning"), a centimorgan window that walks backwards, and one form of a `--ld-snps` range
("The LD reports"). One error is reproduced as it was observed (the byte PLINK prints for an
absent annotation column, "The options of `--clump`"), and one has not shown in any result
(the likelihood comparison of `em_phase_hethet`, "Pruning").

## What is reported to PLINK's maintainers

Checked on 14 December 2026: PLINK 1.9 has left beta. plink-ng's head is `8407d13`
(10 December 2026), and v1.9.0, v1.9.1 and v1.9.2 were released after v1.90b7.2, the version
pinned here (v1.9.2 on 8 December 2026). The two pruning errors below are unchanged in v1.9.2
and on the head (`plink_ld.c` 10801 and 1283 to 1300 there). The 319 issues of plink-ng were
read by title, and the candidates opened; none names them.

| Error | Mark |
|---|---|
| `--indep-pairphase` with more than 256 variants in a window ("Pruning") | reported: [chrchang/plink-ng#864](https://github.com/chrchang/plink-ng/issues/864) (15 December 2026) |
| A pruning step above the window ("Pruning") | reported: [chrchang/plink-ng#865](https://github.com/chrchang/plink-ng/issues/865) (15 December 2026) |
| `em_phase_hethet` keeps the wrong likelihood ("Pruning") | fixed upstream in 1.9.0 |
| The kb window in 32 bits ("Pruning") | not reported: only a window of more than 4.29 billion bases, longer than any chromosome |
| A window of 0 centimorgans ("The LD reports") | not reported: PLINK stops or finishes, and no run showed a wrong number written; a window of 0 centimorgans is an edge setting (decided by the maintainer, 15 December 2026) |
| The duplicate check of a `--ld-snps` range ("The LD reports") | not reported: an error message where none is due, or a stop; nothing wrong is written |
| The byte PLINK prints for an absent annotation column ("The options of `--clump`") | not reported: one byte of padding, and no run showed it otherwise than as a blank |
| p-values stored as 0 taken in panel order ("p-values stored as 0") | not reported: the order the file no longer holds |

plink2 2.0.0-b.1.4: no error was found in the part ported here.

The rule is in the port-tool skill (`references/UPSTREAM_REPORT.md`). A maintainer of
fast-genetics approves each report, and all the reports of this tool are filed at the same time;
a filed report changes its mark to `reported: <link>`. Both reports were filed on 15 December 2026,
on the issues page of plink-ng: PLINK 1.9 still receives fixes there (v1.9.2, 8 December 2026),
and the page takes reports that come with the cause in the source and a fix, as these do.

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
* **The options of `--clump`** change nothing in this: a p-value of 0 is below every
  threshold, `--clump-p2` included, and index candidates with p 0 are taken in the order of
  the panel [`co_zero_p_two`, `co_zero_p_p2`].
* **The LD reports, pruning and the plink2 command** read no p-value.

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
  With `--keep-allele-order` the sign follows the alleles of the `.bim` file. Up to 0.3.0
  plink_fast asked for the flag; both are ported now (below, "The LD reports").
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

## The options of `--clump`

Lines are of `plink_ld.c` of PLINK 1.9 v1.90b7.2 unless `plink.c` is named; the cases are the
`co_*` cases of the key.

### Several files

* **The files are read from the last to the first** (12980), and every kept line is put at
  the head of the list of its variant: the list holds the lines of file 1 first, and within
  one file the last line first. A file that cannot be opened is therefore named by the last
  one that is missing [`co_missing_both`].
* **A variant on several lines** (of one file or of several) is not merged: each kept line is
  one entry. As an index variant its other lines are counted in TOTAL and the S columns; when
  it joins another clump, each of its lines below `--clump-p2` is listed in SP2 as `name(n)`,
  n the number of the file, so one name can stand in SP2 several times [`co_dup_low`,
  `co_dup_second_file`].
* **The F column** is the file of the entry that made the variant an index variant. **The
  index p-value** is the smallest of its lines; with `--clump-index-first` it is the p-value
  at the head of its list, and only lines of the first file make a variant an index candidate
  (12976, 13204) [`co_first_two`, `co_first_three`].
* **NSIG** is counted per variant, not per file.
* **`--clump a.txt, b.txt`** (a comma, then a space): `main` counts two files, but
  `clump_reports` ends the list at the first empty name, so only `a.txt` is read, with the
  flags for several files set: `--clump-replicate` then gives no clump at all, and
  `--clump-index-first` no warning [`co_comma_then_space`, `co_trailing_comma_replicate`,
  `co_trailing_comma_first`]. `--clump ,,` is "Failed to open ." with status 2
  [`co_only_commas`].
* **No deduplication**: a file given twice is read twice and every line counts twice
  [`co_same_twice`].
* **Each file has its own header**, so the files of one run may have different column names
  and orders [`co_three_fields`].

### Allele order in clumping

With `--keep-allele-order`, PLINK uses the alleles as stored when resolving phase.
This can change which variants meet the clumping threshold and who wins a tie for
the best proxy. In `clump_order_keep` it places both variants in a single clump.
In `clump_proxy_keep` the best proxy of x is y with r² 0.667. Without the flag
the corresponding cases give two clumps and z with r² 0.444.

### The thresholds

* **`--clump-p2` must not be below `--clump-p1` and not above 1** ("Invalid --clump-p2
  parameter", status 5; plink.c 5954), so `--clump-p1 1 --clump-p2 0.05` is an error. The
  default of 0.01 is not checked: `--clump-p1 0.05` alone runs [`co_p2_below_p1`,
  `co_p2_below_default_p1`]. `--clump-p2 nan` passes the test; no line is then below the
  threshold and SP2 is always `NONE` [`co_p2_nan`].
* **Which lines are loaded:** those with p not above the largest of 0.05, `--clump-p2` and
  `--clump-p1` (12826 to 12834); with `--clump-best`, every line with p not above 1. Lines
  above it only add to NSIG.
* **A tie with a threshold.** A line is listed in SP2 when its p is strictly below
  `--clump-p2` (13448). A line whose p equals it is counted in TOTAL and its S column, its
  variant is taken out of later clumps, and it is not listed. A line with p equal to
  `--clump-p1` is an index candidate (13133) [`co_thresh_p2_edge`, `co_thresh_p1_edge`].
* **A negative p-value stops the run** ("Negative p-value on line N", status 3); a p-value
  above 1 is skipped without a message on this route [`co_neg_first`, `co_neg_second`,
  `co_big_p_second`].

### The field names

* **A comma is part of a name** in `--clump-snp-field` and `--clump-field`: `--clump-field
  P,PVAL` asks for one column called `P,PVAL`. Names are separated by spaces.
  `--clump-annotate` takes spaces or commas [`co_field_comma`, `co_annotate_space`].
* **The first name has the highest precedence**; in each file the column of the first name
  the header has is used. A header with none: "No variant ID field found" or "No p-value
  field found", status 3 (13070, 13073), the variant column first. The same name twice in a
  header: "Duplicate column header", status 3 (14100). The same name in two of the three
  lists: "Duplicate --clump-snp-field/--clump-field/--clump-annotate field name.", status 5
  (12926), before a file is opened [`co_c_no_snp_field`, `co_c_no_p_field`, `co_field_twice`,
  `co_field_p_as_snp`, `co_annotate_dup_col`].
* **A line with fewer fields than the columns that are read** is skipped without a message
  (13109) [`co_short`].

### The flags

* **`--clump-index-first` with one file** is a warning ("has no effect when there is only one
  --clump file", plink.c 5909). **`--clump-replicate` with one file** is an error (status 5,
  plink.c 6002); with `--clump-best` it "no longer has any effect" and is switched off
  (plink.c 6006) [`co_first_one_file`, `co_replicate_one_file`, `co_usage_replicate_best`].
* **A warning before an error.** `main` reads the flags in alphabetical order and logs as it
  goes, so a run with one file, `--clump-index-first` and a later mistake has the warning in
  its log before the error [`co_first_warns_then_p2`, `co_first_warns_then_replicate`,
  `co_first_warns_then_r2`].
* **`--clump-allow-overlap`**: a variant that joined a clump can join later clumps too; it is
  still never an index variant after it has joined one [`co_overlap`].
* **An option of `--clump` without `--clump`** is "must be used with --clump", status 5
  [`co_usage_p1_alone`, the `*_without_clump` cases].

### `--clump-verbose`, `--clump-best`, `--clump-annotate`

* **`--clump-verbose`: a variant with several lines of one file** is shown once per line, and
  each line shows the same p-value, that of the first of them in its list (the last line of
  the file that names it), not its own [`co_same_twice_first_verbose`, `co_rep_verbose`].
* **The ALLELES column** gives the phase of the two variants (`AG/CT`); alleles of several
  letters widen the columns by the longest allele of the clump, and the two alleles of a
  variant are turned round when the second allele of the fileset is the major one among the
  founders [`co_mix_verbose`].
* **Index candidates that the fileset does not have** are listed at the end of `.clumped`,
  and the log says "N top variant ID(s) missing; see the end of the .clumped file." (14052).
  Standard error gets only the first three warnings and then "N more top variant IDs
  missing; see log file."; the log gets all [`co_absent_verbose`].
* **The list of SP2 never wraps**: one line, however long.
* **`--clump-best` loads every line** with p not above 1, which changes TOTAL and the S
  columns of `.clumped` against a run without it [`co_best`, `co_big_p_best`].
* **`--clump-best` with two files** needs `--clump-index-first` (12953) and then draws the
  proxies from the second file only; with more than two PLINK refuses it (12957). Both are
  status 5, after the fileset is loaded [`co_best_two`, `co_best_two_first`,
  `co_best_three`].
* **The best proxy.** The largest r2 is kept with its sign but compared by its size (13457),
  and RSQ is printed from the signed value. A further line of the index variant itself
  counts as a proxy with r2 1 (13513), so an index variant with two lines is its own best
  proxy, with RSQ `*`. An index variant without a proxy has `NA` after its name.
* **`--clump-annotate` without `--clump-verbose` or `--clump-best`** is an error said inside
  `clump_reports` (12818), so after the fileset is loaded [`co_annotate_plain`].
* **One annotation column that is absent from the file of the entry.** The annotation of the
  entry is then an empty string, and to pad the column PLINK looks at the byte after its
  terminator (13830, 13914: `*(++bufptr2)`), which it never set. That byte was 0 in every
  run made (the entry lies in memory not used before), and PLINK then writes 11 spaces. Reproduced as observed; this is a
  byte PLINK does not set for the purpose, and the least certain point of this part
  [`co_annotate_absent`, `co_annotate_two_files`]. It is not refused, because the byte is
  not outside PLINK's arrays: the entry is 21 bytes (the annotation starts at byte 20) in a
  block of 32 taken from the end of PLINK's workspace, and the byte read is the first of
  the block's padding. It was looked for again on 10 December 2026 with the pinned PLINK:
  the bundled case with `--memory 64`, `200` and `4000`, with `--keep`, `--extract`,
  `--keep-fam`, `--make-founders`, `--maf` and `--geno` before the clumping, and a table of
  3,000 variants on the public panel with `--memory 300` and `--maf 0.05`: 14 runs, 668
  annotated lines, 11 spaces on every one. Only a single absent column can meet it: with
  two columns the annotation holds their separator and is not empty.

### What is refused

`--clump-range` and `--clump-range-border` (PLINK's own command-line errors for them come
first and are PLINK's) [`co_range_border`, `co_range_without_clump`]; a gzip-compressed file,
which PLINK reads through zlib (12981). On the route released before (one file, the three
thresholds alone) a gzip file is not looked for and is read as text, which ends with PLINK's
error for a missing `SNP` column; that is so since before these options and is left for the
maintainer to decide.

## The LD reports: `--r`, `--r2`, `--ld`

Lines are of `plink_ld.c` unless another file is named; the cases are the `ldt_*` cases.

### What is computed

* **Five-column PLINK 1.9 variant files** omit cM. A table with `--ld-window-cm` uses
  zero cM for those variants. The third field is the physical coordinate
  [`ldt_t_cm_five`, `ldt_t_cm_five_extra`].
* **Without `--keep-allele-order`** PLINK makes A1 the rarer allele before any LD report
  (`calc_marker_reverse_bin`, called from plink.c near 1705). The frequency is that of
  `calc_freqs_and_hwe` over the founders with a call; a variant is turned when the frequency
  of the `.bim` file's second allele is below 0.5. At exactly 0.5 nothing is turned, and a
  variant without a call among the founders has frequency 0.5. A turned variant changes the
  sign of r, the alleles of `in-phase`, the haplotypes of `--ld` and the frequency
  `with-freqs` prints. `--r2` without `d` or `dprime` does not depend on it [`ldt_m_r_sq`
  against `ldt_m_r_sq_kao_noextract`, `ldt_t_freqs_kao`, `ldt_l_kao`].
* **Table mode has two estimates** (`ld_report`, 6226). Without `d`, `dprime`,
  `dprime-signed` (`ld_report_regular`, 5680) the R or R2 is the number of the matrix: the
  correlation of the allele counts over the founders with a call at both variants, from five
  integer sums (`ld_block_thread`), with no phasing; `in-phase` takes only its sign. With one
  of the three (`ld_report_dprime`, 5246; `ld_dprime_thread`, 5079) r, r2 and D come from the
  haplotype frequencies that maximise the likelihood (the cubic of `em_phase_hethet`), the
  estimate `--clump` uses. So `--r2` and `--r2 dprime` print two different R2 for one pair
  [`ldt_t_r2_w0` against `ldt_t_dprime_w0`].
* **`--ld A B` is a third** (`twolocus`, 7896): it solves the same cubic but reports every
  root in range as "Solution #k" (with the HWE exact test p-values of both variants when
  there are several; `hwe-midp` changes only these) and does not choose one by likelihood.
  It runs before the other LD reports and can stand in one run with them
  [`ldt_l_with_r2`, `ldt_l_midp_het`].
* **`bin4` is not the double rounded to float**: PLINK computes the correlation in float
  arithmetic from the integer sums (`ld_block_thread`, 1994) [the `*_bin4*` cases].
* **`--ld-window-r2` applies to `--r` too**, as `|r| >= sqrt(X)`, and its default is 0.2:
  a `--r` table hides every pair with |r| below 0.447. A NaN is never written
  [`ldt_t_r`, `ldt_t_r_w0`].
* **`--ld-window-kb X`** is `(int)(X * 1000 * (1 + 2^-44))` base pairs, and above 2147483.646
  it is 2147483646 [`ldt_t_kb_2147483_646`, `ldt_t_kb_2147483_7`]. `--ld-window N`: the
  second variant is among the next N - 1 kept variants; both windows hold at once.
* **`--ld-snp`, `--ld-snps`, `--ld-snp-list`**: a row pairs a listed variant with the
  variants on both sides of it within the windows, itself included [`ldt_t_snp`].
* **Founders only.** With fewer than two founders a report is skipped with a warning and
  status 0; `--ld` without founders likewise [`ldt_m_1f`, `ldt_t_0f`, `ldt_l_0f`].

### Oddities

* **One kept variant, table without a list**: PLINK logs `--r2 to PREFIX.ld ... done.` and
  writes no file; it leaves before the file is opened (`ld_report_regular`) [`ldt_t_one`].
* **`--ld-window-r2 0.2` cannot be told from the default.** The checks compare the value
  with 0.2 (plink.c 13160 to 13205), so `--ld-window-r2 0.2 --r square` runs and
  `--ld-window-r2 0.2` alone ends with "No output requested", while 0.3 is an error [among
  the `ldt_e_*` cases].
* **`--ld-window-cm` is never checked against the mode.** With a matrix, `inter-chr` or
  without `--r`/`--r2` it is accepted and ignored. But it makes `load_bim` read the
  centimorgan column when a table is asked for, so a `.bim` file with an unreadable
  centimorgan stops with "Invalid centimorgan position on line N" (status 3) only with this
  flag [`ldt_t_cmbad`, `ldt_t_cmbad_nocm`, `ldt_m_cmbad_cm`].
* **Centimorgans out of order** stop the table ("requires nondecreasing CM values"), but the
  test skips a position written as the token `0` (plink_data.c 905 to 1000), which is stored
  as 0 all the same. The window search is a binary search that assumes an ascending column;
  on such a file PLINK returns what the search finds, and so does the program, which follows
  the search step by step [`ldt_t_cm0`, `ldt_t_cmuns`].
* **A window of 0 centimorgans can leave PLINK's arrays.** With `--ld-window-cm 0` on a
  `.bim` file whose centimorgans are all 0 (and similar), `window_forward` (plink_common.c
  5528 to 5610) searches with `max_cm * (1 + eps)` and the walk back can land before the
  variant it started from. PLINK then stops with "File read failure." or finishes, depending
  on the run. Not reproduced: the program stops with `plink_fast: not ported: --r/--r2 with
  windows that PLINK's own loop does not define on this fileset`, status 2.
* **Modifiers must follow `--r`/`--r2` directly**: PLINK gives every token after a flag to
  that flag, so `--r2 --ld-window-r2 0 dprime` is "--ld-window-r2 only accepts 1 parameter".
* **The duplicate check of a `--ld-snps` range** compares the END of a range with earlier
  names over the length of the START name plus one byte (`parse_name_ranges`, plink.c 258 to
  300): an end name that is longer than its start and shares those bytes with an earlier
  name is called a duplicate when it is not. Reproduced. When the end is shorter than its
  start and equals an earlier name, PLINK compares bytes behind the end of the name, which
  are whatever its memory holds: refused with a `plink_fast:` message.
* **`--ld-snps a-b` with b before a** is an error, as is a name that is not found
  [`ldt_t_snps_reversed`, `ldt_t_snps_absent`]. **`--ld-snp-list`** skips absent names
  without a word; none valid, or a name twice in the file, is an error (status 5)
  [`ldt_t_list_some_absent`, `ldt_t_list_none`, `ldt_t_list_twice`].
* **`--ld-snps` and `--ld-snp-list` need unique names among the kept variants**: PLINK sorts
  the names to look them up and stops with "Duplicate ID" (status 3) when two share a name,
  even if the name is not asked for. `--ld-snp`, the plain table and the matrix take such a
  panel
  [`ldt_t_snp_dup_panel`, `ldt_t_list_dup_panel`, `ldt_t_dup`, `ldt_m_dup`].
* **`--ld` with a name carried by two variants.** `twolocus` makes one pass and takes each
  name at its first hit. `--ld X X` is "variant name not found" unless two variants are
  named X, and then it compares those two [`ldt_l_dup`, `ldt_l_dup2`].
* **A variant at a negative position** is not loaded and shifts nothing in the reports, but
  its line still counts for the centimorgan array. With `--ld-window-cm` and such a line
  where the chromosome changes, the program refuses [`ldt_t_neg`, `ldt_m_neg`].
* **An unsorted `.bim`** (positions descending within a chromosome) stops the table
  ("Windowed --r/--r2 runs require a sorted .bim.", status 5); `inter-chr` and the matrices
  run [`ldt_t_bpuns`, `ldt_t_bpuns_inter`, `ldt_m_bpuns`].
* **`--ld-window 1`** is an invalid window size; `2.0` and `2e0` are read through a double
  and accepted (`scan_posint_cappedx`) [`ldt_t_win_1`, `ldt_t_win_2_5`].
* **`gz`** is written by PLINK's bundled parallel compressor; not ported, refused.
* **Blocks under low memory.** With little memory PLINK computes the table and the matrix in
  several blocks. The source gives the same numbers per pair whatever the block; PLINK was
  not forced into small blocks to confirm it, so this is read, not measured.

## Pruning: `--indep-pairwise`, `--indep-pairphase`

The cases are the `prune_*` cases; the filesets are in `tests/key/prune`.

### The method, as PLINK has it

* Founders only. Pairwise r2 with no missing call at either variant: `cov12 = dot * n -
  sum_i * sum_j; r2 = cov12 * cov12 * (recip_i * recip_j)` with `recip = 1 / (ssq * n -
  sum^2)` (plink_ld.c 1021 to 1024); else from five sums over the founders called at both,
  the division made as one reciprocal (1026 to 1047).
* A pair is pruned when `r2 > T * (1 + 2^-44)` (plink_ld.c 894, 10436).
* Of a pair the earlier variant goes if `maf(earlier) < (1 - 2^-44) * maf(later)`, else the
  later (1062). The frequency is that of `calc_freqs_and_hwe` over the founders with a call,
  0.5 when none has one; without `--keep-allele-order` a frequency below 0.5 becomes `1.0 -
  freq` (plink_filter.c 2290 to 2300), and the minor allele frequency is taken from that.
  The subtraction is part of the result: `1.0 - (1.0 - f)` is not always `f`.
* `--indep-pairphase` takes the r2 of the haplotype frequencies of the EM estimate
  (`em_phase_hethet`).
* A variant is removed as it is loaded if it has no variance among the founders with a call
  (pairwise), or no heterozygote and one homozygous class empty (pairphase).
* Chromosomes are walked in the order of the `.bim` file (the "Pruned ..." lines), and the
  lists are written by chromosome code, ascending.

### Oddities and errors

* **A step above the window overruns PLINK's buffers.** The window buffers hold as many
  variants as the window (plink_ld.c 917, 10528), and each advance loads a step more without
  a bound (1284 to 1300). `--indep-pairwise 2 40 0.2` on the fileset `prune/a` of the key
  ended PLINK with a segmentation fault (three runs of three); with step 25 on a window of 20
  it wrote lists that follow from what lay behind the buffers. Not reproduced: refused. Where
  no chromosome has more variants than the window, the run is PLINK's
  [`prune_step_over_window_all`, `prune_a_w100_s150`]. **Upstream:** reported: https://github.com/chrchang/plink-ng/issues/865 (15 December 2026).
* **`--indep-pairphase` with more than 256 variants in a window prunes by counts that are
  not counts.** After each step PLINK clears the flags of the window slots that became free
  with `clear_bits(ulii, window_max, zmiss)` (plink_ld.c 10725). The second argument of
  `clear_bits` is a length (plink_common.c 3462), not an end, so the bits from `ulii` (the
  variants that stay) to `ulii + window_max` are cleared. `zmiss` holds one bit per slot,
  rounded up to 512 bits, which is the 64 bytes PLINK rounds every allocation to; the bits
  after it are the first bits of `cur_tots`, the array allocated next, which holds for each
  variant of the window the numbers of founders with each genotype. From a window size of
  257 on (513 for a window above 512, 1,025 above 1,024, and so on: whenever the variants
  that stay plus the window size exceed the bits of `zmiss`) the totals of the first
  variants of the window are set to 0 or lose their low bits. PLINK takes the cells of the
  3 x 3 table that it does not count from these totals by subtraction, when one of the two
  variants has a call for every founder (10637 to 10654), in unsigned 32-bit arithmetic: a
  cell then holds a number such as 4,294,967,268, and r2 comes from that table. With a
  window in kb the window size is the largest number of variants any window of any
  chromosome holds, so a fileset of one chromosome and the whole panel give different lists
  for the same chromosome. Nothing is read or written outside PLINK's own memory, and the
  outcome is the same in every run, so it is reproduced, not refused: the walk keeps
  PLINK's totals and clears the same bits (`walk` and `phase_table` of `prune.rs`). What
  the user gets is PLINK's list, which is not the list of the method. In the public
  campaign, `--indep-pairphase 200 kb 1 0.5` on the 1000 Genomes European panel gave lists
  that differ from those of the same walk without the overwrite on 12 of 22 chromosomes and
  on the whole panel, by 2 to 26 variant names each; on the first 3,000 variants of
  chromosome 21 with `--indep-pairphase 500 1 0.2` PLINK keeps 82 variants, the walk
  without the overwrite 507 (`docs/VALIDATION.md`, "Pruning"). `--indep-pairwise` does not
  have the array. For `--indep-pairphase` keep the window at 256 variants or fewer (with a
  kb window: no 256 variants within the window anywhere in the fileset), in PLINK and here
  [the `prune_big_pp_*` cases, on a fileset with chromosomes of 640, 300 and 1,150
  variants: nine of them give another list without the overwrite]. **Upstream:** reported: https://github.com/chrchang/plink-ng/issues/864 (15 December 2026).
* **A window of one variant is never loaded**: the only variant of a chromosome is kept even
  when it has no variance or no call at all [`prune_var1_50_5_02`].
* **Chromosome 0.** Its variants are in neither list, and the log says "Ignoring N
  chromosome 0 variants." whenever the `.bim` file has chromosome 0 at all, also with N = 0
  when `--extract` or a negative position removed them (864). "Pruning complete" counts
  without them [`prune_zero_and_one_50_5_02`, `prune_a_extract_zero`, `prune_negative_50_5_02`].
* **The kb window in 32 bits.** The test is `pos[k] <= pos[start] + 1000 * W` in unsigned
  32-bit arithmetic (1271), so a window above about 4.29 million kb wraps and becomes short
  [`prune_a_4294967kb_s1`, `prune_a_4294968kb_s1`, `prune_kb_wraps`].
* **`--indep-pairwise 1 S T` is an error, `1 kb S T` is not** (plink.c 7570: a window of 1 is
  refused only with three parameters), and `1kb` is refused although `1 kb` runs
  [`prune_usage_window_1`, `prune_usage_window_1_kb_word`, `prune_a_1_kb_s1`].
* **The numbers of the command line.** The window is read up to the first character that is
  not a digit: `50abc` is 50, `2.5` is 2, `5e1` is 5 (plink.c 7569). The step must be a whole
  number through its end. The threshold passes when it is neither below 0 nor at least 1, so
  `nan` passes, and nothing is ever pruned by correlation with it; `-0` is 0; `1` is refused
  [`prune_usage_window_junk`, `prune_usage_window_fraction`, `prune_usage_window_exponent`,
  `prune_r_nan`, `prune_usage_r_minus_zero`, `prune_usage_r_1`].
* **The warning for a step above 1 with a kb window** is logged while the command line is
  read, so it stands before the lines of the loaded fileset and before a later error of the
  command line [the `prune_usage_kb_step_then_*` cases].
* **Both flags in one run**: "Conflicting --indep... commands.", status 5; pairphase is
  checked first, so its own error wins [`prune_usage_both`, `prune_usage_both_first_bad`].
* **The wording differs**: "Too few valid variants for --indep-pairwise." and "Too few
  variants for --indep-pairphase." (status 3).
* **Fewer than two founders**: a warning, status 0, no lists [`prune_founder1_50_5_02`].
* **`em_phase_hethet`, plink_ld.c 4989 to 4990**: `if (cur_lnlike > best_lnlike) { cur_lnlike
  = best_lnlike; ...`. The assignment is the wrong way round, so `best_lnlike` is never
  raised and every later solution that beats the first replaces the one kept. The released
  `phase.rs` keeps the best. A search (every 3 x 3 table with cells 0 to 3, and 400,000
  random larger tables) found no table on which the two choose differently, and the random
  runs against PLINK agree; there is no proof that none exists. **Upstream:** fixed upstream
  in 1.9.0 (`best_lnlike = cur_lnlike`).
* **An unsorted `.bim`** is status 5 ("LD-based pruning requires a sorted .bim."); a split
  chromosome stops the load itself [`prune_unsorted_50_5_02`, `prune_split_50_5_02`].
* **PLINK's "Out of memory" for a very large window in variants** (it reserves window x
  founders before it starts) depends on the machine and is not reproduced; the program takes
  memory for the variants in the window only.
* **`--indep`** inverts the correlation matrix of every window with LAPACK (`dgetrf`,
  `dgetri` of the library PLINK was linked to). Not ported, refused.

## PLINK's threads

PLINK's own output does not depend on `--threads` in anything that is ported here. What was
run, with the pinned PLINK, during the port (the key itself is made with one thread):

* the LD reports: all 394 `ldt_*` cases with `--threads 2` and `--threads 4`, every output
  file compared with the one of `--threads 1`: no difference;
* the options of `--clump`: cases with `--clump-verbose`, `--clump-best`, `--clump-annotate`
  and `--clump-allow-overlap` with 1, 2 and 4 threads: the same bytes (`clump_reports` runs
  on one thread);
* pruning: 4 filesets and 5 settings with 1, 2 and 4 threads: no difference (`ld_prune` and
  `indep_pairphase` run on one thread).

plink2's key was made with `--threads 1` and again with 2 and 4: the same files and statuses.

## plink2 2.0.0-b.1.4: the LD matrix as a command

No source of this version was followed for the command (the matrix itself is the crate
`fast_plink2`): each statement is from running the pinned executable, and is a case of the
key `tests/key2`, named in brackets.

* **The order of the filters and stops.** `--chr` and negative coordinates while the variant
  file is read, then the window, then the genotype file is opened and checked, then
  `--extract`, then `--maf`. The stops in order: the command line and the existence of the
  `--extract` files (8, 3); the sample file; the variant file (3, 6), with "all excluded by
  --chr" (7) and, when a window is asked for, the sorted check (7); the genotype file (3, 6);
  `--extract` and `--maf`, then "no variants remaining" (13); only then the two founders and
  the sorted check of a run without a window (7). So a fileset with one founder gives 13 for
  an empty window and 7 otherwise, and a damaged `.bed` gives 7 when `--chr` excludes
  everything and 6 otherwise [`s1_*`, `bad_fam_no_founder*`, `bad_fam_one_founder*`].
* **plink2 ID lists** may mix plain and Zstandard files, including concatenated
  frames. A damaged compressed stream can stop the single command with status 14.
  The batch command reports an unreadable shared list as an input error (2).
* **plink2 checks the sample and variant files before applying an ID list.**
  An IID of 0, an invalid cM value on a selected chromosome or a multiallelic ALT
  can stop the run even if the list would remove the affected variant. Excluding
  a chromosome with `--chr` skips its cM check. If every selected position is
  negative, plink2 stops with 7 before it checks the requested window.
* **`--extract` with `--from-bp` or `--to-bp` is an error** (status 8, "Multiple variant
  inclusion filters specified") unless `--force-intersect` is given; with `--chr` alone it is
  taken [`x_window`, `x_window_forced`].
* **The sorted check looks only at the chromosomes left by `--chr`** and ignores variants
  with a negative coordinate. An `--extract` list that picks variants in ascending order
  from a chromosome that is out of order still stops. Chromosomes need not be in ascending
  order [`order*`, `chrorder_all`, `negorder_all`].
* **A chromosome in two parts stops every run** (status 6), also when `--chr` names another.
  `8`, `chr8`, `CHR8` and `08` are one chromosome [`split_*`, `chrorder_names`].
* **A coordinate is read up to its last digit**: `12a` is 12 and `1.5e4` is 1 (so such a line
  usually makes the file "not sorted", status 7, not malformed); `+100` and `0200` are
  numbers; `-0` is 0; a negative coordinate leaves the variant out without a word; no digit,
  or more than 2,147,483,646, is status 6 [`bad_bim_pos_*`, `negpos_*`].
* **`--from-bp` and `--to-bp` are decimal numbers** to plink2 (`1.5`, `1e0`, `-1`). The
  program takes whole numbers and refuses the others. A `--to-bp` above 2^31 is taken
  [`w_fraction`, `w_negative`, `w_large_to`].
* **`--maf` below the smallest normal double is 0**: `--maf 1e-310` removes nothing, while
  `--maf 2.3e-308` removes the monomorphic variants. At a nominal tie, rounding matters. For biallelic genotypes,
  multiply the A2 count by the reciprocal of twice the called founder count, then
  use the smaller of that frequency and its complement. With 1,000 called founders
  and `--maf 0.0005`, an A1 singleton falls just below the adjusted cutoff and an
  A2 singleton stays [`rare_maf_1000`]. `--maf` above 0.5 is taken and leaves nothing (status 13). A second value
  is "Invalid --maf mode" [`a_maf_*`].
* **A sample file with one sample more than the genotype file has room for is taken** when
  the number of bytes per variant is the same (3 samples and 4 both need one byte): the
  fourth sample's genotypes are the padding bits [`bad_fam_extra_sample`].
* **A `.bed` with another third byte is read as a `.pgen` file** and stops with a message
  about `PgfiInitPhase1()`. Refused here [`bad_bed_magic`].
* **Lines starting with `#` before the first line of a `.bim` or `.fam` are skipped**, and
  one inside is status 6; `#CHROM` and `#FID` change how the file is read (refused here). A
  chromosome name plink2 does not know (`contig7`) is taken without `--allow-extra-chr` in
  this version, with a note; a number above 26 is status 6 [`bad_bim_comment`,
  `bad_fam_comment`, `sex_contig*`, `bad_bim_chr30`].
* **Trailing empty lines, a last line without a newline, CR LF, more than six fields and
  leading spaces** are all taken in `.bim` and `.fam`. An `--extract` list may hold several
  names on a line; a name is a run of bytes above the space, so a byte order mark is part of
  the first name, which is then not found [`bad_bim_*`, `bad_fam_*`, `x_same_line`, `x_bom`].
* **A variant without a call** has frequency 0.5 for `--maf` and stays; its row and column
  are NaN, its own diagonal cell too. The NaN is the negative quiet NaN of x86-64: `ffc00000`
  as a float, `fff8000000000000` as a double [`w_nocall*`, `x_nocall*`, `m_bin*`].
* **The doubles of `bin` rounded to float are the floats of `bin4`** (on the key's cases);
  `square0` is `square` with zeros above the diagonal, `triangle` its rows up to the
  diagonal, for both encodings [`m_*`].
* **The matrix is in the order of the variant file**, also across chromosomes, not in the
  order of the chromosome numbers.
* **plink2's log** holds the machine, the clock, the memory, a random seed and the working
  directory, and wraps at 79 columns by the length of the paths. It is not reproduced; the
  program writes a log of its own after plink2's wording.

Not found out: whether plink2's own reader of the number of `--maf` is the nearest double
for every text (every form tried gave plink2's set; the filter compares with a margin of
2^-44); whether plink2 takes two spellings of `PAR1`, `M` or a lower-case `x` as one
chromosome for its split check (they are refused in a matrix here); whether some first line
makes plink2 read a `.fam` of five columns (every one tried stops with status 6).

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
* The options of `--clump`: PLINK's order of reading the files and of the lists per variant,
  and the same haplotype frequencies; no function of the maths library.
* The LD reports: for the matrix and the plain table, five integer sums per pair and PLINK's
  arithmetic on them (in float for `bin4`, with the processor's float square root); for
  `d`, `dprime` and `dprime-signed`, the haplotype frequencies of `em_phase_hethet`; for
  `--ld`, every real root of the cubic in range (`cubic_real_roots`); the allele frequencies
  of `calc_freqs_and_hwe` over the founders; the window search of `window_back` and
  `window_forward`; numbers written as PLINK writes them, for `--ld` by `dtoa_f_w9p6` and
  its relatives.
* Pruning: integer counts and `+ - * /` in double in PLINK's order, the two comparisons with
  their factor of 2^-44, and for `--indep-pairphase` the EM estimate of `phase.rs`. The counts
  of the fast path are compiled with and without the population-count instruction and tested
  against each other.
* The plink2 command: the matrix and the `--maf` filter of the crate `fast_plink2`; around
  them only which variants are left, in which order, and where plink2 stops. No vector
  instructions and no call into a maths library but `sqrt` in the new code.
