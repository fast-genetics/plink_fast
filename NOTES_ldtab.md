# Notes of the part "ldtab": the LD reports of PLINK 1.9 beyond `--r square`

Original: PLINK v1.90b7.2 64-bit (11 Dec 2023), the pinned build of this repository. Source
lines are those of plink-ng at that version, directory `1.9`.

## What is ported

All of it gives PLINK's bytes, exit status and log (the log by the `keep` rule of
`validation/key/make_key.sh`, unchanged), with `--plain`, one thread and several threads.

| Command | What it writes | Code |
|---|---|---|
| `--r` or `--r2` with `square`, `square0` or `triangle` | `PREFIX.ld` (tabs) | `crates/ld/src/ldrep.rs`, `matrix` |
| the same with `spaces` | `PREFIX.ld` (spaces) | the same |
| the same with `bin` or `bin4` | `PREFIX.ld.bin` (doubles or floats, no header) | the same |
| `--r` or `--r2` without a shape: the table | `PREFIX.ld` | `ldrep.rs`, `table` |
| `--ld A B [hwe-midp]` | lines of the log only | `crates/ld/src/twolocus.rs` |

Each with or without `--keep-allele-order`, and with or without `--extract FILE`.
The command line (parameter counts, the modifiers and their conflicts, PLINK's messages in
PLINK's order) is `crates/cli/src/ldtab.rs`; `crates/cli/src/main.rs` got the new flags in
its list, three calls into that file and the dispatch. The one command line that was
released before (`--extract FILE --r square --keep-allele-order`, with none of the new
flags) still takes its old path through `ldmat.rs`, untouched.

### Each option

* **`--keep-allele-order` absent.** PLINK then makes A1 the rarer allele before any LD
  report (`calc_marker_reverse_bin`, called from plink.c near line 1705). The frequency is
  the one of `calc_freqs_and_hwe` over the founders with a call; a variant is turned when
  the frequency of the .bim file's second allele is below 0.5. At exactly 0.5 nothing is
  turned, and a variant without any call among the founders has frequency 0.5 and is not
  turned either. A turned variant changes the sign of r, the alleles of `in-phase`, the
  haplotypes of `--ld`, and `with-freqs` prints the frequency of the allele that is A1
  after the turn. `--r2` without `d`/`dprime` does not depend on it.
* **`square`, `square0`, `triangle`.** `square0` writes 0 below the diagonal (in `bin` and
  `bin4` too); `triangle` writes the lower triangle with the diagonal, in text and in binary.
  A pair without a defined correlation is `nan` in text and a NaN in binary.
* **`spaces`.** A space after every value, the last of a line included (with tabs the last
  tab gives way to the end of the line).
* **`bin`, `bin4`.** `bin` or `bin4` without a shape means `square` (plink.c 10849 to 10998).
  `bin4` is not the double rounded to float: PLINK computes the correlation in float
  arithmetic from the integer sums (`ld_block_thread`, plink_ld.c 1994), and so does the port.
* **`gz`: refused** with a `plink_fast:` message and status 2. PLINK's `.ld.gz` is written
  by its bundled parallel compressor (pigz-style blocks through zlib). The file did not
  depend on `--threads` in my runs, but reproducing its bytes means reproducing zlib's
  deflate and the block layout of that writer bit for bit, which is a port of its own with
  its own answer key. The content is the uncompressed file's; compress afterwards.
* **The table** (no shape). Columns `CHR_A BP_A SNP_A [MAF_A] CHR_B BP_B SNP_B [PHASE]
  [MAF_B] R|R2 [D|DP]`, widths as `ld_regular_emitn` (plink_ld.c 2600) writes them; the
  width of the name columns is `calc_plink_maxsnp` over the variants that are kept.
* **`--ld-window N`** (default 10): the second variant of a pair is among the next N-1 kept
  variants of the chromosome. N = 1 is refused by PLINK ("Invalid --ld-window window size").
* **`--ld-window-kb X`** (default 1000): distance in base pairs at most
  `(int)(X * 1000 * (1 + 2^-44))`; above 2147483.646 it is 2147483646.
* **`--ld-window-cm X`**: also at most X centimorgans apart (X times `1 + 2^-44`), read
  from the third column of the .bim file.
* **`--ld-window-r2 X`** (default 0.2): rows below it are left out. With `--r` the test is
  `|r| >= sqrt(X)`; a NaN is never written. With `--ld-window-r2 0` every pair is written.
* **`inter-chr`**: every pair of kept variants, on any chromosomes, no windows; the `CHR_B`
  column is then written per row. `--ld-window` and `--ld-window-kb` are refused by PLINK
  with it; `--ld-window-r2` holds.
* **`with-freqs`**: `MAF_A` and `MAF_B`, the frequency of A1 among the founders.
* **`in-phase`**: the `PHASE` column, the alleles that go together (`AB/ab`).
* **`d`, `dprime`, `dprime-signed`**: a last column `D` or `DP`. They cannot be combined
  with each other.
* **`yes-really`**: lifts PLINK's refusal of an unfiltered report on more than 400,000
  variants (a matrix, or `inter-chr` on all variants with `--r` or with `--ld-window-r2 0`).
* **`--ld-snp ID`, `--ld-snps ID[-ID2][,ID...] ...`, `--ld-snp-list FILE`**: the variants of
  the first column of the table. A range `ID-ID2` is every kept variant from ID to ID2 in
  the order of the .bim file. With them, a row pairs a listed variant with the variants on
  both sides of it within the windows, itself included.
* **`--ld A B [hwe-midp]`**: see below.

### Which combinations PLINK refuses (all reproduced, status 5)

* `--r` with `--r2`.
* Two shapes; `inter-chr`, `in-phase`, `d`/`dprime`/`dprime-signed` or `with-freqs` with a
  shape, `bin`, `bin4` or `spaces`; `bin` with `bin4`; `gz` with `bin`/`bin4`; `spaces` with
  `bin`/`bin4`; `spaces` without a shape; `d` with `dprime` or `dprime-signed`, and the
  other two pairs; `single-prec` ("has been retired"); more than 6 modifiers.
* `--ld-snp`, `--ld-snps`, `--ld-snp-list` with one another, with a matrix, or without
  `--r`/`--r2`.
* `--ld-window` or `--ld-window-kb` with a matrix or `inter-chr`, or without `--r`/`--r2`;
  `--ld-window-r2` with a matrix or without `--r`/`--r2`.

## Things found out

### Does table mode use the matrix correlation or the phased haplotype frequencies?

Both, depending on the modifiers (plink_ld.c 6226, `ld_report`):

* **Without `d`, `dprime`, `dprime-signed`** (`ld_report_regular`, 5680): the same number
  as the matrix. It is the correlation of the allele counts over the founders who have a
  call at both variants, from five integer sums (`ld_block_thread`), with no phasing.
  `in-phase` takes only its sign.
* **With one of the three** (`ld_report_dprime`, 5246, `ld_dprime_thread`, 5079): r, r2 and
  D come from the haplotype frequencies that maximise the likelihood (the cubic of
  `em_phase_hethet`), the estimate `--clump` uses. The R or R2 column of such a table is
  therefore not the number of the same pair in a table without the modifier.

So `--r2` and `--r2 dprime` print two different R2 for one pair. It is PLINK's behaviour.

### `--ld A B` is a third estimate

`twolocus` (plink_ld.c 7896) solves the same cubic, but reports every root in range as
"Solution #k" (with HWE exact test p-values of both variants when there are several) and
does not choose one by likelihood. Other points:

* It uses the founders only. Without founders it warns and goes on ("Skipping --ld since
  there are no founders"), status 0.
* It runs before the other LD reports and can be combined with `--r`/`--r2` in one run.
* The names are searched literally among the kept variants; an absent name is
  "Error: --ld variant name not found." (status 5).
* "No valid observations for --ld." and "X is monomorphic across all valid observations."
  are status 5.
* `hwe-midp` only changes the p-values printed with several solutions.
* The haplotype names are the two allele codes written together (`GCCATT`); the column
  widens with them.
* Numbers are printed by `dtoa_f_w9p6` and its `_spaced` and `_clipped` forms
  (plink_common.c 2313 to 2410); "R-sq" and "D'" lines change their spacing with the value.

### Filters

Only `--extract` is ported as a filter, as the brief asks. What PLINK applies by itself
and the port reproduces: the LD reports use founders only (a sample with a parent id is a
nonfounder; "Before main variant filters, N founders and M nonfounders present."), sex and
phenotype play no part, and the allele frequencies of `with-freqs` and of the A1 rule are
those of the founders. With fewer than two founders the report is skipped with a warning
and status 0 ("Warning: Skipping --r since there are less than two founders." and
"(--make-founders may come in handy here.)").

### Sex chromosomes

Still refused, as before (the panel reader's own refusal). Chromosome 0 and autosomes are
covered by the key.

### Log lines gained

The `keep` rule of `make_key.sh` is unchanged and still fits. New lines, all kept:

* `--r square to PREFIX.ld ... done.` and its relatives: the flag, the shape, `bin`/`bin4`,
  `inter-chr`, `in-phase`, `with-freqs` as given, then the file name. PLINK prints a
  progress percentage on the terminal only; the log has `... done.`. A long prefix wraps
  the line as PLINK's log wrapper does.
* With `d`/`dprime`/`dprime-signed`: `--r2 in-phase dprime with-freqs... done.` and a
  second line `Results written to PREFIX.ld .`
* The lines of `--ld` (see above).
* The warnings and errors named in these notes.

### Threads

PLINK's own output does not depend on its threads here: for all 394 cases of this part I
ran the pinned PLINK with `--threads 2` and `--threads 4` and compared every output file
with the `--threads 1` key: no difference, no missing file. (The key itself is made with
one thread, as `make_key.sh` does.) The same held for the `.ld.gz` files I looked at
before deciding to refuse `gz`.

## Oddities of PLINK (all reproduced unless marked)

1. **One kept variant, table without a list.** PLINK logs `--r2 to PREFIX.ld ... done.`
   and writes no file: it leaves before the file is opened (`ld_report_regular`).
2. **`--ld-window-r2 0.2` cannot be told from the default.** The check "must be used with
   --r/--r2" and the matrix conflict compare the value with 0.2 (plink.c 13160 to 13205), so
   `--ld-window-r2 0.2 --r square` runs, and `--ld-window-r2 0.2` alone ends with "No output
   requested", while 0.3 is an error.
3. **`--ld-window-cm` is never checked against the mode.** With a matrix or `inter-chr`
   or without `--r`/`--r2` it is accepted and ignored. But it still makes `load_bim` read
   the centimorgan column when a table is asked for, so a .bim file with an unreadable
   centimorgan stops with "Error: Invalid centimorgan position on line N of .bim file."
   (status 3) before anything else is logged, only with this flag.
4. **Centimorgans out of order.** "Error: --ld-window-cm requires nondecreasing CM values
   on each chromosome." But the test skips a position written as the token `0`
   (plink_data.c 905 to 1000), which is stored as 0 all the same. The window search is a
   binary search that assumes an ascending column; on such a file PLINK returns what the
   search happens to find. The port follows the search step by step (with PLINK's 64-bit
   words) and gives the same rows (case `ldt_t_cm0`, and random runs on that panel).
5. **A window of 0 centimorgans can leave PLINK's arrays.** With `--ld-window-cm 0` on a
   .bim file whose centimorgans are all 0 (and similar), `window_forward`
   (plink_common.c 5528 to 5610) searches with `max_cm * (1 + eps)` and the walk back can land
   before the variant it started from. PLINK then either stops with "Error: File read
   failure." or finishes, depending on the run. **Not reproduced: the port stops with
   `plink_fast: not ported: --r/--r2 with windows that PLINK's own loop does not define on
   this fileset`, status 2.** The port detects it where the walk would leave the arrays or
   the window ends would go backwards.
6. **Modifiers must follow `--r`/`--r2` directly.** PLINK's command line gives every token
   after a flag to that flag, so `--r2 --ld-window-r2 0 dprime` is "--ld-window-r2 only
   accepts 1 parameter". Same here.
7. **`--ld-snps` range checks.** The duplicate check of the END of a range compares it
   with earlier names over the length of the START name plus one byte (`parse_name_ranges`,
   plink.c 258 to 300). An end name that is longer than its start and shares those first
   bytes with an earlier name is called a duplicate when it is not.
   Reproduced. When the end is shorter than its start and equals an earlier name, PLINK
   compares bytes behind the end of the name, which are whatever its memory holds:
   **refused with a `plink_fast:` message.**
8. **`--ld-snps a-b` with b before a**: "Error: Second element of --ld-snps range appears
   before first." (status 5); an absent name: "Error: --ld-snps X not found."
9. **`--ld-snp`/`--ld-snps`/`--ld-snp-list` need unique names among the kept variants.**
   PLINK sorts the names to look them up and stops with "Error: Duplicate ID 'X'." (status
   3) when two kept variants share a name, even if the name is not asked for. The plain
   table and the matrix accept such a panel.
10. **`--ld-snp-list`**: names absent from the panel are skipped silently; no valid name
    at all is "Error: No valid variants specified by --ld-snp/--ld-snps/--ld-snp-list."
    (status 5); a name twice in the file is "Error: Duplicate variant ID in --ld-snp-list
    file." A file that cannot be opened is status 2, a directory status 7.
11. **`--ld` with a name carried by two variants.** `twolocus` makes one pass over the kept
    variants and takes each of the two names at its first hit; a later variant of the same
    name is never looked at. `--ld X X` finds the first name and never the second:
    "Error: --ld variant name not found." unless two variants are named X, and then it
    compares those two.
12. **A variant at a negative position** is not loaded by PLINK and shifts nothing in the
    reports, but its line still counts for the centimorgan array (it gets the last
    position and centimorgan seen). With `--ld-window-cm` and such a line where the
    chromosome changes, the port refuses (`plink_fast: not ported`).
13. **`--r2 --ld-window-r2 X` with `--r`**: the threshold is applied to |r| as sqrt(X); the
    default 0.2 hides every pair with |r| below 0.447 from a `--r` table. Users expect all
    pairs; they need `--ld-window-r2 0`.
14. **Unsorted .bim** (positions descending within a chromosome): the table stops with
    "Error: Windowed --r/--r2 runs require a sorted .bim." (status 5); `inter-chr` and the
    matrices run.
15. **`--ld-window 1`** is an invalid window size; `--ld-window 2.0` and `2e0` are read as
    numbers and accepted (`scan_posint_cappedx` through a double).
16. **Recomputation in blocks.** With little memory PLINK computes the table and the
    matrix in several blocks. The code gives the same numbers per pair whatever the block;
    I did not force PLINK into small blocks to confirm it, so this is read from the source,
    not measured.

## Exit statuses seen

0 done (also the skipped report with fewer than two founders, and the one-variant table
without a file); 2 a file that cannot be opened (`--extract`, `--ld-snp-list`, the fileset);
3 an invalid centimorgan, "Duplicate ID", a bad .bed header; 5 every command-line error and
the errors of the reports named above; 7 a file read failure (a directory given as a
file); 10 "No output requested"; 12 "No variants remaining after --extract". An option
given twice is status 5 on standard error before a log exists (`--r2 --r2`).
`plink_fast:` refusals are status 2, on standard error, with no log written.

## Refused with a `plink_fast:` message (status 2)

* the `gz` modifier;
* `--clump` together with `--r`, `--r2` or `--ld` in one run;
* `--ld-window nan`, `--ld-window-kb nan`, `--ld-window-r2 nan`, `--ld-window-cm` with nan
  or inf (C's `strtod` reads them; PLINK's result is not defined or of no use);
* the `--ld-snps` case of oddity 7; windows of oddity 5; the negative position of oddity 12;
* `--ld-window-cm` on a .bim file the port's own scan cannot match to the loaded panel, or
  with a centimorgan that is not finite;
* `in-phase` with an allele code of more than 30,000 characters; a `--ld-snp-list` name of
  more than 65,536 characters or a file name of more than 4,000;
* sex chromosomes and everything else the panel reader refused before.

## What goes wrong for users

* Expecting the R2 of `--r2 dprime` to equal the R2 of `--r2`: they are two estimates.
* Forgetting `--ld-window-r2 0`: the table silently leaves out pairs below 0.2.
* Forgetting `--keep-allele-order` when the sign of r must refer to the .bim file's
  alleles: A1 is then the rarer allele among the founders of this panel.
* Putting a modifier after another flag (oddity 6).
* `--ld-window-kb` larger than the chromosome does not lift `--ld-window`: both hold, and
  the default of 10 variants usually binds. Give both.
* A matrix needs 8 or 16 bytes per pair in text (4 or 8 in binary); the port holds the
  genotypes of the kept variants as bit sets (3 bits per founder and variant) and the
  output file in memory before it writes it. A table with `--ld-window-r2 0` and
  `inter-chr` is as large as a matrix.
* `.ld.gz` is not available: compress afterwards.

## The answer key

394 cases appended to `tests/key/cases.tsv`, all named `ldt_*`: 71 matrices (`ldt_m_`),
176 tables (`ldt_t_`), 77 runs of `--ld` (`ldt_l_`), 70 command-line and other errors
(`ldt_e_`). Their expected files: 994 (183 `.ld`, 23 `.ld.bin`, 393 logs, 394 statuses, one
standard error). Statuses: 264 times 0, 117 times 5, 6 times 3, 3 times 2, 2 times 12, one
10, one 7. New inputs are made by the section appended to `validation/key/make_inputs.py`
(panels `ldt_a`, `ldt_b`, `ldt_c`, `ldt_d`, `ldt_0f`, `ldt_1f`, `ldt_bpuns`, `ldt_cm0`,
`ldt_cmbad`, `ldt_cmuns`, `ldt_dup`, `ldt_neg` and the lists `inputs/ldt_*`), all
synthetic. No expected file of an earlier case changed.

Beyond the key, not committed: 9,000 random command lines on the key's panels (matrices,
tables with random modifiers, windows and lists, `--ld`), each run by the pinned PLINK and
by the port with a random number of threads or `--plain`: no difference in a file, a log
or a status; a handful were refused by the port (oddities 5 and 7). And a random panel of 3,000
variants and 701 samples with missing calls: ten matrix and table commands and two `--ld`
gave PLINK's bytes with 4 threads and with `--plain`.

## Source files followed (for THIRD_PARTY.md)

PLINK 1.9 (GPL-3), plink-ng `1.9/`:

* `plink_ld.c`: `ld_report`, `ld_report_matrix`, `ld_matrix_emitn`, `ld_block_thread`,
  `ld_report_regular`, `ld_regular_emitn`, `ld_report_dprime`, `ld_dprime_thread`,
  `twolocus`, `em_phase_hethet` (already followed by `phase.rs`).
* `plink.c`: the flags `--ld`, `--ld-snp`, `--ld-snp-list`, `--ld-snps`, `--ld-window*`,
  `--r`, `--r2` in `main`, the checks after the flag loop, `parse_next_range`,
  `parse_name_ranges`, `enforce_param_ct_range`, `calc_marker_reverse_bin` and the order of
  the steps.
* `plink_common.c`, `plink_common.h`: `window_back`, `window_forward`,
  `uint32arr_greater_than`, `doublearr_greater_than`, `string_range_list_to_bitarr2`,
  `scan_token_ct_len`, `scan_posint_cappedx`, `cubic_real_roots`, `dtoa_f_w9p6`,
  `dtoa_f_w9p6_spaced`, `dtoa_f_w9p6_clipped`, the constants.
* `plink_data.c`: `load_bim` (the centimorgan column).
* `plink_filter.c`: `calc_freqs_and_hwe`. `plink_misc.c`: `calc_plink_maxsnp`.
* `plink_stats.c`: `SNPHWE2`.

## Unfinished, or not as sure as the rest

* `gz` (refused, see above).
* Oddity 16: PLINK's block-wise recomputation under low memory is assumed, not measured.
* `bin4` follows PLINK's float arithmetic with the processor's float square root; it
  matched every key case and random run, but the key has only 13 `bin4` cases.
* The port's speed is about PLINK's on the fast path (measured once, on a 3,000 variant
  panel, 4 threads); `--plain` is 3 to 5 times slower. No benchmark was made.
* The three other targets (Linux arm64, macOS, Windows) were compile-checked only.
* `docs/`, `README.md`, `AGENTS.md` and `THIRD_PARTY.md` are not touched, as the brief asks;
  the help text of the binary got the new command lines.
