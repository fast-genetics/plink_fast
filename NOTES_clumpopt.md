# Notes of the part "clumpopt": the options of `--clump`

Original: PLINK 1.9 v1.90b7.2, 64-bit. Everything below was read in its source and then
checked on the answer key (the cases named `co_*` in `tests/key/cases.tsv`).

## What is ported

All of it is in one new file, `crates/ld/src/clump_opts.rs`, beside the released
`crates/ld/src/clump.rs`, which is not changed. The released functions keep their
signatures and their bytes.

| Option | State |
|---|---|
| `--clump` with several files (`a,b,c` or `a b c`) | ported: the F column, the `(n)` after each name in SP2, files with different headers |
| `--clump-p2` | ported |
| `--clump-field` with several names | ported |
| `--clump-snp-field` with several names | ported |
| `--clump-index-first` | ported |
| `--clump-replicate` | ported |
| `--clump-allow-overlap` | ported |
| `--clump-verbose` | ported (the long form of `.clumped`, without the RANGES block that `--clump-range` adds) |
| `--clump-best` | ported (`.clumped.best`) |
| `--clump-annotate` | ported (with `--clump-verbose` and with `--clump-best`) |
| `--clump-range`, `--clump-range-border` | not ported: refused with status 2 and a line that starts with `plink_fast:` |
| a `--clump` file compressed with gzip | not ported on the new path: refused with status 2 and a line that starts with `plink_fast:` |

In `plink_fast clump` (many traits) `--clump-p2` is taken: each trait then goes through the
new routine, and its file is the one PLINK writes for that trait alone
(`many_traits_with_p2` in `crates/cli/tests/clump_opts.rs`). The other options are not
offered there.

### The new functions

* `ClumpOptions`: `ClumpParams` and the options (`snp_fields`, `p_fields`, `annotate`,
  `allow_overlap`, `index_first`, `best`, `verbose`, `replicate`).
* `parse_flags(flags)`: every `--clump...` flag of a command line as PLINK's `main` reads
  them, in its (alphabetical) order, with its messages. Returns the options and the lines
  `main` logs on the way (a warning, a note).
* `file_names(params)`: the files as `clump_reports` sees them.
* `plink_clump_opts(panel, files, out_name, opts, notes, run)`: the whole run. Returns the
  status, the log, `.clumped`, `.clumped.best`.

### Which path

`plink_fast --clump FILE` with one file and no option but `--clump-kb`, `--clump-p1`,
`--clump-r2` still goes through the released routine (plain path and fast path, as before).
Anything else goes through the new routine. The new routine has one path: the clumps are
formed on one thread in PLINK's order. With `--threads N` (not `--plain`) only the loading
of the genotypes is spread over threads. So the plain path and the other path give the same
bytes by construction, and the key checks it (`--plain`, `--threads 1`, `--threads 4`). The
per-chromosome fast path of the released routine was not made for the new options. On the
bundled data a run takes milliseconds; on a large panel the new options are as fast as the
plain path of the released routine, not faster.

`one_file_without_options_is_plink_clump` (`crates/cli/tests/clump_opts.rs`) holds the new
routine to the released one: one file and no option give the same status, log and file on
every input of the key, on two filesets, with four sets of parameters.

## The answer key

235 cases were appended to `tests/key/cases.tsv`, all named `co_*` (321 cases in all: the
86 that were there, unchanged, and these). The inputs are made by the section appended to
`validation/key/make_inputs.py` (files `tests/key/inputs/co_*.txt`, and three filesets).
The expected files were made by `validation/key/make_key.sh` with PLINK itself. No existing
input, fileset or expected file changed.

The filesets are `tests/key/panel/co_mix.*` (123 people of whom 9 are children, 360 variants
on chromosomes 1, 3 and 5, alleles of several letters, missing calls, variants with one
allele and variants without a call, long names), `co_nofounders.*` and `co_unsorted.*`.
They are in `tests/key/panel`, beside the existing fileset, because the test harness links
only `inputs` and `panel` into the directory a case runs in.

Beyond the key: `validation/clumpopt/compare_random.py` runs PLINK and plink_fast on random
files and random options and compares the status, both files and the log. 7,300 runs, after
the one difference it found was corrected (see "A warning before an error"), gave no
difference. It needs PLINK and is not run by `cargo test`.

## What PLINK does (every oddity found, with its source line)

Lines are of `plink_ld.c` unless `plink.c` is named.

### Several files

* **Order of reading.** The files are read from the last to the first (12980), and every
  line that is kept is put at the head of the list of its variant. So the list of a variant
  holds the lines of file 1 first, then file 2 and so on, and within one file the last line
  first.
* **A variant on several lines** (of one file or of several) is not merged: each kept line
  is one entry. When the variant is the index variant, its other lines are counted in
  TOTAL and the S columns and, with `--clump-verbose`, shown. When it joins the clump of
  another variant, each of its lines below `--clump-p2` is listed in SP2, as `name(n)` with
  n the number of the file, so the same name can stand in SP2 several times.
* **The F column** is the file of the entry that made the variant an index variant.
* **The index p-value** of a variant is the smallest of its lines. With
  `--clump-index-first` it is the p-value at the head of its list, and only lines of the
  first file make a variant an index candidate (12976, 13204).
* **NSIG** is counted per variant, not per file: lines above the loading threshold add to
  one count of the variant, whichever file they are in.
* **`--clump a.txt, b.txt`** (a comma, then a space). `main` counts two files, but
  `clump_reports` ends the list at the first empty name, so only `a.txt` is read. The run
  then behaves as a run with one file in which the flags for several files are set:
  `--clump-replicate` gives no clump at all, and `--clump-index-first` gives no warning.
  Reproduced.
* **`--clump ,,`** gives `Error: Failed to open .` with status 2. Reproduced.
* **A file that cannot be opened.** Because the files are opened last to first, the error
  names the last file that is missing.
* **Deduplication.** There is none. A file given twice (`--clump a.txt,a.txt`) is read
  twice and every line counts twice.

### `--clump-p2`

* `--clump-p2` must not be below `--clump-p1` and not above 1: otherwise
  `Error: Invalid --clump-p2 parameter 'X'.`, status 5 (plink.c 5954). `--clump-p1 1
  --clump-p2 0.05` is therefore an error. The default of 0.01 is not checked against
  `--clump-p1`: `--clump-p1 0.05` alone runs.
* `--clump-p2 nan` is accepted (the test is "not below, not above"). No line is then below
  the threshold and SP2 is always `NONE`. Reproduced.
* **Which lines are loaded:** those with p not above the larger of 0.05, `--clump-p2` and
  `--clump-p1` (12826 to 12834); with `--clump-best`, every line with p not above 1. Lines
  above it only add to NSIG.
* **A tie with the threshold.** A line is listed in SP2 when its p is below `--clump-p2`,
  strictly (13448). A line whose p equals `--clump-p2` is counted in TOTAL and in its S
  column, its variant is taken out of later clumps (without `--clump-allow-overlap`), and it
  is not listed. A line with p equal to `--clump-p1` is an index candidate (13133: not
  above).
* **A p-value of 0** is a p-value like any other: it is below every threshold, and the
  index candidates with p 0 are taken in the order of the panel. Text that underflows
  (`1e-400`) reads as 0. A negative p-value stops the run (`Error: Negative p-value on line
  N of F.`, status 3); a p-value above 1 is skipped without a message.
* **Ties among index candidates** are taken in the order of the panel, as in the released
  routine.

### The field names

* `--clump-snp-field` and `--clump-field` take names separated by spaces. A comma is part
  of a name: `--clump-field P,PVAL` asks for one column called `P,PVAL`.
  `--clump-annotate` takes spaces or commas.
* The first name has the highest precedence. In each file the column used is the one of
  the first name that the header has.
* **A header that has none of the names:** `Error: No variant ID field found in F.` or
  `Error: No p-value field found in F.`, status 3 (13070, 13073). The variant column is
  looked for first.
* **A header that has a name twice:** `Error: Duplicate column header 'X' in F.`, status 3
  (14100). This is also given when a name of higher precedence stands after one of lower
  precedence that was already found... only for the same name; two different names of one
  list in one header are fine, the one of higher precedence is used.
* **The same name in two of the three lists** (or twice in one):
  `Error: Duplicate --clump-snp-field/--clump-field/--clump-annotate field name.`, status 5
  (12926), before a file is opened.
* **A line with fewer fields than the columns that are read** is skipped without a message
  (13109, as PLINK 1.07 did).
* Each file has its own header, so the files of one run may have different column names and
  orders, as long as each header has a name of each list.

### `--clump-index-first`, `--clump-replicate`, `--clump-allow-overlap`

* `--clump-index-first` with one file: `Warning: --clump-index-first has no effect when
  there is only one --clump file.` (plink.c 5909), and the run goes on.
* `--clump-replicate` with one file: `Error: --clump-replicate requires multiple --clump
  files.`, status 5 (plink.c 6002). With several files, a clump is left out of the report
  unless it holds a line, below `--clump-p2`, of a file other than the index variant's.
* `--clump-replicate` with `--clump-best`: `Note: --clump-replicate no longer has any
  effect when used with --clump-best.` (plink.c 6006), and it is switched off.
* `--clump-allow-overlap`: a variant that joined a clump can join later clumps too; it is
  still never an index variant after it has joined one.

### A warning before an error

`main` reads the flags in alphabetical order and logs as it goes. So a run with one file,
`--clump-index-first` and a later mistake (`--clump-p2` below `--clump-p1`, an invalid
`--clump-r2`, `--clump-replicate`) has the warning of `--clump-index-first` in its log
before the error. The random comparison found that this port left the warning out; it is
corrected, and three cases (`co_first_warns_then_*`) hold it.

### `--clump-verbose`

* The file is another one: per clump a header line, the index variant with its other
  lines, the table of the variants in the clump (KB, RSQ, ALLELES, F, P and, with
  `--clump-annotate`, ANNOT), and the range line. The log and the status are as without it.
* For a variant with several lines in one file, the p-value shown on each of its lines is
  that of each entry in list order (the last line of the file first).
* The ALLELES column gives the phase of the two variants (`AG/CT`); alleles of several
  letters are padded and the columns widen by the longest allele of the clump. The two
  alleles of a variant are turned round when the second allele of the fileset is the major
  one among the founders, as elsewhere in PLINK.
* Index candidates that the fileset does not have are listed at the end of `.clumped`, and
  the log says `N top variant ID(s) missing; see the end of the .clumped file.` (14052).
  Standard error gets only the first three warnings and then `N more top variant IDs
  missing; see log file.`; the log gets all of them.
* **The list of SP2 never wraps**, with or without `--clump-verbose`: it is one line,
  however long (the key has clumps of several hundred names).

### `--clump-best`

* Writes `.clumped.best` beside `.clumped`: per index variant its best proxy (the variant
  of the clump with the largest r2), KB, RSQ, ALLELES, F and, with `--clump-annotate`, the
  annotation.
* Every line with p not above 1 is loaded (see above), which changes TOTAL and the S
  columns of `.clumped` against a run without `--clump-best`.
* With two files `--clump-index-first` is required (`Error: --clump-best can no longer be
  used with two --clump files unless --clump-index-first is also specified.`, 12953); with
  more than two it is refused by PLINK (`Error: --clump-best can no longer be used with
  more than two --clump files.`, 12957). Both status 5, after the fileset is loaded. The
  proxies are then drawn from the second file only.
* The largest r2 is kept with its sign but compared by its size (13457): the RSQ column of
  `.clumped.best` can be negative in PLINK's arithmetic only where r2 itself is; nothing in
  the key shows a negative one.
* A further line of the index variant itself counts as a proxy with r2 1 (13513), whatever
  file it is in. An index variant with two lines is therefore its own best proxy.
* An index variant without a proxy has `NA` in every column.

### `--clump-annotate`

* Without `--clump-verbose` or `--clump-best`:
  `Error: --clump-annotate must be used with --clump-verbose or --clump-best.`, status 5
  (12818). This is said inside `clump_reports`, so after the fileset is loaded, and the log
  has the lines of the loading before it.
* Several fields are joined with `, `. A file whose header lacks an annotation column gives
  nothing for it.
* **One annotation column that is absent from the file of the entry:** PLINK prints the
  field from one byte before its buffer's content, which in every run made was a space, so
  the column is 11 spaces wide where one would expect it empty. Reproduced as that; this is
  a read of a byte PLINK does not set for the purpose, so it is the least certain point of
  this part.

### Threads

No result depends on `--threads`. PLINK was run with 1, 2 and 4 threads on cases with
`--clump-verbose`, `--clump-best`, `--clump-annotate` and `--clump-allow-overlap`: the same
bytes each time. `clump_reports` itself runs on one thread.

## The log and the exit statuses

* A run that reports clumps ends with `--clump: N clump(s) formed from M top variant(s).`
  and `Results written to X.clumped .`, as before; with `--clump-best` the second line
  names both files (`Results written to X.clumped and X.clumped.best .` form, as PLINK
  writes it).
* No candidate: `Warning: No significant --clump results.  Skipping.`, status 0, no file.
* Status 0: done. 2: a file cannot be opened. 3: a file is not as PLINK needs it (no
  column, a duplicate header, a negative p-value). 5: the command line (an option without
  `--clump`, an invalid parameter, a combination PLINK refuses). 7: a read failed (a
  directory given as a file). Status 2 with a line that starts with `plink_fast:`: the
  option is not available here.
* An option of `--clump` given without `--clump` is PLINK's
  `Error: --clump-X must be used with --clump.`, status 5. Before this part, `--clump-p1`
  alone gave `Missing --clump-p1 parameter`; it is PLINK's message now (case
  `co_usage_p1_alone`).

## What stays out, and why

* **`--clump-range`, `--clump-range-border`.** The report of the ranges (genes) that a
  clump overlaps rests on another part of PLINK: `load_range_list` and
  `load_range_list_sortpos` of `plink_set.c`, with its natural sort of the names, its
  reading of chromosome codes and its interval search. That is a port of its own with
  cases of its own (ranges that overlap, names that repeat, chromosomes the fileset does
  not have, the border). It is refused with status 2:
  `plink_fast: the option --clump-range is not available here (the report of the ranges
  that a clump overlaps is not ported).` The command-line errors of PLINK that come first
  are PLINK's (`--clump-range-border must be used with --clump-range.`, an invalid border,
  `--clump-range` without `--clump`).
* **A `--clump` file compressed with gzip.** PLINK reads it (it opens the file with zlib,
  12981). The new routine refuses it with a `plink_fast:` line and status 2. **The released
  one-file route does not look for it** and reads the compressed bytes as text; this was so
  before this part and is not changed here, because it changes what the released route
  does. It should be decided by the maintainer: refuse there too, or read gzip.
* **The per-chromosome fast path** for the new options (see "Which path").
* **`selftest`** has no case of the new options: its cases and the counts the documents
  give for it are outside this part.
* **In `plink_fast clump`** only `--clump-p2` was added.

## What goes wrong for users

* `--clump-p1 1 --clump-p2 0.05` is an error in PLINK, and here. Give a `--clump-p2` that
  is not below `--clump-p1`.
* `--clump-field P,PVAL` is one name. Write `--clump-field P PVAL`.
* A space after the comma between two files drops every file after it, without a message.
* The same file twice counts every line twice.
* `--clump-best` changes the counts in `.clumped`, because it loads every line.
* `--clump-best` with two files needs `--clump-index-first`; with three it does not run.
* A variant on two lines is listed twice in SP2.
* A gzip file: decompress it first.

## Source files followed (for THIRD_PARTY.md)

PLINK 1.9 v1.90b7.2 (GPL-3):

* `plink_ld.c`: `clump_reports`, `update_clump_histo`.
* `plink.c`: the reading of the `--clump...` flags in `main`, `alloc_and_flatten`,
  `alloc_and_flatten_comma_delim`, `enforce_param_ct_range`.

No function of the maths library is needed by anything added here.

## Not finished, and not sure

* `--clump-range` and `--clump-range-border` (above).
* The byte PLINK reads for an absent single annotation (above): reproduced as observed, on
  every run made, not derived from the source.
* The tests ran on Linux x86-64 only. `cargo check --release --tests` passes for
  `aarch64-apple-darwin`, `x86_64-pc-windows-msvc` and `aarch64-unknown-linux-gnu`.
* README, AGENTS.md, `docs/` and the version are not touched; they need the options, the
  refusals and the oddities above.
