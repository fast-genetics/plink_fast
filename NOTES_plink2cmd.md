# Notes of the part "plink2cmd": the LD matrix of plink2 as a command

For the coordinator: what README.md, AGENTS.md, docs/ and THIRD_PARTY.md should say about
this part. Nothing of `crates/plink2` was changed: not a line, not a signature.

## What is ported

The LD matrix of `plink2 --r-unphased ... ref-based` (plink2 2.0.0-b.1.4) as a command of
the program, for one run and for many regions. The matrix and the `--maf` filter are those
of the crate `fast_plink2`, as before. New, in `crates/cli/src/ld2.rs`: the fileset as plink2
loads it for such a run, plink2's variant filters in plink2's order with plink2's stops, a
plain path, the three shapes and the two binary encodings, and the command for many regions.

```bash
plink_fast --bfile panel --chr 1 --from-bp 109100000 --to-bp 109500000 --maf 0.01 \
           --r-unphased square bin4 ref-based --out run
plink_fast ld --bfile panel --regions regions.tsv --maf 0.01 --out run --threads 8
plink_fast ld --bfile 'panel/chr{chr}' --regions regions.tsv --out run
```

### One run: plink2's command line

The program takes plink2's route when the command line holds `--r-unphased` (PLINK 1.9 has
no such flag, so the two command lines cannot be confused). It writes
`PREFIX.unphased.vcor1.bin` and `PREFIX.unphased.vcor1.bin.vars`, plink2's files under
plink2's names, byte for byte, and `PREFIX.log`. Without `--out` the prefix is `plink2`, as
in plink2.

| Option | What it does | Compared with plink2 |
|---|---|---|
| `--bfile P` | a PLINK 1 binary fileset | every case |
| `--r-unphased` with `ref-based` and an encoding | `square` (the default shape), `square0` (zeros above the diagonal), `triangle` (the rows up to the diagonal); `bin4` (floats) or `bin` (doubles); `yes-really` and `allow-ambiguous-allele` are taken and change nothing, as in plink2 | `m_*` |
| `--maf M` | plink2's filter (the crate's), on the founders; `--maf` alone is 0.01; a number below the smallest normal double (2.2e-308) is 0, as plink2 reads it | `a_maf*`, `chrname_maf*`, `*_maf001` |
| `--chr C` | autosomes: codes with or without `chr` (any case), leading zeros, lists (`1,22` or `22 1`), ranges (`1-4`) | `chr_*` |
| `--from-bp A`, `--to-bp B` | a window, both ends in it, either alone; needs `--chr` with one chromosome | `w_*`, `pos_*`, `reg_*` |
| `--extract FILE...` | the union of the names in the files; a name is a run of bytes above the space, so a byte order mark is part of the first name (it is then not found: plink2's behaviour) | `x_*` |
| `--force-intersect` | plink2 refuses `--extract` together with `--from-bp`/`--to-bp` without it (status 8); so does the program | `x_window*`, `regx_*` |
| `--threads N`, `--plain` | as elsewhere in the program; nothing written depends on them | every case runs three ways |

The order of the filters is plink2's: `--chr` and negative coordinates while the variant
file is read, then the window, then the genotype file is opened and checked, then
`--extract`, then `--maf` on what is left. The set of variants does not depend on that order
(each filter looks at one variant), but the stop does: see the table of stops below.

The matrix covers every pair of the variants left, also across chromosomes, in the order of
the variant file (not of the chromosome numbers), as plink2 writes it.

### Many regions: `plink_fast ld`

`--regions TABLE`: tab-separated, a header, the columns `region_id` (unique, usable in a
file name), `chr`, `start`, `end` (whole numbers, both ends in the region); other columns
are ignored. For every region the program writes `PREFIX.ld/<region_id>.unphased.vcor1.bin`
and `.vars`: the bytes plink2 writes for
`--chr CHR --from-bp START --to-bp END [--maf M] --r-unphased square bin4 ref-based`
(with `--extract`: plink2 needs `--force-intersect` for the same). The panel is read once.
`PREFIX.regions.tsv` has one row per region in the order of the table: `region_id`, `chr`,
`start`, `end`, `status` (plink2's exit status for that run: 0, 13 no variant, 7 the
chromosome is not in the panel or its part of the variant file is not sorted, 3/6 the
fileset; 2 with a message starting `plink_fast:` for a chromosome that is not an autosome),
`n_window` (variants in the window, after `--extract`), `n_variants` (after `--maf`: the
order of the matrix), `seconds`, `message`. Exit status 0, 1 when plink2 stops on some
region, 2 for a bad command line or table (an end below its start, a number that is not
whole, an id twice, a missing column). `{chr}` in `--bfile` is replaced by the bare number
of the region's chromosome (1 to 22), one fileset per chromosome, each read once; a
chromosome without a fileset gives its regions status 3.

Shape of the command: as `plink_fast clump` (a table in, one summary table out, PLINK's
status per row, exit status 1 when some row stops), and the matrix file is what
`susie_fast ld` writes as `.ld.f32` (checked: same bytes for a window of a panel of 2,504
samples, and for a region of the key). Two differences from `susie_fast ld` to say aloud:
no `--maf` filter unless `--maf` is given (plink2's default; `susie_fast ld` has 0.01), and
plink2's file names.

Regions with at most 4,000 variants in their window run side by side; larger ones one after
the other, each on all threads, so that memory is that of one large matrix (about
8 bytes x p^2 while it is made) plus the small ones in flight. There is no `--max-memory`.

## The answer key of the command

* `validation/plink2/make_cmd_inputs.py` makes the synthetic filesets (`tests/key2/panels`),
  the lists and region tables (`tests/key2/inputs`) and `tests/key2/cases_regions.tsv`.
* `tests/key2/cases.tsv`: 259 runs, a line each: `name`, `port`, the whole command line.
  `cases_regions.tsv`: 38 more, the regions of the tables as single runs.
* `validation/plink2/make_cmd_key.sh` runs plink2 on every line and keeps its exit status,
  its files but the log, and its standard error where it stops (`tests/key2/expected`,
  2.5 MB with the panels).
* `crates/cli/tests/key2.rs`: `answer_key2` runs every case on the plain path, on one thread
  and on four (891 runs): plink2's exit status and every byte of the matrix and of the
  `.vars` file. `many_regions_are_single_runs` runs `ld` seven ways in each of the three
  modes and compares every region with the single run of plink2 for it, also from one
  fileset per chromosome.
* 297 cases: 160 where plink2 writes a matrix, 104 where it stops, and 33 that the program
  refuses (`port` = `refused`: status 2, a message, no matrix; plink2 writes a matrix for 18
  of them and stops in its own way, with another status, on 15).

Covered: whole panels and windows; `--maf` absent, 0, 0.01, at and around a variant's
frequency (a variant with frequency exactly 0.01 stays), above 0.5; variants without a
single call (kept, their row NaN; alone in a matrix; with `--maf`); monomorphic variants;
a window with no variant, with one, before the first and after the last variant; several
chromosomes in one matrix; non-founders (also a sample with one parent, which is not a
founder); 1, 2, 3, 63, 64, 65, 67, 130 and 1,100 samples; variants with 1,023 to 1,100
missing calls of 1,100 (the other route of the kernel); duplicate names, duplicate
positions, alleles of several letters; coordinates 0 and 2,147,483,646; chromosome names
with `chr`; males and samples of unknown sex on autosomes; filesets that are not sorted;
damaged filesets and files with odd lines (56 cases); every stop of the command line that was found.

Larger panels, not bundled (made with `plink2 --dummy`, 503 to 11,863 samples, 1,200 to
8,000 variants, up to 30 % missing): the whole matrix with `--maf` absent, 0.01 and 0.2 on
one thread and on four (24 runs), `bin` and the plain path (10 runs), and 60 random windows
through `ld` on one thread, on four and plain, each against a run of plink2: every byte the
same.

### The pinned plink2

Obtained as the bioconda package named in `validation/plink2/make_key.sh`:
`plink2-2.0.0b1.post4-hea6131b_0.conda` from the bioconda channel, linux-64, SHA-256
`2f31d6937a971d79bdbc6b60fe4ea95b31ae679762851863a3288c7822c81921` (the value in the
channel's index). Its executable `bin/plink2` has SHA-256
`7876f881acd48de7fd08e5255294e892b64d2e26256c7c469396330a893eb2e5` and says
`PLINK v2.0.0-b.1.4 64-bit (7 Nov 2026)`. It needs `libopenblas.so.0` to start; taken from
conda-forge: `libopenblas-0.3.34-pthreads_h94d23a6_0.conda`
(`23392fc4f4e5ba230fcd1ef825878ba5ca7ee4f6259fac0cbb13299134b7bf7a`) with
`libgfortran5-16.2.0-h6b99dfc_7.conda`
(`04dbab12c925b92977bb835dd2f5eda413607afa79f95a554e5a04b07a380322`). With them it wrote
the matrices of `crates/plink2/tests/fixtures` again, byte for byte (three panels, both
`--maf` values), before anything was built on it. A container recipe for it
(`container/original/`) is not written: no container tool was at hand to try one.

**plink2's threads.** The key was made with `--threads 1` and again with 2 and 4
(`THREADS=n`): the same files and statuses.

## What stays out, and why

Each of these stops the program with status 2 and a message starting `plink_fast:`.

| Not taken | Why |
|---|---|
| `--r-unphased` without `ref-based` | plink2 then signs a correlation by the major alleles; the rule for a tie is not ported |
| the text matrix (no encoding), `zs`, the table of pairs (no shape and no encoding), `inter-chr`, `cols=` | plink2's printing of doubles is not ported |
| `--r2-unphased`, `--r-phased`, `--r2-phased` | other statistics |
| a variant of chromosome X, Y, XY, MT, PAR1, PAR2, 0 or of a contig among those left after the filters | plink2's own rules for their frequencies and LD. Such variants may be in the fileset: `--chr` or `--extract` leaves them out, and then the matrix is plink2's (cases `sex_*`). A code other than an autosome in `--chr` is refused too |
| `--from-bp`/`--to-bp` that are not whole numbers, 0 or more | plink2 reads a decimal number there (`1.5`, `-1`) |
| `--from-kb`, `--to-mb` and the like, `--autosome`, `--keep`, `--parallel`, `--ld-window*`, every other flag | not ported |
| `--maf 0.01:minor` (a mode) | not ported |
| `--extract range ...`, `bed0`, `bed1`, `intersect` | other kinds of lists |
| `--bfile P vzs` | compressed variant file |
| a `.bim` with a `#CHROM` header line or a `.fam` with a `#FID`/`#IID` header | plink2 then reads the file by its header (the `.pvar`/`.psam` layout) |
| a `.bim` whose first line has five fields | plink2 then reads the whole file without the centimorgan column |
| a `.bed` that is sample-major, or does not start with the bytes of a `.bed` | plink2 turns the first, and reads the second as a `.pgen` file |

Not done and not refused, just absent: plink2's own log (see below); a `selftest` case for
this command (the line `selftest` prints names PLINK 1.9 and is quoted in the documents, so
it was left alone: adding two cases of `tests/key2` is a small change for the coordinator);
a container recipe for the pinned plink2; a memory budget for `ld`.

## The log

plink2's log is not reproduced: it holds the machine, the clock, the memory, a random seed
and the working directory, and it wraps its lines at 79 columns in a way that depends on the
length of the paths. `PREFIX.log` is the program's own: a first line that names the program
and plink2's version, then lines after plink2's wording, each on one line:

```
plink_fast 0.3.0: the LD matrix of plink2 v2.0.0-b.1.4 (--r-unphased)
130 samples (130 founders) loaded from panels/a.fam.
300 variants in panels/a.bim; 200 excluded by --chr, 100 remaining.
--extract: 5 variants remaining.
0 variants removed due to allele frequency threshold(s) (--maf/--max-maf/--mac/--max-mac).
5 variants remaining after main filters.
--r-unphased: Variant IDs written to run.unphased.vcor1.bin.vars .
--r-unphased: Matrix written to run.unphased.vcor1.bin .
```

A stop ends the log with a line `Error: ...` (plink2's wording where it is short, the
program's own elsewhere; never compared) or `plink_fast: ...`. A stop of the command line
(status 8) writes no log. `ld` writes no log, only its table and a line on standard error.

## Exit statuses (plink2's)

| Status | When |
|---|---|
| 0 | done |
| 3 | a file of the fileset, or an `--extract` file, is not there |
| 4 | an `--extract` file cannot be read (a directory) |
| 6 | a malformed file: a `.fam` or `.bim` line with fewer than six fields, an empty line or a `#` line inside, a duplicate sample, no samples, a coordinate that is no number or above 2,147,483,646, a chromosome number above 26, a chromosome in two parts, a `.bed` of the wrong size |
| 7 | every variant excluded by `--chr`; fewer than two founders; a variant file that is not sorted |
| 8 | the command line |
| 13 | no variant left after the filters |
| 2 | refused here (`plink_fast:`) |

The order of plink2's stops, which the program keeps (each line is a case of the key):
the command line and the existence of the `--extract` files (8, 3); the sample file; the
variant file (3, 6), with "all excluded by --chr" (7) and, when a window is asked for, the
sorted check (7); the genotype file (3, 6); `--extract` and `--maf`, then "no variants
remaining" (13); only then the two founders and the sorted check of a run without a window
(7). So a fileset with one founder gives 13 for an empty window and 7 otherwise, and a
damaged `.bed` gives 7 when `--chr` excludes everything and 6 otherwise.

## Oddities of plink2 2.0.0-b.1.4 that were met

No source of this version was at hand (the copy of plink-ng beside the PLINK 1.9 source is
of December 2023, an alpha), so each of these is from running the pinned executable, and
each is a case of the key.

1. **`--extract` with `--from-bp`/`--to-bp` is an error** (status 8, "Multiple variant
   inclusion filters specified") unless `--force-intersect` is given. `--extract` with
   `--chr` alone is taken. [`x_window`, `x_window_forced`]
2. **The sorted check looks only at the chromosomes left by `--chr`**, and ignores variants
   with a negative coordinate. A fileset with one chromosome out of order runs for the
   others. With a window the stop comes before the genotype file is opened, without one
   after "no variants remaining". An `--extract` list that picks variants in ascending
   order from a chromosome that is out of order still stops. Chromosomes need not be in
   ascending order. [`order*`, `chrorder_all`, `negorder_all`]
3. **A chromosome in two parts stops every run** (status 6), also when `--chr` names
   another chromosome. `8`, `chr8`, `CHR8` and `08` are one chromosome. [`split_*`,
   `chrorder_names`]
4. **A coordinate is read up to its last digit**: `12a` is 12 and `1.5e4` is 1 (so such a
   line usually makes the file "not sorted", status 7, instead of malformed); `+100` and
   `0200` are numbers; `-0` is 0 and stays; a negative coordinate leaves the variant out
   without a word on standard error; no digit at all, or more than 2,147,483,646, is
   status 6. [`bad_bim_pos_*`, `negpos_*`]
5. **`--from-bp` and `--to-bp` are decimal numbers**: `1.5`, `1e0`, `-1` are taken by
   plink2. The program takes whole numbers only and refuses the others. A `--to-bp` above
   2^31 is taken. [`w_fraction`, `w_negative`, `w_large_to`]
6. **`--maf` below the smallest normal double is 0**: `--maf 1e-310` removes nothing, while
   `--maf 2.3e-308` removes the monomorphic variants. `--maf` above 0.5 is taken and leaves
   nothing (status 13). A second value is "Invalid --maf mode". [`a_maf_*`]
7. **A sample file with one sample more than the genotype file has room for is taken**
   when the number of bytes per variant is the same (3 samples and 4 both need one byte):
   the fourth sample's genotypes are the padding bits, homozygous for the first allele.
   [`bad_fam_extra_sample`]
8. **Fewer than two founders is status 7**, but only after the filters: an empty window in
   such a fileset is status 13. [`s1_*`, `bad_fam_no_founder*`, `bad_fam_one_founder*`]
9. **A `.bed` with another third byte is read as a `.pgen` file** and stops with a message
   about `PgfiInitPhase1()`. Refused here. [`bad_bed_magic`]
10. **Lines starting with `#` before the first line of a `.bim` or `.fam` are skipped**
    (a comment), and one inside is status 6; `#CHROM` and `#FID` change how the file is
    read. A chromosome name plink2 does not know (`contig7`) is taken without
    `--allow-extra-chr` in this version, with a note. A number above 26 is status 6.
    [`bad_bim_comment`, `bad_fam_comment`, `sex_contig*`, `bad_bim_chr30`]
11. **Trailing empty lines, a last line without a newline, CR LF, more than six fields and
    leading spaces** are all taken in `.bim` and `.fam`. An `--extract` list may hold
    several names on a line. [`bad_bim_*`, `bad_fam_*`, `x_same_line`]
12. **A variant without a call** has frequency 0.5 for `--maf` and stays; its row and
    column are NaN, its own diagonal cell too. A matrix of one such variant is one NaN.
    The NaN is the negative quiet NaN of x86-64: `ffc00000` as a float, `fff8000000000000`
    as a double. [`w_nocall*`, `x_nocall*`, `m_bin*`]
13. **The doubles of `bin` rounded to float are the floats of `bin4`** (checked on the
    key's cases), `square0` is `square` with zeros above the diagonal, `triangle` its rows
    up to the diagonal, for both encodings.

## What goes wrong for users

* **No filter unless `--maf` is given**, in both commands: plink2's default. Monomorphic
  variants are then in the matrix, with NaN rows. `susie_fast ld` filters at 0.01 by
  default.
* **`ref-based` is needed**, and a correlation is then between counts of the first allele
  of the `.bim` file's two (column 5), which plink2 calls ALT for a `.bim`; the sign is the
  same for counts of the other allele of both variants.
* **Sex chromosomes in the panel** are no problem as long as they are filtered out; a run
  over the whole panel is refused.
* **`bin` (doubles) runs on the plain kernel**: about as fast as plink2 on four threads
  (4.8 s against 4.6 s for 8,000 variants of 2,504 samples), not faster. `bin4` was 2 to 10
  times faster than plink2 on the clock on four threads in the runs above (0.9 s against
  4.8 s for the same matrix), on a machine with AVX-512; these are single timings of a
  shared machine, not a benchmark.
* **`--plain` is slow**: every pair is counted on its own (11 s for that matrix).
* **A matrix is p x p**: 8,000 variants are 256 MB as floats. `ld` holds one large region,
  or a few small ones, at a time.
* **Old files stay** when a run stops: a matrix of an earlier run under the same prefix is
  not removed (plink2 does not remove it either).

## Not sure of

* **How plink2 reads the number of `--maf`.** The program reads it as the nearest double.
  If plink2's own reader is off by one unit in the last place for some text, the two
  thresholds differ by that much; the filter compares with a margin of 2^-44, so a variant
  would have to have a frequency within that margin of the threshold without being equal
  to it for the result to differ. Every form tried gave plink2's set (`0.01`, `.01`,
  `1.E-2`, `+00.07`, 19 digits, the frequency of a variant itself), but this is not proven
  for every text.
* **Chromosome names that plink2 knows and the key does not have** (`PAR1`, `M`, lower-case
  `x`): they are treated as not autosomal and refused in a matrix, which is safe, but
  whether plink2 takes two spellings of one of them as one chromosome for its
  split-chromosome check was not tried.
* **A `.fam` line of five fields** stops plink2 (status 6) in every file tried; whether some
  first line makes plink2 read a five-column `.fam`, as it does for a `.bim`, was not
  found out. The program stops as plink2 did in the cases of the key.
* **Other platforms**: `cargo check --release --tests` passes for the three other targets;
  the tests were run on Linux x86-64 only. The new code has no vector instructions and no
  call into the maths library but `sqrt`; file reads are `seek` and `read`.

## For the documents

* README.md and AGENTS.md, "Here": `--r-unphased square bin4 ref-based` of plink2 as
  `plink_fast --r-unphased` and `plink_fast ld`; remove the row "The LD matrix of plink2 as
  a command, for many regions" from "Not here" and add the refusals above. "Which crate
  holds what": `crates/cli` gains `src/ld2.rs` and the key `tests/key2` (297 runs of plink2,
  `validation/plink2/make_cmd_inputs.py` and `make_cmd_key.sh`, `crates/cli/tests/key2.rs`).
  The CI job `keys` leaves `crates/cli` out, and `tests/key2` is outside `crates/`, as
  `tests/key` is.
* "Exit status": the table above. "Things that go wrong": the list above.
* docs/PLINK_NOTES.md: the oddities above. docs/VALIDATION.md: the key and the larger runs.
* susie_fast's AGENTS.md says its `ld` gives the matrix of `plink2 --r-unphased square bin4
  ref-based`; the two commands now write the same bytes for the same window and `--maf`.
* THIRD_PARTY.md: no file of plink2 was followed for this part. The behaviour was taken
  from running the pinned executable; the arithmetic is the crate's, whose notice is there
  already.
* `crates/cli/Cargo.toml` gained two dependencies: `fast_plink2` (the workspace's own
  crate) and `rayon` (already a dependency of `fast_plink2`; `Cargo.lock` gained no
  package).

## Could not finish

* The table and text outputs of `--r-unphased`, and `ref-based` absent.
* A memory budget for `ld` (susie_fast's `--max-memory`).
* A benchmark worth the name; the timings above are single runs.
