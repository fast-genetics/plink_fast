# plink_fast (notes for people, scripts and AI agents)

plink_fast does the LD work on a reference panel that PLINK 1.9 and plink2 do (clumping, LD
matrices and tables, pruning) for many runs at once, with PLINK's numbers.

The command uses `plink_clump_opts_v2`, `plink_ld_v2` and `passes_maf_v2` for the fixes
in [0.4.1](docs/releases/v0.4.1.md). The earlier crate entry points keep their old results.

**State: 0.4.1.** The program runs clumping with its options, the LD reports and LD pruning of
PLINK 1.9, and the LD matrix of plink2 for one run or many regions. What was compared with
PLINK is in `docs/VALIDATION.md`, what was timed in `docs/BENCHMARKS.md` (both from
`validation/public/campaign.py`, on public data; results in `docs/results/`). The parts
added in 0.4.0 (the options of `--clump`, the LD reports beyond `--r square`, pruning, the
plink2 command) have their bundled keys, their held-out reviews and a public campaign
(`validation/public/parts_campaign.py`, 9 December 2026), in which every case gave the
original's files. The first run of the pruning campaign did not: it found an error of PLINK
in `--indep-pairphase` with more than 256 variants in a window, which the program now
reproduces (see "Things that go wrong"). The proposal, its scope and the measurements of step 1 are in
[fast-genetics/skills, issue 67](https://github.com/fast-genetics/skills/issues/67). Read it
before doing anything here.

## What of the original is here, and what is not

plink_fast is not PLINK and will not be all of it. Its scope is LD work on a reference panel.

| Here | As |
|---|---|
| `--clump` of PLINK 1.9 v1.90b7.2 with `--clump-p1`, `--clump-p2`, `--clump-r2`, `--clump-kb`, several files, `--clump-field`, `--clump-snp-field`, `--clump-index-first`, `--clump-replicate`, `--clump-allow-overlap`, `--clump-verbose`, `--clump-best`, `--clump-annotate`, `--keep-allele-order` | `plink_fast --clump`; `plink_fast clump` for many traits (there with `--clump-p1`, `--clump-p2`, `--clump-r2`, `--clump-kb`); the crate `fast_plink_ld` |
| `--r` and `--r2` of PLINK 1.9 as a matrix: `square`, `square0`, `triangle`, with `spaces`, `bin` or `bin4`, with or without `--keep-allele-order` and `--extract` | `plink_fast --r`, `--r2`; the crate `fast_plink_ld` |
| `--r` and `--r2` of PLINK 1.9 as a table: `inter-chr`, `with-freqs`, `in-phase`, `d`, `dprime`, `dprime-signed`, `yes-really`, `--ld-window`, `--ld-window-kb`, `--ld-window-cm`, `--ld-window-r2`, `--ld-snp`, `--ld-snps`, `--ld-snp-list` | the same command line |
| `--ld A B [hwe-midp]` of PLINK 1.9 | `plink_fast --ld` |
| `--indep-pairwise` and `--indep-pairphase` of PLINK 1.9, window in variants or kb | the same command line; the crate `fast_plink_ld` |
| A PLINK 1 binary fileset as PLINK 1.9 v1.90b7.2 loads it | the crate `fast_plink` |
| The LD matrix of `plink2 --r-unphased ... ref-based` (plink2 2.0.0-b.1.4): `square`, `square0`, `triangle`; `bin4`, `bin`; with `--maf`, `--chr`, `--from-bp`, `--to-bp`, `--extract`, `--force-intersect` | `plink_fast --r-unphased`, and `plink_fast ld` for many regions; the matrix and `--maf` are the crate `fast_plink2` |

| Not here | Why |
|---|---|
| `--clump-range`, `--clump-range-border` | they rest on PLINK's range lists (`plink_set.c`), a port of its own with cases of its own; the program stops |
| A `--clump` file compressed with gzip | not read; decompress it first (see "Things that go wrong") |
| In `plink_fast clump`, the options of `--clump` other than the four thresholds | not offered there so far |
| The `gz` modifier of `--r`/`--r2` | the bytes of PLINK's compressed file are those of its own compressor and of zlib, a port of its own; compress the file afterwards |
| `--indep` (pruning by the variance inflation factor) | it inverts a matrix per window with the LAPACK PLINK was linked to; that needs a shared routine with a key of its own |
| A pruning step above a window counted in variants, on a chromosome with more variants than the window | PLINK writes past its buffers there and has no defined result |
| The combination `--clump --extract`, and filters of PLINK other than `--extract` (`--maf`, `--geno`, `--exclude`, `--chr`, `--keep`, `--remove`, `--make-founders` and the rest) | not ported; the program stops |
| `--clump`, an LD report and pruning in one run | PLINK runs them one after the other; here make two runs |
| `--r-unphased` of plink2 without `ref-based` | plink2 then signs a correlation by the major alleles; its rule for a tie is not ported |
| plink2's text matrix, `zs`, its table of pairs, `inter-chr`, `cols=` | plink2's printing of doubles is not ported |
| `--r2-unphased`, `--r-phased`, `--r2-phased` of plink2 | other statistics |
| Of plink2: `--from-kb` and the like, `--autosome`, `--keep`, `--parallel`, `--ld-window*`, `--maf` with a mode, `--extract range` and its other kinds, `--bfile P vzs`, a `.bim` or `.fam` with a header line, a `.bim` of five columns, a sample-major `.bed`, `.pgen` files | not ported; the program stops |
| plink2's log | it holds the machine, the clock and a seed and wraps by the length of the paths; the log of the plink2 command is the program's own |
| The sex chromosomes | PLINK's and plink2's rules for them are not ported. With PLINK's command line a panel that has them stops the program; with plink2's they may be in the fileset as long as `--chr` or `--extract` leaves them out |
| The rest of PLINK (association tests, quality control, file conversion, PCA and so on) | out of scope: PLINK is fast there already |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of PLINK's LD work is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## Using it

```bash
curl -L -o plink_fast https://github.com/fast-genetics/plink_fast/releases/latest/download/plink_fast-x86_64-linux
chmod +x plink_fast && ./plink_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on Apple silicon, Windows x86-64): no binary is released;
build from source with `cargo build --release` and run `target/release/plink_fast selftest`.
Containers: `ghcr.io/fast-genetics/plink_fast:X.Y.Z` (Docker) and
`plink_fast-X.Y.Z-x86_64.sif` on the release page. `selftest` runs thirteen cases of the
bundled keys (clumping with one file and with two, `--r square`, an LD matrix, table and
`--ld`, both kinds of pruning, one matrix of plink2) on the plain path, on one thread and on
four, compares every byte with the original's, prints
`... selftest: 39 runs, 78 files, every byte as PLINK v1.90b7.2 and plink2 v2.0.0-b.1.4 wrote it: ok`
and exits 0, or prints `selftest FAILED:` with the file and line that differ and exits 1.

```bash
plink_fast --bfile panel --clump gwas.txt --clump-p1 5e-8 --clump-r2 0.1 --clump-kb 10000 --out run
plink_fast --bfile panel --clump a.txt,b.txt --clump-p2 0.05 --clump-field P PVAL --clump-verbose --out run
plink_fast clump --bfile panel --in traits.tsv --clump-p1 1 --clump-r2 0.1 --clump-kb 10000 --out run
plink_fast --bfile panel --extract ids.txt --r square --keep-allele-order --out run
plink_fast --bfile panel --r2 dprime with-freqs --ld-window 100 --ld-window-kb 500 --ld-window-r2 0 --out run
plink_fast --bfile panel --ld rs1 rs2 --out run
plink_fast --bfile panel --indep-pairwise 50 5 0.2 --out run
plink_fast --bfile panel --chr 1 --from-bp 109100000 --to-bp 109500000 --maf 0.01 \
           --r-unphased square bin4 ref-based --out run
plink_fast ld --bfile 'panel/chr{chr}' --regions regions.tsv --maf 0.01 --out run --threads 8
```

* **PLINK's command line.** Every command below writes `PREFIX.log` and ends with PLINK's
  exit status; the files are PLINK 1.9's byte for byte. The log is PLINK's log from the line
  after its list of options on, without the lines that depend on the machine or the clock and
  without the lines of steps plink_fast does not make (the `.nosex` file, the pass over all
  genotypes for allele frequencies and the genotyping rate, the reading of phenotypes) and
  without PLINK's empty lines; what is left is PLINK's, byte for byte. This also holds for the
  report of `--ld`, which is in the log: its lines and numbers are PLINK's, the empty lines
  between them are not written. A `.nosex` file is not written.
* **`--clump FILE`** (columns `SNP` and `P`) with `--clump-p1`, `--clump-r2`, `--clump-kb`
  (PLINK's defaults: 0.0001, 0.5, 250) writes `PREFIX.clumped`. Further: several files
  (`a.txt,b.txt` or `a.txt b.txt`: one clumping of all their lines, with the F column and
  `name(n)` in SP2); `--clump-p2` (0.01, the threshold of SP2); `--clump-field` and
  `--clump-snp-field` with several names separated by spaces (the first that a header has is
  used); `--clump-index-first` (index variants from the first file only);
  `--clump-replicate` (only clumps with a line of another file than the index variant's);
  `--clump-allow-overlap`; `--clump-verbose` (the long form of `.clumped`); `--clump-best`
  (also `PREFIX.clumped.best`, the best proxy of each index variant); `--clump-annotate A,B`
  (with `--clump-verbose` or `--clump-best`). With `--keep-allele-order`, PLINK keeps the alleles in
  file order, which can change clump membership and the best proxy.
  One file with the three thresholds alone takes
  the route released before, with its fast path; anything else forms the clumps on one
  thread in PLINK's order and is as fast as `--plain`, not faster.
* **`clump`: many traits.** `--in TABLE` is tab-separated with a header and the columns `id`,
  `rsid`, `pval` (other names: `--id-col`, `--snp-col`, `--p-col`). A selected column must occur
  exactly once in the header. Each value of `id` is
  clumped as PLINK clumps a file of its rows, and the panel is read once. P-values are passed
  on as they are written. Takes `--clump-p1`, `--clump-p2`, `--clump-r2`, `--clump-kb`. Writes
  `PREFIX.clumped.tsv` (`id` and the columns of PLINK's file)
  and `PREFIX.traits.tsv` (rows, PLINK's status, clumps, warnings); `--plink-files DIR` adds
  PLINK's own file per trait. Exit status 1 when PLINK stops on some trait; the message of
  such a trait in `PREFIX.traits.tsv` is PLINK's, with `<id>.txt` as the name of its file.
  Traits are written in the order of their first row.
* **The LD matrix: `--r` or `--r2` with `square`, `square0` or `triangle`** writes
  `PREFIX.ld` (tabs; `spaces` for spaces) or, with `bin` (doubles) or `bin4` (floats),
  `PREFIX.ld.bin` without a header; `bin` or `bin4` alone means `square`. Of all variants, or
  of those of `--extract FILE`, founders only. With `--keep-allele-order` the sign of r is
  that of the `.bim` file's alleles; without it, of each variant's rarer allele.
* **The LD table: `--r` or `--r2` without a shape** writes `PREFIX.ld` with PLINK's columns
  (`CHR_A BP_A SNP_A CHR_B BP_B SNP_B R` or `R2`, and `MAF_A`, `MAF_B` with `with-freqs`,
  `PHASE` with `in-phase`, `D` or `DP` with `d`, `dprime` or `dprime-signed`). Pairs: the
  second variant among the next `--ld-window` - 1 (default 10) kept variants of the
  chromosome, at most `--ld-window-kb` (1000) apart and, if given, `--ld-window-cm`, and with
  r2 of at least `--ld-window-r2` (0.2; 0 for every pair). `inter-chr`: every pair, no
  windows. `--ld-snp ID`, `--ld-snps ID[-ID2][,ID...]` or `--ld-snp-list FILE`: only rows
  whose first variant is listed, paired with the variants on both sides of it. `yes-really`
  as in PLINK. The modifiers follow `--r` or `--r2` directly.
* **`--ld A B [hwe-midp]`** writes PLINK's lines on the two variants (haplotype frequencies,
  R-sq, D', every solution of the cubic) to the log, and no other file. It can stand in one
  run with `--r` or `--r2`.
* **Pruning: `--indep-pairwise W S T` and `--indep-pairphase W S T`** (window of W variants,
  or `Wkb` or `W kb` for kilobases; step S; threshold T of r2) write `PREFIX.prune.in` and
  `PREFIX.prune.out`. `--extract FILE` gives the variants to start from;
  `--keep-allele-order` can change the lists, including for `--indep-pairphase`
  (see `prune_big_pp_default_order` in the key). Chromosomes run side by
  side on the threads.
* **plink2's command line: `--r-unphased`** with `ref-based` and `bin4` (floats) or `bin`
  (doubles), `square` (the default shape), `square0` or `triangle`, writes
  `PREFIX.unphased.vcor1.bin` and `PREFIX.unphased.vcor1.bin.vars` (the names of its
  variants), plink2's files byte for byte, and ends with plink2's exit status. Without
  `--out` the prefix is `plink2`. Filters: `--maf M` (none unless given; `--maf` alone is
  0.01), `--chr C` (autosomes; lists and ranges), `--from-bp A` and `--to-bp B` (whole
  numbers, both ends in the window, with one chromosome in `--chr`), `--extract FILE...`,
  and `--force-intersect` for `--extract` with a window. In both plink2 commands, an ID
  list can be plain text or Zstandard. Decompress gzip lists first.
  The matrix is of every pair of the
  variants left, in the order of the variant file, of the founders. `PREFIX.log` is a log of
  this program, not plink2's.
* **`ld`: many regions.** `--regions TABLE` is tab-separated with a header and the columns
  `region_id` (unique, usable in a file name), `chr`, `start`, `end` (whole numbers, both
  ends in the region); other columns are ignored. For every region it writes
  `PREFIX.ld/<region_id>.unphased.vcor1.bin` and `.vars`, the bytes plink2 writes with
  `--chr CHR --from-bp START --to-bp END [--maf M] --r-unphased square bin4 ref-based`, and
  one row of `PREFIX.regions.tsv`: `region_id`, `chr`, `start`, `end`, `status` (plink2's for
  that run), `n_window` (variants in the window, after `--extract`), `n_variants` (after
  `--maf`: the order of the matrix), `seconds`, `message`. Takes `--maf` and `--extract`. The
  panel is read once; `{chr}` in `--bfile` is one fileset per chromosome (the bare number, 1
  to 22). No log is written. Regions of at most 4,000 variants run side by side, larger ones
  one after the other; there is no `--max-memory`. The matrix file is what `susie_fast ld`
  writes as `.ld.f32` for the same window and `--maf`.
* `--threads N` (default all) and `--plain` (the original's own steps on one thread) change
  nothing that is written.
* An option that is not listed in `plink_fast --help` stops the program with status 2.
* The panel is a PLINK 1 binary fileset, sorted by position, autosomes only (for the plink2
  command: autosomes among the variants left by the filters).

Do not: expect `--clump-range`, a gzip-compressed `--clump` file, the `gz` modifier,
`--indep`, a filter other than `--extract` with PLINK's command line, plink2's text matrix or
table of pairs, or `--r-unphased` without `ref-based`. Do not put a modifier of `--r`/`--r2`
after another flag, or `--clump`, an LD report and pruning in one run. Do not take the R2 of
`--r2 dprime` for the R2 of `--r2` (see "Things that go wrong"). There is one mode: the
original's result. mr_fast's corrections to clumping (p-values below the smallest double, a
trait with one row) are in mr_fast, not here.

## Exit status, messages, files

* With PLINK's command line: PLINK's exit status (0 done; 2 a file that cannot be opened; 3 a
  malformed input: no column of a name asked for, a duplicate column header, a negative
  p-value, a name twice in the `.bim` file where PLINK needs unique names, an unreadable
  centimorgan, too few variants for pruning; 5 a bad command line: an option out of range,
  given twice, without its value or with one too many, a combination PLINK refuses, and the
  errors of the reports themselves, such as a `--ld` name that is not found or an unsorted
  `.bim` for a windowed report or for pruning; 7 a file that cannot be read, such as a
  directory; 10 nothing asked for; 12 nothing left to do, as for an `--extract` list with no
  variant of the panel), with PLINK's message. Status 0 also where PLINK warns and skips: no
  significant clump, fewer than two founders for a report or for pruning. Where PLINK stops
  before it opens its log (an option given twice, a wrong `--out`), no log is written here
  either. 2 also for what PLINK takes and this program does not (see "Not here"; also a
  `.bed` file that is sample-major or in one of the layouts older than PLINK 1.00, which
  PLINK converts first, and the few inputs on which PLINK's own result is not defined); the message then starts with `plink_fast:`.
* With plink2's command line (`--r-unphased`): plink2's exit status (0 done; 3 a file of the
  fileset or an `--extract` file is not there; 4 an `--extract` file cannot be read; 6 a
  malformed file; 7 input that does not fit: every variant excluded by `--chr`, fewer than
  two founders, a variant file that is not sorted; 8 the command line; 13 no variant left
  after the filters, 14 an error decompressing a Zstandard list), in plink2's order of stops. The message is in the program's wording
  (plink2's where it is short), as `Error: ...` at the end of the log; plink2's text is not
  reproduced. A stop during command-line checks, including a missing `--extract` file, writes no log. 2 with `plink_fast:` for what is not
  ported.
* `clump`: 0, or 1 when PLINK stops on some trait; `PREFIX.traits.tsv` has the status and
  the message of each trait. 2 for a bad command line or table.
* `ld`: 0, or 1 when plink2 stops on some region; `PREFIX.regions.tsv` has the status and
  message of each (0; 13 no variant; 7 the chromosome is not in the panel or its part of the
  variant file is not sorted; 3 or 6 the fileset, 3 also for a chromosome without a fileset
  with `{chr}`; 2 for a chromosome that is not an autosome). 2 for a bad command line or
  table (an end below its start, a number that is not whole, an id twice, a missing column).
* The log goes to standard error and to `PREFIX.log`. PLINK's warnings are in it, word for
  word. A file of an earlier run under the same prefix is not removed when a run stops.

## Things that go wrong

* **P-values stored as 0** (below 4.9e-324, or text such as `1e-400`): PLINK reads them as 0,
  keeps the variants, and takes these tied variants as index variants in the order of the
  panel, not by strength. plink_fast does the same; nothing here corrects it. No command
  other than `--clump` and `clump` reads a p-value. mr_fast's `clump` orders such variants by
  beta and standard error instead. The whole list: `docs/PLINK_NOTES.md`; tests: the cases
  `clump_zero_p`, `clump_zero_p_wide` and `clump_ties` of the key.
* **A list for `--extract` with bytes outside ASCII** (a UTF-8 byte order mark at its start, a
  name with an accented letter): PLINK ends a name at every such byte, so the first name of a
  list with a byte order mark is found all the same, and a name with such a letter never is.
  plink_fast does the same from 0.3.0 on; up to 0.2.1 it lost the first name after a byte
  order mark without a word. In a table for `--clump` such bytes are part of a name, in PLINK
  and here [`ld_bom`, `ld_high_byte`, `clump_bom`, `clump_high_byte` of the key]. plink2 takes
  a byte order mark as part of the first name of its list, which is then not found.
* **Variant names** must equal the panel's; a name that is not there is left out with
  PLINK's warning, and a trait with none in the panel has no clumps and no file.
* **`--clump-p2` below `--clump-p1`** is an error in PLINK and here (`--clump-p1 1
  --clump-p2 0.05`); the default of 0.01 is not checked.
* **`--clump-field P,PVAL` is one name.** Separate names with spaces. `--clump a.txt, b.txt`
  (a space after the comma) drops every file after it without a message; the same file twice
  counts every line twice; a variant on two lines stands twice in SP2.
* **`--clump-best` changes TOTAL and the S columns of `.clumped`**, because it loads every
  line with p up to 1. With two files it needs `--clump-index-first`; with three it does not
  run.
* **A `--clump` file compressed with gzip.** PLINK reads it. With any of the further options
  plink_fast stops with a `plink_fast:` message; with one file and the three thresholds
  alone it reads the compressed bytes as text and ends with PLINK's error for a file without
  a `SNP` column. Decompress first.
* **`--ld-window-r2` is 0.2 by default, with `--r` too**: a table leaves out every pair with
  r2 below 0.2 (with `--r`: |r| below 0.447) without a word. Give `--ld-window-r2 0` for all
  pairs. `--ld-window-kb` does not lift `--ld-window` (10 variants): give both.
* **Table mode has two different r.** Without `d`, `dprime` or `dprime-signed` the R or R2
  is the correlation of allele counts, the number of the matrix. With one of them it comes
  from the haplotype frequencies of the EM estimate, the one `--clump` uses. `--ld` prints a
  third: every solution in range, not the most likely. All three are PLINK's.
* **Without `--keep-allele-order` the sign follows the minor allele**: PLINK makes A1 the
  rarer allele among the founders of this panel before an LD report, which changes the sign
  of r, `in-phase`, the haplotypes of `--ld` and the frequencies of `with-freqs`.
* **A modifier after another flag** (`--r2 --ld-window-r2 0 dprime`) belongs to that flag
  and is PLINK's error for it.
* **`--ld-snps` and `--ld-snp-list` need unique variant names** in the panel
  ("Duplicate ID", status 3); `--ld-snp`, the plain table and the matrix do not.
* **`--ld-window-cm 0`** is refused (status 2) on a fileset where a chromosome starts with a
  centimorgan of 0 followed by a larger one: PLINK's search for the window then runs on a
  column it takes as unsorted, and stops with "File read failure" or finishes depending on
  the variants kept. Give a window above 0, or leave the option out.
* **`--chr` of the plink2 command line takes the autosomes 1 to 22.** Another name is refused
  (status 2), where plink2 would say that no variant is left (status 7).
* **A pruning step above the window** (counted in variants) is refused on a chromosome with
  more variants than the window: PLINK overruns its buffers there (it crashed or wrote lists
  that follow from what lay behind them). A step above 1 with a kb window is allowed and
  warned about, as in PLINK.
* **Pruning with filters.** Lists differ from PLINK's when PLINK was run with `--maf`,
  `--geno` or another filter this program does not have. Which of a pair goes is decided by
  the founders' allele frequencies; with fewer than two founders nothing is pruned. Variants
  of chromosome 0 are in neither list.
* **The plink2 command has no `--maf` filter unless `--maf` is given**, as plink2:
  monomorphic variants are then in the matrix with NaN rows. `susie_fast ld` filters at 0.01
  by default. A variant without a single call stays under any `--maf`, and its row is NaN.
* **`--extract` with `--from-bp` or `--to-bp`** is an error in plink2 (status 8) unless
  `--force-intersect` is given, and here.
* **`ref-based`**: the correlation is between counts of the first allele of the `.bim`
  file's two (column 5).
* **`--from-bp 1.5` or `-1`**: plink2 takes them, the program refuses them.
* **Memory.** Clumping: about PLINK's on a panel of 503 people, 0.4 to 0.5 GB with 8.55
  million variants (far more than PLINK's with many samples, see below). A
  PLINK 1.9 matrix or table is held in memory before it is written (a matrix is 8 or 16
  bytes per pair in text, 4 or 8 in binary; a table with `inter-chr` and `--ld-window-r2 0`
  is as large). A plink2 matrix needs about 8 bytes x p^2 while it is made (8,000 variants:
  256 MB as floats on disk).
* **"PLINK 1.9" is v1.90b7.2 here.** PLINK 1.9 has left beta since (v1.9.0 to v1.9.2,
  December 2026), and that is what a user downloads today. v1.9.1 changed
  `--clump-replicate` and `--clump-best` to follow PLINK's documentation, so with those two
  options a newer PLINK 1.9 can write other files than plink_fast. The other parts were not
  compared with the newer versions. Tell the user which version a result matches.
* **A small panel or a single trait**: PLINK takes a fraction of a second; little is gained.
* **Where it is not faster.** The LD reports and pruning on one thread cost about what
  PLINK's cost; pruning gains from threads by chromosome, so one chromosome alone gains
  nothing. `bin` of the plink2 command (doubles) runs on the plain kernel, about as fast as
  plink2. `--plain` is slower than PLINK for the reports and pruning (1.2 to 4.6 times).
  Measured on the public panel (`docs/BENCHMARKS.md`), the original is as fast or faster
  for: the LD table with `with-freqs` and `--ld-window-r2 0` (PLINK needs two thirds of the
  CPU time) and with `d in-phase`; the default table and matrices of 4,000 variants (the
  same cost); `--indep-pairwise` with a window of 500 kb on one thread; one plink2 matrix
  from a whole panel, on the clock; a plink2 matrix of 8,000 variants or more on four
  threads; `bin` at 4,000 variants. PLINK prunes 8.55 million variants with
  `--indep-pairwise 50 5 0.2` in 5 CPU seconds: for one pruning use whichever is at hand.
* **`--indep-pairphase` with more than 256 variants in a window is wrong in PLINK, and the
  same here.** PLINK clears bits past the end of an array of flags and so overwrites the
  genotype totals of the first variants of the window; pairs are then pruned by tables that
  hold numbers such as 4,294,967,268. The program reproduces this, bit for bit, because
  there is one mode, the original's result. On the public panel `--indep-pairphase 200 kb
  1 0.5` gives lists that differ from the method's on 12 of 22 chromosomes, by 2 to 26
  names; with `500 1 0.2` on 3,000 variants PLINK keeps 82 where the method keeps 507.
  With a kb window the result of a chromosome also depends on the other chromosomes of
  the fileset. Tell the user: for `--indep-pairphase` keep the window at 256 variants or
  fewer (for a kb window: fewer than 257 variants within it anywhere), or use
  `--indep-pairwise`, which does not have the error (`docs/PLINK_NOTES.md`, "Pruning").
* **Many samples.** Clumping holds the whole `.bed` file: 1.09 GB for 30,000 simulated
  samples and 100,000 variants, where PLINK needs about 20 MB, and from 8,000 samples PLINK
  clumps one trait in less CPU time (1.74 s against 2.46 s at 30,000). The gain of clumping
  is the loading of a panel of many variants and many traits in one run.
* **The LD matrix of plink2** (`fast_plink2`) gains little from threads: plink2 is faster on
  the clock on four threads for large matrices (issue 67).

## Build and test

```bash
./build.sh                 # cargo build --release, copies bin/plink_fast, runs selftest
cargo test --release      # every answer key, every bit; also `cargo test` (the test profile)
./examples/run.sh          # the example, compared with PLINK's stored output
```

The pinned PLINK 1.9 is in `container/original/plink_original.def` (the authors' executable,
checked by its SHA-256), the pinned plink2 in `container/original/plink2_original.def` (the
bioconda package and the two libraries it needs, each checked by its SHA-256; written from
the list of packages that was used, not built yet). `validation/clumpopt/compare_random.py`
runs PLINK and plink_fast on random `--clump` files and options (it needs PLINK). The public
campaign is `validation/public/campaign.py` and, for the parts added after 0.3.0,
`validation/public/parts_campaign.py` (one part per call; `validation/synthetic/scaling.py`
runs the simulated cohorts, `validation/bench_report.py` makes the tables and charts of
`docs/BENCHMARKS.md` from the result tables); the held-out review is in `validation/heldout/`
and `docs/VALIDATION.md`.

CI (`.github/workflows/ci.yml`) runs both on every pull request and on `main`, on Linux
x86-64. Linux arm64, macOS on Apple silicon and Windows x86-64 run before a release and when
the workflow is started by hand (`gh workflow run ci.yml --ref <branch>`): every bit on every
one, or no release is made. Other tools take the crates from here, so this repository tests
them on all four platforms, as fast_core did and as the port-tool skill asks of a repository
that other tools depend on. 0.2.1 was released without those jobs (they were removed for
that one version and put back after it); its crates are those of 0.2.0, which ran on all four.

## Which crate holds what

| Crate | Holds | Its answer key |
|---|---|---|
| `crates/plink` (`fast_plink`) | a PLINK 1 fileset as PLINK 1.9 loads it; PLINK's numbers and log lines | `tests/fixtures/panel_key`, from PLINK 1.9 itself (`validation/panel/make_key.py`); `tests/panel.rs` compares the plain and the fast loader |
| `crates/ld` (`fast_plink_ld`) | PLINK 1.9 `--clump` (`clump`, `phase`) and `--r square` (`ldmat`; the routines named `_v2` read the `--extract` list as PLINK does, the ones without it are those released up to 0.2.1 and differ for bytes outside ASCII), each with a plain path and a fast one; `order`, an order a caller may impose on the index candidates; `clump_opts`, the options of `--clump` and several files, beside the released `clump`, which is unchanged (one path, the clumps formed on one thread); `ldrep`, the matrices in every shape and encoding and the LD table; `twolocus`, `--ld`; `prune`, `--indep-pairwise` and `--indep-pairphase` (`Plain` and `Fast`) | the program's key, and mr_fast's key, which runs the released routines |
| `crates/cli` (`plink_fast`) | the program: PLINK's command line (`main.rs`; `ldtab.rs`, the command line of the LD reports with PLINK's checks and messages), `clump` for many traits, and plink2's command line with `ld` for many regions (`ld2.rs`: the fileset as plink2 loads it, plink2's filters and stops in its order, the shapes and encodings) | `tests/key`: 986 runs of PLINK 1.9 (`cases.tsv`: 86 of `--clump` and `--r square`, 235 `co_*` of the options of `--clump`, 396 `ldt_*` of the LD reports, 261 `prune_*`, 4 `usage_extract_*`, 4 allele-order clump checks), made by `validation/key/make_inputs.py` and `make_key.sh`; `crates/cli/tests/key.rs` runs each on the plain path, on one thread and on four; `tests/clump_opts.rs` and `tests/prune.rs` hold the new routines to the released one, the refusals, and the counts without the population-count instruction. `tests/key2`: 316 runs of plink2 2.0.0-b.1.4 (`cases.tsv`, `cases_regions.tsv`), made by `validation/plink2/make_cmd_inputs.py` and `make_cmd_key.sh`; `crates/cli/tests/key2.rs` runs each three ways and `ld` against the single runs |
| `crates/plink2` (`fast_plink2`) | the LD matrix of `plink2 --r-unphased` and its `--maf` filter, from 2-bit genotype rows | `tests/fixtures`, from plink2 2.0.0-b.1.4 (`validation/plink2/make_key.sh`); every level of vector instructions against it |

## Rules for a change

* **A new case of the program's key** is a line in `tests/key/cases.tsv` (options after
  `--bfile panel/panel`, or `!` and a whole command line; and, for a new input or fileset,
  a line in `validation/key/make_inputs.py`), then `PLINK=/path/to/plink bash
  validation/key/make_key.sh` with the pinned PLINK 1.9. Nothing in `tests/key/expected` is
  edited by hand. The filesets are in `tests/key/panel` and, for pruning, `tests/key/prune`:
  the tests link only `inputs`, `panel` and `prune` into the directory a case runs in.
* **A new case of the plink2 command** is a line in `tests/key2/cases.tsv` (`name`, `port`:
  `same` or `refused`, the whole command line; a new fileset or list in
  `validation/plink2/make_cmd_inputs.py`), then `PLINK2=/path/to/plink2 bash
  validation/plink2/make_cmd_key.sh` with the pinned plink2 (`THREADS=n` makes it with
  another number of threads: the files must come out the same). Nothing in
  `tests/key2/expected` is edited by hand.
* **What the original leaves undefined is refused, not guessed**: where PLINK reads or writes
  outside its arrays (a pruning step above the window, a centimorgan window that walks
  backwards, a `--ld-snps` range compared past the end of a name), the program stops with a
  `plink_fast:` message and status 2, and a test holds the refusal. One overrun is
  reproduced instead: the bits `--indep-pairphase` clears past its flags fall into PLINK's
  own next array, the same way in every run, and refusing it would refuse every window of
  more than 256 variants.
* **An error of PLINK or plink2 that is found** is written down in `docs/PLINK_NOTES.md`
  and marked in its table "What is reported to PLINK's maintainers" (report it or not, and
  why), by the rule of the `port-tool` skill, step 7; no agent files a report on its own.
* **A released routine of the crates never changes a bit.** Tools pin them by tag. A fix,
  a faster kernel with other bytes, or another version of PLINK is a new routine beside the
  old one, with its own key. A faster path with the same bytes is tested against the plain one.
* **Rewriting a released routine** is allowed only with a test, in the same pull request,
  that runs the old form and the new one on fresh random inputs and compares every byte; the
  old form stays in the tests as the reference, and the release notes name the test. The
  tools rest on this: they raise their pin on the strength of their bundled key alone
  ([CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin)).
* **A key file of a crate that a release holds may gain lines and never loses or changes
  one.** CI (`keys` in `ci.yml`) compares every file under `crates/*/tests` that is not a
  script, the program's own (`crates/cli`) left out, with the last release. `tests/key` and
  `tests/key2` are outside `crates/` and are the program's.
* **After a release**, CI (`bump` in `ci.yml`) opens a pull request in every repository of
  the organisation that pins an older tag (the workflow `bump-dependents` of
  fast-genetics/.github). It needs the organisation's secret `BUMP_TOKEN`; without it the job
  says so and does nothing. The pin of fast_core here is raised the same way, by the pull
  request that a release of fast_core opens.
* The order of floating-point operations is part of the result. Nothing calls the platform's
  maths library; a function that is needed comes from fast_core's `fast_libm`.
* The crates hand on no type of fast_core, so a tool can take them at any tag of either.
* No code that only one architecture can run without a portable path beside it.
* **Releasing:** raise the version in `Cargo.toml` and write `docs/releases/vX.Y.Z.md` in the
  pull request. When it is merged and every test has passed on `main` on all four platforms,
  CI tags the merge commit and publishes the release. Nobody makes a tag by hand. The same run builds
  the Linux x86-64 binary and the Apptainer image, runs `selftest` in both, attaches them to
  the release with their checksums, and pushes the Docker image
  `ghcr.io/fast-genetics/plink_fast`. Started by hand it builds and tests all of it and
  publishes nothing: do that on the branch before merging a pull request that raises the version.
* Known and open: the LD kernel gains little from threads (measured in issue 67: plink2 is
  faster on four threads for large matrices).

## What must never be written here

This repository is to be public with its whole history: every commit of every branch, commit
messages, branch names, release files, CI logs, and the text of issues, pull requests and
their comments. Before every commit, push, issue, pull request and comment, read what you are
about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, its file layout. Write "a private production run".
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. If you are not sure whether something may be said, do not write it and ask
the person who directs the work.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
