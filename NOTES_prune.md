# Notes of the part "prune": LD pruning (`--indep-pairwise`, `--indep-pairphase`)

What the README, AGENTS.md, the documents and THIRD_PARTY.md should say about this part.
Original: PLINK 1.9 v1.90b7.2 64-bit (11 Dec 2023). Line numbers are those of the source of
that version.

## What is ported

| PLINK | Here | Files written |
|---|---|---|
| `--indep-pairwise <window>['kb'] <step> <r^2>` | the same command line | `PREFIX.prune.in`, `PREFIX.prune.out`, `PREFIX.log` |
| `--indep-pairphase <window>['kb'] <step> <r^2>` | the same command line | the same |

The two lists, the log (with the `keep` filter of `validation/key/make_key.sh`, unchanged)
and the exit status are PLINK's, byte for byte, on the plain path (`--plain`), on one thread
and on several.

Code: `crates/ld/src/prune.rs` (new). `parse_params` reads the parameters as `plink.c` does,
`plink_indep` is the whole run, `walk` is the window walk of `ld_prune()` and
`indep_pairphase()` (one function for both, over a trait `Source` that loads a variant and
gives the r2 of two). `Plain` follows PLINK step by step (one variant read and decoded at a
time, every count made in full); `Fast` reads variants in stretches of 512, takes counts
from the totals of a variant where no call is missing, and runs the chromosomes side by side
with `--threads` (largest first). Both write the same bytes; the key runs every case three
ways.

Small edits elsewhere: `crates/ld/src/lib.rs` (`pub mod prune;`), `crates/plink/src/panel.rs`
(one new method, `Panel::has_chromosome`), `crates/cli/src/main.rs` (the two flags, the
refusal of `--indep`, the help text), `crates/cli/tests/key.rs` (the directory `prune` of the
key is linked beside `inputs` and `panel`), `validation/key/make_inputs.py` (appended
`prune_filesets()`), `tests/key/cases.tsv` (appended cases). No released function changed.

## The options

* `--indep-pairwise W S T`, `--indep-pairphase W S T`: window of W variants, step S, threshold T.
* `Wkb` (suffix `kb` in either case, on a text longer than two characters) or the four
  parameter form `W kb S T`: the window is W kilobases.
* `--extract FILE`: the variants pruning starts from (the reader of `--r square`).
* `--keep-allele-order`: changes nothing in the lists but is accepted. (Without it PLINK
  makes the major allele A2. The r2 does not depend on that and the minor allele frequency
  does not either; the key has cases with and without.)
* `--threads N`, `--plain`: as everywhere.

Not accepted together with `--clump` or `--r` (PLINK would run both; here: status 2, a line
starting with `plink_fast:`; make two runs).

## What stays out, and why

* **`--indep`** (pruning by the variance inflation factor): refused with
  `plink_fast: --indep (pruning by the variance inflation factor) is not available here; ...`,
  status 2. It inverts the correlation matrix of every window with LAPACK (`dgetrf`,
  `dgetri` of the library PLINK was linked to); bit for bit that needs those routines in the
  order of that library, which is a shared routine with a key of its own, not a cheap
  addition. The window walk is the one ported here, so only the inversion is missing.
* **Sex chromosomes** (X, Y, XY, MT in the `.bim` file): refused by the panel reader as for
  the other commands (`plink_fast: not ported: a panel with variants on chromosome 23 ...`).
  PLINK treats X by its own rule in `ld_prune` (`is_x`, `weighted_x`, haploid genotypes).
* **A step above a window counted in variants, on a chromosome with more variants than the
  window holds**: refused with `plink_fast: not ported: a step size above the window size
  ...`, status 2 (see the first oddity). When no chromosome has more variants than the
  window, the run is PLINK's and is in the key.
* **`--maf`, `--geno`, `--exclude`, `--chr`, `--keep`, `--remove`, `--make-founders` and
  every other filter**: not options of this program (status 2, as before).
* **PLINK's "Out of memory"** for a very large window in variants: PLINK reserves window x
  founders of workspace before it starts, and whether that fits depends on the machine. Not
  reproduced; this program takes memory for the variants in the window only.
* **`selftest`**: no pruning case was added to the compiled-in cases (`SELF_CASES` and
  `SELF_FILES` of `main.rs` are fixed-size arrays shared by the parts; left to the
  coordinator). Suggested: `prune_a_r02` and `prune_a_phase_r02` with `prune/a.*`.

## The method, as PLINK has it

* Founders only. Genotypes -1, 0, 1 (missing 0). Pairwise r2 with no missing call at either
  variant: `cov12 = (double)(dot * (int64)n) - sum_i * sum_j; r2 = cov12 * cov12 *
  (recip_i * recip_j)` with `recip = 1 / (ssq * n - sum^2)` (plink_ld.c:1021-1024). Else from
  five sums over the founders called at both: `cov12 = dp0 * nm - dp1 * dp2; r2 = cov12^2 /
  ((dp3 * nm + dp1^2) * (dp4 * nm + dp2^2))` with the division made as one reciprocal
  (1026-1047).
* A pair is pruned when `r2 > T * (1 + SMALL_EPSILON)`, SMALL_EPSILON = 2^-44
  (plink_ld.c:894, 10436). Reproduced as that product in double.
* Of a pair the earlier variant is removed if `maf(earlier) < (1 - SMALL_EPSILON) *
  maf(later)`, else the later (plink_ld.c:1062). The frequency is that of
  `calc_freqs_and_hwe` over the founders with a call: `(2 hh + lh) / (2 (ll + lh + hh))`,
  0.5 when no founder has a call; without `--keep-allele-order` a frequency below 0.5
  becomes `1.0 - freq` (plink_filter.c:2290-2300); `get_maf` is `freq <= 0.5 ? freq : 1.0 -
  freq`. The subtraction is part of the result: `1.0 - (1.0 - f)` is not always `f`.
* `--indep-pairphase`: the r2 of the haplotype frequencies of the EM estimate
  (`em_phase_hethet`), from the 3 x 3 table of the pair; the code of
  `crates/ld/src/phase.rs` is called.
* A variant is removed as it is loaded if it has no variance among the founders with a call
  (pairwise), or no heterozygote and one homozygous class empty (pairphase).
* Chromosomes are walked in the order of the `.bim` file (the "Pruned ..." lines) and the
  lists are written by chromosome code, ascending.

## PLINK's oddities and errors (each reproduced unless it says otherwise)

1. **A step above the window overruns PLINK's buffers.** The window buffers hold
   `window_max = ld_window_size` variants (plink_ld.c:917, 10528), and each advance loads
   `ld_window_incr` more without a bound (the loop at plink_ld.c:1284-1300). With
   `--indep-pairwise 2 40 0.2` on the fileset `prune/a` of the key PLINK ends with a
   segmentation fault (run three times); with step 25 on a window of 20 it wrote lists, which
   follow from what lay behind the buffers. Not reproduced: refused, see above.
2. **A window of one variant is never loaded.** The first window of a chromosome is examined
   only when it holds more than one variant, so the only variant of a chromosome is kept
   even when it has no variance or no call at all (cases `prune_var1_*`, the last chromosome
   of `prune/a`).
3. **Chromosome 0.** Its variants are left out of both lists, and the log says
   `--indep-pairwise: Ignoring N chromosome 0 variants.` whenever the `.bim` file has
   chromosome 0 at all, also `Ignoring 0 chromosome 0 variants.` when `--extract` or a
   negative position removed them all (plink_ld.c:864; cases `prune_a_extract_*`,
   `prune_negative_*`). `Pruning complete.  X of N variants removed.` counts N without them.
4. **The kb window in 32 bits.** The test is `pos[k] <= pos[start] + 1000 * W` in unsigned
   32-bit arithmetic (plink_ld.c:1271), so a window above about 4.29 million kb wraps and
   becomes short (cases with large kb windows in the key).
5. **`--indep-pairwise 1 S T` is an error, `1 kb S T` is not** (plink.c:7570: a window of 1
   is refused only with three parameters), and `1kb` is refused too, although `1 kb` runs.
6. **The numbers of the command line.** The window is read up to the first character that
   is not a digit: `50abc` is 50, `2.5` is 2, `5e1` is 5 (plink.c:7569, `scan_posint_defcap`).
   The step must be a whole number through its end (`5x`, `2.5` are errors). The threshold
   is read by `scan_doublex`; the test is `!(x < 0) && !(x >= 1)` negated, so `nan` passes
   and nothing is ever pruned by correlation with it; `-0` passes as 0; `1` is refused.
7. **The warning for a step above 1 with a kb window** is logged while the command line is
   read, so it stands before the lines of the loaded fileset and before a later error of the
   command line (`--keep-allele-order 1`, `--threads 0`, no dataset; cases
   `prune_usage_kb_step_then_*`).
8. **Both flags in one run**: `Error: Conflicting --indep... commands.`, status 5, without
   the "For more information" line; the first of the two (alphabetical: pairphase) is
   checked first, so its own error wins.
9. **Wording differs between the two**: `Error: Too few valid variants for
   --indep-pairwise.` and `Error: Too few variants for --indep-pairphase.` (status 3).
10. **Fewer than two founders**: `Warning: Skipping --indep-pairwise since there are less
    than two founders.`, status 0, no lists.
11. **`em_phase_hethet`, plink_ld.c:4989-4990**: `if (cur_lnlike > best_lnlike) { cur_lnlike
    = best_lnlike; ...`: the assignment is the wrong way round, so `best_lnlike` is never
    raised and every later solution that beats the first replaces the one kept. The released
    `phase.rs` keeps the best. A search (every 3 x 3 table with cells 0 to 3, and 400,000
    random larger tables) found no table where the two choose differently, and 4,320 + 720
    random runs against PLINK (below) agree; no proof that none exists.
12. **Unsorted `.bim`**: status 5 with `Error: LD-based pruning requires a sorted .bim. ...`;
    a split chromosome stops the load itself.
13. **A `.bed` file that ends early** is caught at load (`Invalid .bed file size`); a read
    failure during the walk would be `Error: File read failure.`, status 7.

## Threads

PLINK's lists do not depend on `--threads`: 4 filesets x 5 settings x threads 1, 2 and 4, 40
comparisons, no difference (`ld_prune` and `indep_pairphase` run on one thread). The key is
made with `--threads 1`.

## The answer key

237 cases `prune_*` appended to `tests/key/cases.tsv` (323 in all), on new synthetic
filesets under `tests/key/prune/` made by `prune_filesets()` of
`validation/key/make_inputs.py`: non-founders and missing calls (`a`), founders only (`b`),
2,000 people (`wide`), one and two founders, one, two and three variants, chromosome 0 alone
and beside one variant, negative positions, unsorted, split, a `.bed` cut short, an X
chromosome (for the refusal test). Covered: window in variants and kb, the four-parameter
form, steps from 1 to above the window (where PLINK stays within its buffers), thresholds 0,
small, near 1, `nan`, hexadecimal, 1 and out of range, several chromosomes in file order
that is not numerical, single-variant chromosomes, monomorphic, all-missing and
all-heterozygous variants, copies and flipped copies, `--extract` (some, one chromosome,
only chromosome 0, a pair, absent file, duplicates), `--keep-allele-order`, and the errors of
the command line. Existing inputs and expected files are unchanged (`git status` after
`make_key.sh` shows only new files).

Beyond the key, not committed: 5,040 runs on random filesets (3 to 1,100 people, 1 to 4
chromosomes, missing calls, non-founders, both flags, windows in variants and kb) compared
with PLINK on the plain path, one thread and four: no difference in status, lists or the
pruning lines of the log.

Tests: `crates/cli/tests/key.rs` (every case, three ways) and `crates/cli/tests/prune.rs`
(the refusals; the pruning cases again with `PLINK_FAST_PLAIN_COUNTS=1`, the counts without
the population-count instruction).

## Platform

No maths library call in `prune.rs` (integer counts, `+ - * /` in double). The counts of the
fast path are compiled twice on x86-64 (with the `popcnt` instruction behind a run-time
check, and without); other architectures take the plain form. `cargo check --release --tests`
passes for `aarch64-apple-darwin`, `aarch64-unknown-linux-gnu` and `x86_64-pc-windows-msvc`;
the tests were run on Linux x86-64 only.

## Speed (one synthetic fileset, 2,000 founders, 60,000 variants on 4 chromosomes, one machine with 4 cores, one run each)

| Run | PLINK | `--plain` | 1 thread | 4 threads |
|---|---|---|---|---|
| `--indep-pairwise 50 5 0.2` | 0.11 s | 0.93 s | 0.08 s | 0.05 s |
| `--indep-pairwise 500kb 1 0.1` | 2.29 s | 4.38 s | 2.13 s | 0.72 s |
| `--indep-pairphase 50 5 0.2` | 0.33 s | 0.98 s | 0.09 s | 0.03 s |

(The plain column was measured before the counts took the instruction; the others after.)
On one thread the pairwise run costs what PLINK's costs; the gain is the threads, which
split by chromosome, so one chromosome alone gains nothing. Not a benchmark for the
documents: single runs, small data.

## What goes wrong for users

* Lists differ from PLINK's when PLINK was run with filters this program does not have
  (`--maf`, `--geno`, ...): they change which variants are there and the frequencies.
* The frequency that decides which of a pair goes is the founders'. A fileset where everyone
  has parents in the `.fam` file has fewer than two founders: nothing is pruned (warning).
* A step above 1 with a kb window is allowed and warned about, as in PLINK.
* `.prune.in` and `.prune.out` hold variant names: with duplicate names the lists are
  ambiguous, as PLINK's are.
* Chromosome 0 variants are in neither list.

## THIRD_PARTY.md: files of PLINK 1.9 followed (GPL-3)

* `plink.c`: the reading of `--indep-pairwise` and `--indep-pairphase` (about 7557-7600) and
  the dispatch (1679-1692).
* `plink_ld.c`: `ld_process_load`, `ld_prune_start_chrom`, `ld_prune_write`, `ld_prune`
  (about 517-1350); `indep_pairphase` (about 10417-10800); `em_phase_hethet` (already listed
  for `phase.rs`).
* `plink_common.c`: `chrom_window_max`, `scan_posint_capped`, `scan_posint_cappedx`.
* `plink_filter.c`: the allele frequencies and the reversal of alleles (`calc_freqs_and_hwe`,
  `calc_marker_reverse_bin`; 2290-2300).

## Not finished, or unsure

* `--indep` (see above).
* Oddity 11: agreement with PLINK's EM choice is tested, not proved.
* No `selftest` case; no text in README, AGENTS.md, docs or the help beyond three lines in
  `HELP` of `main.rs`.
* Speed measured once on small synthetic data only.
