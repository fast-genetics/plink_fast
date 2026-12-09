# plink_fast (notes for people, scripts and AI agents)

plink_fast is to do the LD work on a reference panel that PLINK 1.9 and plink2 do (clumping,
LD matrices, later pruning) for many runs at once, with PLINK's numbers.

**State: 0.3.0.** The program runs clumping and the LD matrix of PLINK 1.9. What was compared with PLINK is in
`docs/VALIDATION.md`, what was timed in `docs/BENCHMARKS.md` (both from
`validation/public/campaign.py`, on public data; results in `docs/results/`). The proposal, its
scope and the measurements of step 1 are in
[fast-genetics/skills, issue 67](https://github.com/fast-genetics/skills/issues/67). Read it
before doing anything here.

## What of the original is here, and what is not

plink_fast is not PLINK and will not be all of it. Its scope is LD work on a reference panel.

| Here | As |
|---|---|
| `--clump` of PLINK 1.9 v1.90b7.2 with `--clump-p1`, `--clump-r2`, `--clump-kb` | `plink_fast --clump`, and `plink_fast clump` for many traits; the crate `fast_plink_ld` |
| `--extract FILE --r square --keep-allele-order` of PLINK 1.9 | `plink_fast --r square`; the crate `fast_plink_ld` |
| A PLINK 1 binary fileset as PLINK 1.9 v1.90b7.2 loads it | the crate `fast_plink` |
| The LD matrix of `plink2 --r-unphased square bin4 ref-based` and its `--maf` filter (plink2 2.0.0-b.1.4) | the crate `fast_plink2` |

| Not here | Why |
|---|---|
| The LD matrix of plink2 as a command, for many regions | not made yet; `susie_fast ld` is the command today |
| `--clump-p2` and the other options of `--clump`, several files in one clumping | not ported so far; the program stops |
| `--r square` without `--keep-allele-order`, `--r2`, LD as a table | not ported so far |
| The sex chromosomes | PLINK's rules for them are not ported; the program stops |
| Pruning (`--indep-pairwise`), LD tables (`--r2`) | not ported so far |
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
`plink_fast-X.Y.Z-x86_64.sif` on the release page. `selftest` runs six cases of the bundled
key on the plain path, on one thread and on four, compares every byte with PLINK's, prints
`... selftest: 18 runs, 33 files, every byte as PLINK v1.90b7.2 wrote it: ok` and exits 0, or
prints `selftest FAILED:` with the file and line that differ and exits 1.

```bash
plink_fast --bfile panel --clump gwas.txt --clump-p1 5e-8 --clump-r2 0.1 --clump-kb 10000 --out run
plink_fast --bfile panel --extract ids.txt --r square --keep-allele-order --out run
plink_fast clump --bfile panel --in traits.tsv --clump-p1 1 --clump-r2 0.1 --clump-kb 10000 --out run
```

* **PLINK's command line.** `--clump FILE` (columns `SNP` and `P`) with `--clump-p1`,
  `--clump-r2`, `--clump-kb` (PLINK's defaults: 0.0001, 0.5, 250) writes `PREFIX.clumped`;
  `--extract FILE --r square --keep-allele-order` writes `PREFIX.ld`. Both write
  `PREFIX.log` and end with PLINK's exit status. The `.clumped` and `.ld` files are PLINK
  1.9's byte for byte. The log is PLINK's log from the line after its list of options on, without the lines that depend on the machine or the clock and without the lines of steps plink_fast does not make (the `.nosex` file, the pass over all
  genotypes for allele frequencies and the genotyping rate, the reading of phenotypes);
  what is left is PLINK's, byte for byte. A `.nosex` file is not written.
* **`clump`: many traits.** `--in TABLE` is tab-separated with a header and the columns `id`,
  `rsid`, `pval` (other names: `--id-col`, `--snp-col`, `--p-col`). Each value of `id` is
  clumped as PLINK clumps a file of its rows, and the panel is read once. P-values are passed
  on as they are written. Writes `PREFIX.clumped.tsv` (`id` and the columns of PLINK's file)
  and `PREFIX.traits.tsv` (rows, PLINK's status, clumps, warnings); `--plink-files DIR` adds
  PLINK's own file per trait. Exit status 1 when PLINK stops on some trait; the message of
  such a trait in `PREFIX.traits.tsv` is PLINK's, with `<id>.txt` as the name of its file.
  Traits are written in the order of their first row.
* `--threads N` (default all) and `--plain` (PLINK's own steps on one thread) change nothing
  that is written.
* An option that is not listed in `plink_fast --help` stops the program with status 2.
* The panel is a PLINK 1 binary fileset, sorted by position, autosomes only.

Do not: expect `--clump-p2`, `--clump-field`, `--clump-snp-field`, several `--clump` files,
`--r2`, `--r` without `square`, or `--r square` without `--keep-allele-order` (PLINK then
turns each variant to its rarer allele, which is not ported). There is one mode: PLINK's
result. mr_fast's corrections to clumping (p-values below the smallest double, a trait with
one row) are in mr_fast, not here.

## Exit status, messages, files

* With PLINK's command line: PLINK's exit status (0 done; 2 a file that cannot be opened; 3 a
  malformed input; 5 a bad command line: an option out of range, given twice, without its
  value or with one too many; 7 a file that cannot be read, such as a directory; 10 nothing
  asked for; 12 nothing left to do, as for an `--extract` list with no variant of the
  panel), with PLINK's message. Where PLINK stops before it opens its log (an option given
  twice, a wrong `--out`), no log is written here either. 2 also for what PLINK takes and
  this program does not (an option that is not available, several `--clump` files, a
  modifier of `--r` other than `square`, a `.bed` file in one of the layouts older than
  PLINK 1.00); the message then starts with `plink_fast:`.
* `clump`: 0, or 1 when PLINK stops on some trait; `PREFIX.traits.tsv` has the status and
  the message of each trait. 2 for a bad command line or table.
* The log goes to standard error and to `PREFIX.log`. PLINK's warnings are in it, word for
  word.

## Things that go wrong

* **P-values stored as 0** (below 4.9e-324, or text such as `1e-400`): PLINK reads them as 0,
  keeps the variants, and takes these tied variants as index variants in the order of the
  panel, not by strength. plink_fast does the same; nothing here corrects it. No other
  command reads a p-value. mr_fast's `clump` orders such variants by beta and standard
  error instead. The whole list: `docs/PLINK_NOTES.md`; tests: the cases `clump_zero_p`,
  `clump_zero_p_wide` and `clump_ties` of the key.
* **A list for `--extract` with bytes outside ASCII** (a UTF-8 byte order mark at its start, a
  name with an accented letter): PLINK ends a name at every such byte, so the first name of a
  list with a byte order mark is found all the same, and a name with such a letter never is.
  plink_fast does the same from 0.3.0 on; up to 0.2.1 it lost the first name after a byte
  order mark without a word. In a table for `--clump` such bytes are part of a name, in PLINK
  and here [`ld_bom`, `ld_high_byte`, `clump_bom`, `clump_high_byte` of the key].
* **Variant names** must equal the panel's; a name that is not there is left out with
  PLINK's warning, and a trait with none in the panel has no clumps and no file.
* **`--r square` without `--keep-allele-order`** is refused: PLINK then signs each
  correlation by the rarer allele.
* **Memory** is about PLINK's: 0.4 to 0.5 GB on a panel of 8.55 million variants.
* **A small panel or a single trait**: PLINK takes a fraction of a second; little is gained.
* **The LD matrix of plink2** (`fast_plink2`) gains little from threads: plink2 is faster on
  the clock on four threads for large matrices (issue 67).

## Build and test

```bash
./build.sh                 # cargo build --release, copies bin/plink_fast, runs selftest
cargo test --release      # every answer key, every bit; also `cargo test` (the test profile)
./examples/run.sh          # the example, compared with PLINK's stored output
```

The pinned PLINK 1.9 is in `container/original/plink_original.def` (the authors' executable,
checked by its SHA-256). The public campaign is `validation/public/campaign.py`; the held-out review is in
`validation/heldout/` and `docs/VALIDATION.md`.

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
| `crates/ld` (`fast_plink_ld`) | PLINK 1.9 `--clump` (`clump`, `phase`) and `--r square` (`ldmat`; the routines named `_v2` read the `--extract` list as PLINK does, the ones without it are those released up to 0.2.1 and differ for bytes outside ASCII), each with a plain path and a fast one; `order`, an order a caller may impose on the index candidates | the program's key, and mr_fast's key, which runs the same code |
| `crates/cli` (`plink_fast`) | the program: PLINK's command line, and `clump` for many traits | `tests/key`: 86 runs of PLINK 1.9 (`cases.tsv`), made by `validation/key/make_inputs.py` and `make_key.sh`; `crates/cli/tests/key.rs` runs each on the plain path, on one thread and on four |
| `crates/plink2` (`fast_plink2`) | the LD matrix of `plink2 --r-unphased` and its `--maf` filter, from 2-bit genotype rows | `tests/fixtures`, from plink2 2.0.0-b.1.4 (`validation/plink2/make_key.sh`); every level of vector instructions against it |

## Rules for a change

* **A new case of the program's key** is a line in `tests/key/cases.tsv` (options after
  `--bfile panel/panel`, or `!` and a whole command line; and, for a new input or fileset,
  a line in `validation/key/make_inputs.py`), then `PLINK=/path/to/plink bash
  validation/key/make_key.sh` with the pinned PLINK 1.9. Nothing in `tests/key/expected` is
  edited by hand.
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
  script, the program's own (`crates/cli`) left out, with the last release.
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
