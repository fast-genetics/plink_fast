# plink_fast (notes for people, scripts and AI agents)

plink_fast is to do the LD work on a reference panel that PLINK 1.9 and plink2 do (clumping,
LD matrices, later pruning) for many runs at once, with PLINK's numbers.

**State: the library only, no program yet.** The repository holds two crates, moved here
from [fast_core](https://github.com/fast-genetics/fast_core) 0.11.0. The program is being
made by the `port-tool` skill; the proposal, its scope and the measurements of step 1 are in
[fast-genetics/skills, issue 67](https://github.com/fast-genetics/skills/issues/67). Read it
before doing anything here.

## What of the original is here, and what is not

plink_fast is not PLINK and will not be all of it. Its scope is LD work on a reference panel.

| Here | As |
|---|---|
| A PLINK 1 binary fileset as PLINK 1.9 v1.90b7.2 loads it | the crate `fast_plink` |
| The LD matrix of `plink2 --r-unphased square bin4 ref-based` and its `--maf` filter (plink2 2.0.0-b.1.4) | the crate `fast_plink2` |

| Not here | Why |
|---|---|
| A program | not made yet; until then `mr_fast clump`, `mr_fast ld` and `susie_fast ld` are the commands |
| Clumping (`--clump`) | in mr_fast's `crates/plink` today; to come here with the program |
| Pruning (`--indep-pairwise`), LD tables (`--r2`) | not ported so far |
| The rest of PLINK (association tests, quality control, file conversion, PCA and so on) | out of scope: PLINK is fast there already |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of PLINK's LD work is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## Build and test

```bash
cargo test --release      # both answer keys, every bit; also `cargo test` (the test profile)
```

CI (`.github/workflows/ci.yml`) runs both on every pull request and on `main`, on Linux
x86-64. Linux arm64, macOS on Apple silicon and Windows x86-64 run before a release and when
the workflow is started by hand (`gh workflow run ci.yml --ref <branch>`): every bit on every
one, or no release is made. Other tools take the crates from here, so this repository tests
them on all four platforms, as fast_core did.

## Which crate holds what

| Crate | Holds | Its answer key |
|---|---|---|
| `crates/plink` (`fast_plink`) | a PLINK 1 fileset as PLINK 1.9 loads it; PLINK's numbers and log lines | `tests/fixtures/panel_key`, from PLINK 1.9 itself (`validation/panel/make_key.py`); `tests/panel.rs` compares the plain and the fast loader |
| `crates/plink2` (`fast_plink2`) | the LD matrix of `plink2 --r-unphased` and its `--maf` filter, from 2-bit genotype rows | `tests/fixtures`, from plink2 2.0.0-b.1.4 (`validation/plink2/make_key.sh`); every level of vector instructions against it |

## Rules for a change

* **A released routine of the two crates never changes a bit.** Tools pin them by tag. A fix,
  a faster kernel with other bytes, or another version of PLINK is a new routine beside the
  old one, with its own key. A faster path with the same bytes is tested against the plain one.
* The order of floating-point operations is part of the result. Nothing calls the platform's
  maths library; a function that is needed comes from fast_core's `fast_libm`.
* The crates hand on no type of fast_core, so a tool can take them at any tag of either.
* No code that only one architecture can run without a portable path beside it.
* **Releasing:** raise the version in `Cargo.toml` and write `docs/releases/vX.Y.Z.md` in the
  pull request. When it is merged and every test has passed on `main` on all four platforms,
  CI tags the merge commit and publishes the release. Nobody makes a tag by hand.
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

## Where the work is tracked

Every issue of the organisation is filed in
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues), whatever tool it is
about. The rules for contributions are in its
[CONTRIBUTING.md](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
