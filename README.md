# plink_fast

LD work on a reference panel as PLINK does it, for many runs: clumping, LD matrices, later
pruning. Part of [fast-genetics](https://github.com/fast-genetics).

**State: the library only.** This repository holds the two crates that read a PLINK panel and
compute plink2's LD matrix, moved here from
[fast_core](https://github.com/fast-genetics/fast_core). The program `plink_fast` (clumping
many traits in one run, LD matrices of many regions) is being made by the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md);
the proposal and its measurements are in
[fast-genetics/skills, issue 67](https://github.com/fast-genetics/skills/issues/67).
It is not all of PLINK and will not be: see `AGENTS.md`.

| Crate | Holds | Its answer key |
|---|---|---|
| `fast_plink` (`crates/plink`) | a PLINK 1 binary fileset as PLINK 1.9 loads it (`Panel`), with PLINK's reading of numbers and wrapping of log lines | 40 synthetic filesets as PLINK 1.9 v1.90b7.2 loads them: errors, counts, variants in order, the counted allele, every founder's genotype (`validation/panel/make_key.py`) |
| `fast_plink2` (`crates/plink2`) | the LD matrix of `plink2 --r-unphased square bin4 ref-based` and plink2's `--maf` filter, from the 2-bit genotype rows of a PLINK 1 fileset; AVX-512, AVX2 or plain loops with the same bytes | 11 synthetic filesets with the matrices and kept variants of plink2 2.0.0-b.1.4 at `--maf 0.01` and `0` (`validation/plink2/make_key.sh`) |

Use from a tool, pinned by tag:

```toml
fast_plink  = { git = "https://github.com/fast-genetics/plink_fast", tag = "v0.1.0" }
fast_plink2 = { git = "https://github.com/fast-genetics/plink_fast", tag = "v0.1.0" }
```

```bash
cargo test --release      # both keys, every bit; also `cargo test`
```

Licence: GPL-3.0-or-later. The originals followed are listed in `THIRD_PARTY.md`.
