# plink_fast

LD work on a reference panel as PLINK does it, for many runs: clumping, LD matrices, later
pruning. Part of [fast-genetics](https://github.com/fast-genetics).

**State: 0.2.1.** `plink_fast` runs PLINK 1.9's `--clump` and
`--r square --keep-allele-order` with PLINK's own command line and writes PLINK's files byte
for byte, and `plink_fast clump` clumps every trait of a table in one run with the panel
read once. It is not all of PLINK and will not be: see `AGENTS.md`. The proposal
and its measurements are in
[fast-genetics/skills, issue 67](https://github.com/fast-genetics/skills/issues/67).

```bash
curl -L -o plink_fast https://github.com/fast-genetics/plink_fast/releases/latest/download/plink_fast-x86_64-linux
chmod +x plink_fast && ./plink_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

On Linux arm64, macOS and Windows build it from source (`cargo build --release`; a Rust
toolchain is all it needs) and run `target/release/plink_fast selftest`. Containers:
`ghcr.io/fast-genetics/plink_fast:X.Y.Z` and `plink_fast-X.Y.Z-x86_64.sif` on the release page.

```bash
plink_fast --bfile panel --clump gwas.txt --clump-p1 5e-8 --clump-r2 0.1 --clump-kb 10000 --out run     # as plink
plink_fast --bfile panel --extract ids.txt --r square --keep-allele-order --out run                     # as plink
plink_fast clump --bfile panel --in traits.tsv --clump-p1 1 --clump-r2 0.1 --clump-kb 10000 --out run   # one clumping per id
```

Measured once, on one machine with 4 cores, on public data (the 1000 Genomes phase 3
European panel of 8.55 million variants, 4,564 traits with 709,545 rows): `plink_fast clump`
needs 2.1 CPU seconds on one thread and 0.5 GB. PLINK 1.9, one run per trait, needs about
3.3 CPU seconds per trait on that panel (about 15,000 for all; estimated from 41 traits), or
about 0.11 per trait (about 480 for all) when the panel is first cut to the table's
variants. The index variants were PLINK's in all 41 traits compared. A benchmark with its
scripts is still to be written (`docs/BENCHMARKS.md`).

| Crate | Holds | Its answer key |
|---|---|---|
| `fast_plink` (`crates/plink`) | a PLINK 1 binary fileset as PLINK 1.9 loads it (`Panel`), with PLINK's reading of numbers and wrapping of log lines | 40 synthetic filesets as PLINK 1.9 v1.90b7.2 loads them: errors, counts, variants in order, the counted allele, every founder's genotype (`validation/panel/make_key.py`) |
| `fast_plink_ld` (`crates/ld`) | PLINK 1.9 `--clump` and `--r square --keep-allele-order`: the `.clumped` and `.ld` files and the log, a plain path beside a fast one | through the program: 41 runs of PLINK 1.9 v1.90b7.2 on a synthetic panel, status, file and log (`tests/key`, `validation/key/make_key.sh`); and mr_fast's key, which runs the same code |
| `fast_plink2` (`crates/plink2`) | the LD matrix of `plink2 --r-unphased square bin4 ref-based` and plink2's `--maf` filter, from the 2-bit genotype rows of a PLINK 1 fileset; AVX-512, AVX2 or plain loops with the same bytes | 11 synthetic filesets with the matrices and kept variants of plink2 2.0.0-b.1.4 at `--maf 0.01` and `0` (`validation/plink2/make_key.sh`) |

Use from a tool, pinned by tag:

```toml
fast_plink  = { git = "https://github.com/fast-genetics/plink_fast", tag = "v0.2.0" }
fast_plink2 = { git = "https://github.com/fast-genetics/plink_fast", tag = "v0.2.0" }
```

```bash
cargo test --release      # both keys, every bit; also `cargo test`
```

Licence: GPL-3.0-or-later. The originals followed are listed in `THIRD_PARTY.md`.

## How to cite

PLINK is the work of Shaun Purcell, Christopher Chang and colleagues. Please cite their
papers:

* Purcell S, Neale B, Todd-Brown K, et al. (2007). [PLINK: a tool set for whole-genome
  association and population-based linkage analyses](https://doi.org/10.1086/519795).
  *American Journal of Human Genetics* 81:559-575.
* Chang CC, Chow CC, Tellier LCAM, Vattikuti S, Purcell SM, Lee JJ (2015). [Second-generation
  PLINK: rising to the challenge of larger and richer datasets](https://doi.org/10.1186/s13742-015-0047-8).
  *GigaScience* 4:7.

In your methods, also say that you used plink_fast and which version. A sentence to copy;
change the version to the one you ran (`plink_fast --version`). For LD matrices, write "LD
matrices were computed" and `--r square` in place of "Clumping was performed" and `--clump`.

> Clumping was performed as in PLINK 1.9 ([Purcell et al., 2007](https://doi.org/10.1086/519795); [Chang et al., 2015](https://doi.org/10.1186/s13742-015-0047-8)) using plink_fast v0.2.1, a reimplementation of `--clump` of PLINK v1.90b7.2 that reproduces its results exactly.
