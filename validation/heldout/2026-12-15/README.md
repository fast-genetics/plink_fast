# Independent review of plink_fast 0.4.0

The [report](../../../docs/VALIDATION.md#independent-review-of-040) explains the
counts and the limits of this comparison. Each row of `first-differences.tsv` gives
the first difference in each mode. The original expected results, commands and input
hashes are in `manifest.tsv`. The dated scripts through `check.py` retain their
original bytes. Only `retest.py` was added after the freeze.

## Reproduction on Linux x86-64

Use a fresh copy of this directory on a machine with Git, Python 3.12
(3.12.14 in this review), NumPy 2.3.5 and Docker on the local Unix socket.
`retrieve.py` fetches the public [GWA tutorial](https://github.com/MareesAT/GWA_tutorial/tree/4481d05936b5acc074c0856fe85ac058e91c9bfa)
and verifies the archive. `simulate.py` is the [port-tool reference script](https://github.com/fast-genetics/skills/blob/19e298558384b8091b25f31588c476a6a36e5ff6/plugins/fast-genetics/skills/port-tool/references/simulate.py).
The scripts generate the input files from those sources. No original genotypes,
release executables or private data are committed here.

1. Put the [0.4.0 Linux binary](https://github.com/fast-genetics/plink_fast/releases/download/v0.4.0/plink_fast-x86_64-linux)
   in this directory as `plink_fast`, with execute permission.
2. Follow the [original recipes](../../../container/original/) for the binaries and
   packages, using a local `opt/` directory. The paths relative to this directory
   are `opt/plink/plink`, `opt/plink2/bin/plink2` and `opt/plink2/lib/` for the
   conda libraries. Copy the actual Debian bookworm amd64 `libquadmath.so.0` file
   into that last directory, dereferencing the symlink. The review used
   `libquadmath0_12.2.0-14+deb12u1_amd64.deb` with SHA-256
   `3f0c9a4c730da2fdab001cae596625438598fd2996d29d888feeb4c1cdc9011f`.
   Check the binary hashes against the manifest before running them.
3. Run the following in the copy. `ref` and `batch.py` use a digest-pinned
   Debian bookworm-slim image with networking disabled for the original programs.
   The first command in the repeated subset creates the pruning list for later calls.
   The batch script runs the rest as separate processes inside one container.

```sh
set -e
sha256sum -c MANIFEST_SHA256
mkdir inputs
(cd inputs && python3 ../retrieve.py)
bash gen.sh
python3 prep.py
python3 cases.py
python3 extras.py
python3 originals.py repeat
python3 batch.py
python3 freeze.py
python3 check.py
python3 retest.py /path/to/0.4.1/plink_fast
cmp after.tsv after-differences.tsv
```

`freeze.py` recreates the full manifest in memory and checks it against the
committed bytes. `check.py` checks the published binary hash, runs the one-byte
negative control, and writes `first.json` and `first-differences.tsv`. Keep
a separate copy of the committed TSV for comparison. `retest.py` rechecks the
manifest and uses the original comparator to write `after.json` and `after.tsv`.
The output directories must be fresh for each run.
