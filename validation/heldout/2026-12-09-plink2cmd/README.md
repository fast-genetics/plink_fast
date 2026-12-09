# Held-out review: the plink2 command of plink_fast (`--r-unphased ... ref-based`, `ld`)

Reviewer: an agent that did not write the port, started with a brief alone. Model and
harness of the reviewer and of the porter: left for the maintainer to fill in.

## The set

* `gen/make_set.py` (seed 20261209) makes `data/` and `calls.tsv`: two cohorts from
  `simulate.py` of the port-tool skill (one with LD, families, 1 % missing calls; one with a
  sequencing spectrum, 3 % missing), one from `plink2 --dummy` (position 0, missing rates),
  filesets derived from them (three chromosomes with tied positions and long alleles; special
  variants: no call, monomorphic, all heterozygous, called in one founder or only in
  non-founders, r = 1 and r = -1; sex chromosomes and chromosome 0; `chr` prefixes;
  duplicate names; unsorted and split chromosomes; one founder, one and two samples, parents
  absent from the fileset, shuffled samples; an allele-count grid for `--maf` boundaries;
  a 4,700-variant chromosome; damaged and unported filesets) and windows of the public
  1000 Genomes phase 3 European panel (`$EUR`), cut with plink2.
* 293 calls: 273 single runs (150 drawn at random over shapes, encodings, `--maf`, `--chr`,
  windows, `--extract` with one or two lists, modifier order and option order; 123 chosen)
  and 20 runs of `plink_fast ld` with 126 regions (one fileset and `{chr}` filesets, the
  full EUR panel, a region above 4,000 variants, `--maf`, `--extract`, refused tables).
* `gen/run_original.py` runs plink2 2.0.0-b.1.4 (executable sha256 in the manifest; the same
  as in `container/original/plink2_original.def`); each `ld` region is a single plink2 run
  `--chr C --from-bp S --to-bp E [--maf] [--extract ... --force-intersect]`. plink2 was run
  three times (1, 2 and 4 threads): the same statuses and files.
* `gen/make_manifest.py` writes `manifest.tsv` (every input, script and expected output with
  its sha256, and `doc`: what the documents say the port does). Its sha256, fixed before the
  port was run: `MANIFEST_SHA256`.
* Compared (from AGENTS.md as it stands): the matrix file and the `.vars` file byte for byte
  (or that neither is written), the exit status; for `ld` also the status and `n_variants`
  of each row of `PREFIX.regions.tsv` and the exit status (0, or 1 when a region did not end
  with 0). The log is not compared.

Run again: `PLINK2=... EUR=... python3 gen/make_set.py`, `python3 gen/run_original.py expected 2`,
`PLINK2_EXE=... python3 gen/make_manifest.py expected` (must give the same manifest), then
`PORT=... EUR=... python3 gen/compare.py MODE got [--threads N | --plain]`.

## First run (the result)

Port binary sha256 77206d25e2bfcf5a78aa4ed84c016605bcb1f709ca0b4ae7378d4bff1a3a29a9
(plink_fast 0.3.0), run four ways (default threads, `--threads 1`, `--threads 4`,
`--plain`): the four gave the same classes and the same bytes.

| | single runs | `ld` runs | `ld` regions |
|---|---|---|---|
| identical to plink2 | 253 | 16 | 124 |
| refused where the documents say so | 16 | 4 | 2 |
| refused where the documents say it is ported | 2 (`chr_bad`, `chr_30`) | 0 | 0 |
| a result where the documents say it refuses | 2 (`maf_mode`, `yes_really`) | 0 | 0 |
| differs | 0 | 0 | 0 |

* `maf_mode`: `--maf 0.05 minor`. plink2 takes the mode (status 0, a matrix). The port stops
  with status 8 and `Error: Invalid --maf mode 'minor'.`; the documents say a `--maf` mode is
  not ported and stopped with 2 and `plink_fast:`. Cause: `parse_maf` in
  `crates/cli/src/ld2.rs` answers any second value with plink2's status 8 for an invalid
  mode; only the `0.01:minor` form gets the `plink_fast:` refusal. `nref` does the same.
  The message tells the user that a valid plink2 option is invalid.
* `chr_bad` (`--chr foo`), `chr_30` (`--chr 30`): plink2 status 7 (all variants excluded by
  `--chr`); the port refuses with 2 ("only the autosomes 1 to 22"). The documents say
  `--chr` takes autosomes and give 7 for "every variant excluded by --chr", so this is a
  refusal at the edge of what is documented; the port's own key holds it on purpose
  (`chr_name`).
* `yes_really`: the modifier `yes-really` is not in `--help`; the reviewer classed it as a
  refusal before the run. The port accepts it and gives plink2's bytes. Not an error; the
  class was the reviewer's reading.

The comparison can fail: one byte of the expected matrix of `special_square` changed (and
its hash in a copy of the manifest) is reported as a difference (`canfail/`).

## The port's own key

`tests/key2` was made again from the repository's script with the pinned plink2: every file,
status and message identical to the stored key. About 80 of the 123 chosen calls have a
counterpart class in it (maf forms and boundaries, `--chr` lists and prefixes, windows,
extract lists with BOM, no newline, two files, a directory; sex chromosomes; damaged
filesets; refused tables); not in it: CRLF, tab-separated and padded `--extract` lists,
`--extract` given twice, sample order, parents absent from the fileset, the special
variants above, `bin`/`triangle` with `--maf` on random windows, `--maf` with a space-separated
mode, `{chr}` filesets of real data, `ld` on the full public panel and a region above 4,000
variants.

## After the review (added by the porting session)

The hash of the manifest was written by the reviewer before the port was run on the set, and
posted in fast-genetics/skills, issue 82, after the run, because the reviewer could not
post: that order is weaker than the review-port skill asks. The data and the expected output
are not stored here; the script makes them again.

No number differed. A valid mode of `--maf` (`minor`, `nref`, `alt1`) was answered with plink2's message for an invalid one; it is now refused as not ported (cases `a_maf_minor`, `a_maf_nref`, `a_maf_alt1`, `a_maf_major` of `tests/key2`). `--chr` with a name outside the autosomes stays a refusal, and `AGENTS.md` says so.
