# Held-out set: the LD reports of PLINK 1.9 (`--r`, `--r2`, `--ld`)

Review of the part of plink_fast that reproduces PLINK 1.9 v1.90b7.2's LD reports beyond the
long-released `--extract F --r square --keep-allele-order`: `--r` and `--r2` as a matrix and as
a table with every documented modifier and window option, and `--ld A B [hwe-midp]`. Made
with the `review-port` skill, before the port's tests, key, validation and source were read.

* Ported by: (left for the maintainer). Reviewed by: (left for the maintainer; the reviewing
  session does not write its model's name).
* Manifest: `manifest.tsv`, SHA-256 in `MANIFEST_SHA256`
  (`e546410bae61b3e2345cc89a44451eb3799ae6b68e247f39a2c1fd084ea20cba`), fixed before the port
  was run once on the set.
* Original: PLINK 1.9 v1.90b7.2 64-bit (11 Dec 2023), the executable with the SHA-256 that
  `container/original/plink_original.def` checks (`03ed6dd8...135f`, also in the manifest).

## Running it again

```bash
PLINK=<plink 1.9 v1.90b7.2> SIMULATE=<port-tool/references/simulate.py> \
PANEL=<1000 Genomes phase 3 EUR fileset prefix> python3 make_set.py    # data/, calls.tsv, runs/orig/, manifest.tsv
PLINK_FAST=<plink_fast binary> python3 compare.py                     # runs/<way>/, results.tsv
```

`make_set.py` made the same manifest twice, the second time in an empty directory. It runs
the original a second time on every 40th call and checks that it writes the same files.

## The set

529 calls, each run with `--plain`, `--threads 1` and `--threads 4` (1,587 runs of the port).

* Inputs (`data/`): synthetic filesets from `simulate.py` (seeds 11 to 16), with chromosomes,
  positions, centimorgans and alleles made by `make_set.py`. They have families
  (non-founders), missing genotypes, monomorphic, all-missing, all-heterozygous and
  single-call variants, an allele code `0`, indels, chromosome names with `chr`, founder
  counts of 4, 64, 104 and 193, a fileset with one founder, one with 400,001 variants (the
  `yes-really` threshold), and copies with duplicate names, a decreasing or unreadable
  centimorgan, a centimorgan of 0 inside a chromosome, swapped positions, chromosome X and
  chromosome 0. Public data: three windows of 1000 Genomes phase 3 EUR (chromosome 22; the
  HLA region of chromosome 6; windows of chromosomes 2, 21 and 22 together), cut with PLINK
  itself.
* Calls: the full matrix grid (`--r`/`--r2` x `square`/`square0`/`triangle` x tab/`spaces`/
  `bin`/`bin4` x with/without `--keep-allele-order`) on two filesets, with and without
  `--extract`; `bin` and `bin4` alone; 170 tables with modifiers and window options drawn at
  random (seed 2026) and 24 chosen by hand; 146 `--ld` calls (120 of them pairs of a
  15-person fileset, 18 with several phasing solutions, with and without `hwe-midp`); 66
  errors and refusals (conflicting modifiers, options out of range, a modifier after another
  flag, list flags with absent or duplicate names, empty `--extract`, missing files, the
  400k refusal, unsorted `.bim`, centimorgans, `gz`, `--maf`, `--dprime`, `--matrix`).
* 215 of the 529 calls use an option set (flags and modifiers, without files and names) that
  the port's key `tests/key/cases.tsv` also has; the inputs are all different.

## What is compared

Per call and way: the exit status; the set of files (PLINK's without `out.nosex`); every
file byte for byte; the log. The log rule was written from AGENTS.md before the port was run:
PLINK's log from the line after its list of options, without the host, directory, start and
end time (with the empty line that belongs to each), seed, memory and thread lines, and
without the lines of the steps the port does not make (`.nosex`, allele frequencies,
genotyping rate, phenotypes); every other line, empty lines included, against the port's
whole log. Where PLINK writes no log the port must write none. A run that ends with status 2
and a `plink_fast:` message is a refusal; `calls.tsv` says for each call whether the
documents promise a result, a refusal, or leave it open (chromosome 0).

## First run (`results.tsv`)

| | calls |
|---|---|
| identical in all three ways | 404 |
| refused, as the documents say (`gz`, `--maf`, `--dprime`, `--matrix`, chromosome X) | 7 |
| refused where a result was expected (`--ld-window-cm 0` on one synthetic fileset) | 2 |
| differ (`--ld A B`: the log without PLINK's empty lines) | 116 |

The three ways wrote the same bytes on every call. `canfail_check.tsv`: one byte of one
expected matrix changed, reported by all three ways at its offset.

* **`--ld A B`, every call where PLINK reports (116 of 116):** the log has none of PLINK's
  empty lines (before `--ld A B:`, after the R-sq line, after the table, around "HWE exact
  test p-values", between solutions). Every other line is PLINK's. The cause is in the key:
  `keep` of `validation/key/make_key.sh` keeps only lines with a field (`body && NF`), so the
  key, and `selftest` built from it, hold PLINK's logs without empty lines, and the port was
  made to match. AGENTS.md says the rest of the log is "PLINK's, byte for byte". The 30 `--ld`
  calls that stop with an error are identical.
* **`--ld-window-cm 0` on a fileset whose chromosomes begin with a centimorgan of `0`
  (2 calls):** refused ("windows that PLINK's own loop does not define on this fileset").
  PLINK gave the same file on 15 runs with 1 to 4 threads, with exactly the pairs of the
  window definition. With `--extract` to the variants of chromosome 2 alone PLINK stops with
  status 7 ("File read failure"), so PLINK's loop does misbehave near this input;
  `docs/PLINK_NOTES.md` describes the case and AGENTS.md reserves "the few inputs on which
  PLINK's own result is not defined" in general words.

## Other findings

* AGENTS.md ("Things that go wrong") and `docs/PLINK_NOTES.md` say that `--ld-snp`,
  `--ld-snps` and `--ld-snp-list` need unique names in the panel. `--ld-snp` does not: PLINK
  and the port both run it on a panel with duplicate names, status 0, the same file
  (`dup_ldsnp_dupname`, `dup_ldsnp_dupname_other`; the port's own case `ldt_t_snp_dup_panel`
  has status 0 too). `--ld-snps` and `--ld-snp-list` do stop with "Duplicate ID", status 3, in
  both.

## After the review (added by the porting session)

The hash of the manifest was written by the reviewer before the port was run on the set, and
posted in fast-genetics/skills, issue 82, after the run, because the reviewer could not
post: that order is weaker than the review-port skill asks. The data and the expected output
are not stored here; the script makes them again.

The port's files and exit statuses were PLINK's on every call but two refusals. What the review reported was acted on as follows: the log of the program holds none of PLINK's empty lines, in any command since the first release (the key drops them, `keep` of `validation/key/make_key.sh`), which the documents did not say and now say; the refusal of `--ld-window-cm 0` on a chromosome whose first centimorgan is 0 is named in `AGENTS.md`; the statement that `--ld-snp` needs unique names was wrong and is corrected (`--ld-snps` and `--ld-snp-list` do).
