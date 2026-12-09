# Held-out set: the options of `--clump` (9 December 2026)

Made by a reviewer that had not seen the tests, the key or the source of plink_fast before
the set was fixed, with PLINK 1.9 v1.90b7.2 (the executable whose SHA-256,
`03ed6dd8882fddee7a89396c59ea56e4b17bbc4411d3049910e5d713fc8a135f`, is the one
`container/original/plink_original.def` checks; it was run outside the container). Run on
the plink_fast binary with SHA-256
`77206d25e2bfcf5a78aa4ed84c016605bcb1f709ca0b4ae7378d4bff1a3a29a9`. The model and harness that
ported and that reviewed: left for the maintainer to fill in.

Scope: several `--clump` files in one clumping, `--clump-p2`, `--clump-field`,
`--clump-snp-field`, `--clump-index-first`, `--clump-replicate`, `--clump-allow-overlap`,
`--clump-verbose`, `--clump-best`, `--clump-annotate`, and `--clump-p2` in
`plink_fast clump`. The refusals of `--clump-range`, `--clump-range-border` and a gzip file
with options are in the set as documented refusals.

| File | Holds |
|---|---|
| `make_set.py` | makes the inputs in `data/` and `calls.tsv` (seed 20261209): a simulated panel of 400 people and 6,000 variants on chromosomes 2, 5 and 11 (`simulate.py` of the port-tool skill, seed 7351, alleles of one to ten letters written into the `.bim`), the same with one name twice, and two windows of the 1000 Genomes European panel cut by PLINK (chr9:21.9-22.2 Mb, chr16:53.7-54.0 Mb); summary statistics of simulated traits on them, with other column names, extra columns, names not in the panel, `NA` and `.` p-values, short lines, blank lines, leading spaces, a variant on two lines, p-values of 0 and `1e-400`, ties, CRLF, files in an order other than the panel's; error files; three tables for `plink_fast clump` |
| `calls.tsv` | 389 calls: 77 targeted (with the error inputs and the three documented refusals), 300 drawn with the seed (each option alone once, then random sets of them on random files), and 12 of `plink_fast clump` |
| `common.py` | the rule for the log, the runner |
| `run_orig.py` | runs PLINK twice on every call (all 389 reproduced) and stores `expected/` |
| `make_manifest.py`, `manifest.tsv` | the SHA-256 of the scripts, of every input and of every expected file. SHA-256 of `manifest.tsv`: `6599159889e880a3b8a87f18809460f2363fc8023d1e88bd7755f1e1a1482c66`, written down before plink_fast was run on the set |
| `run_port.py`, `compare.py` | plink_fast on every call with `--threads 4`, `--threads 1` and `--plain`; the comparison |
| `results_first_run.tsv` | the first run: one line per call and mode |

## What is compared (fixed before the run)

* `--clump` calls: the exit status; the set of files written (all but the log and `.nosex`)
  and every byte of each; the log under the rule of the documents, applied to both logs
  (PLINK's from the line after its list of options, without the host, directory, times,
  seed, memory and thread lines, the `.nosex` line, the allele frequency and genotyping-rate
  lines, the phenotype lines, and blank lines at either end). In addition the port's raw log
  was compared with PLINK's filtered log ("strict"); it was the same in every call.
* `plink_fast clump`: PLINK is run once per trait on `<id>.txt` (header `SNP P`, the rows of
  the trait as written). Compared: the exit status (1 when PLINK stops on a trait), every byte
  of `--plink-files DIR/<id>.clumped`, `PREFIX.clumped.tsv` field by field against `id` and
  the whitespace-separated fields of PLINK's file, and in `PREFIX.traits.tsv` the order of
  the traits, the status, the number of clumps and PLINK's error message. With `--clump-p2`
  below `--clump-p1` (`m_p2_below_p1`) exit 2 without output, or exit 1 with status 5 for
  every trait, were both accepted (the documents allow either reading).
* Refusals (status 2 and a line starting with `plink_fast:`) are counted apart: on the
  three calls declared beforehand (`r_gz_opts`, `r_range`, `r_range_border`) a refusal is
  as documented; elsewhere it would be a failure.
* Declared undefined beforehand: `t_annot_absent` (one `--clump-annotate` column absent from
  the file: PLINK pads the empty annotation by reading past its end, plink_ld.c 13830 and
  13914). Reported, not counted.
* That the comparison can fail was shown by changing one byte of one expected `.clumped` and
  one field of one expected trait file: both were reported, with line and field.

## First run

389 calls, each in three modes (1,167 runs). 385 calls identical to PLINK in all three
modes; 3 refused as documented in all three modes; `t_annot_absent` identical too (PLINK's
bytes on this machine). No call differed, no call was refused that the documents say is
ported, and no call gave a result where the documents say the program refuses.

## Running it again

```bash
export PLINK=/path/to/plink EUR=/path/to/EUR SIMULATE=/path/to/simulate.py PLINK_FAST=/path/to/plink_fast
python3 make_set.py && python3 run_orig.py && python3 make_manifest.py   # compare the hash above
python3 run_port.py && python3 compare.py
```

The inputs (the panels are 6 MB) and PLINK's files are made again by the scripts; the hash
of the manifest says whether they came out the same.

## After the review (added by the porting session)

The hash of the manifest was written by the reviewer before the port was run on the set, and
posted in fast-genetics/skills, issue 82, after the run, because the reviewer could not
post: that order is weaker than the review-port skill asks. The data and the expected output
are not stored here; the script makes them again.

No call differed. Of what the reviewer read: the 11 spaces for one annotation column that is absent from a file stay reproduced as PLINK wrote them in every run made, and `docs/PLINK_NOTES.md` now says exactly which byte PLINK reads there; a gzip-compressed file on the one-file route is unchanged and stays in "Things that go wrong".
