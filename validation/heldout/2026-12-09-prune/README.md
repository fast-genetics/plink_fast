# Held-out set for LD pruning (`--indep-pairwise`, `--indep-pairphase`), 9 December 2026

Made by a reviewer that had not seen the tests, keys, validation, documents or source of
plink_fast before the set was fixed (only the four sections of AGENTS.md that the brief
allows and `plink_fast --help`), with PLINK 1.9 v1.90b7.2 (the executable whose SHA-256,
`03ed6dd8...135f`, `container/original/plink_original.def` checks). Model and harness of
the port and of the review: left for the maintainer to fill in.

| File | Holds |
|---|---|
| `make_set.py` | makes the inputs (seeded), the 301 calls (`calls.tsv`), runs PLINK on every call twice and writes `manifest.tsv` |
| `normlog.py` | which lines of PLINK's log are compared, fixed from the wording of AGENTS.md before the port was run |
| `manifest.tsv` | per call: what is expected (`ok`, or `refuse` where the documents say the program stops), PLINK's exit status, whether PLINK gave the same twice, the arguments, the SHA-256 of every input and of every file PLINK wrote (log normalised). Its SHA-256, `9575c9c97d0dcad61376e41d6bf28f6dda81b02ad978d4713884c24dcddad6ca`, was recorded before plink_fast was run on the set |
| `run_port.py`, `compare.py` | run plink_fast four ways (as typed, `--plain`, `--threads 1`, `--threads 4`); compare every file, the set of files and the exit status |
| `results.tsv` | the comparison of each call and way |

Inputs: four cohorts from `simulate.py` of the port-tool skill (LD from 0.98 to 0.999,
families, duplicates, missing calls up to 10 %, a rare spectrum, 6 to 300 people), a
hand-made set (copies, allele-swapped copies, monomorphic, all-missing, all-heterozygous and
very rare variants), variants of these (duplicate names, negative positions, an unsorted
and a split `.bim`, `chr` prefixes, centimorgans, positions in ties, parents named but
absent, odd phenotypes, one and two founders, one variant, chromosome 0, chromosomes 23 to
26, a five-column `.bim`, a bad centimorgan, a truncated and a sample-major `.bed`), and six
cuts of the 1000 Genomes phase 3 European panel (chromosomes 2, 6, 17, 21, and 9+15+19 in
one fileset; one with parents set). Calls: 128 drawn at random (mode, window in variants or
kb in every spelling, step, threshold, `--keep-allele-order`, `--extract`), every fileset
with the default options in both modes, the forms of the window and step, steps above the
window, `--extract` lists (CRLF, byte order mark, one line, names twice, absent, empty, two
files, the flag twice), PLINK's command-line errors, and the documented refusals.

To run again (from this directory):

```bash
PLINK=/path/to/plink SIMULATE=/path/to/simulate.py EUR=/path/to/EUR python3 make_set.py   # seconds; compare manifest.tsv's hash
PLINK_FAST=/path/to/plink_fast python3 run_port.py 2
python3 compare.py
```

Result on the binary with SHA-256 `77206d25...29a9` (one run, after a run whose working
directories were one level too deep, so that no input was found; see the report): 301
calls, 284 identical in all four ways, 15 refused as documented, 2 refused where the
documents do not say so (`x_two_files`, `m_S1magic`). PLINK gave the same files twice on
every call.

## After the review (added by the porting session)

The hash of the manifest was written by the reviewer before the port was run on the set, and
posted in fast-genetics/skills, issue 82, after the run, because the reviewer could not
post: that order is weaker than the review-port skill asks. The data and the expected output
are not stored here; the script makes them again.

No result differed. Two refusals were not as documented: `--extract A B` now gives PLINK's own error (status 5; cases `usage_extract_two*` of the key), and `AGENTS.md` now says that a sample-major `.bed` file is refused.
