# The held-out set of 8 December 2026

Made by a reviewer that had not seen the tests of plink_fast, with PLINK 1.9 v1.90b7.2, and
run on plink_fast 0.2.1 (`first_run.tsv`) and, after the fixes, on 0.3.0 (`second_run.tsv`).
The account of it is in [docs/VALIDATION.md](../../../docs/VALIDATION.md#held-out-review).

| File | Holds |
|---|---|
| `make_set.py` | makes the inputs and runs PLINK (seed 20261208); stages `inputs`, `run`, `repro`, `manifest`, `all` |
| `calls.json` | the 439 calls with their arguments and inputs |
| `manifest.tsv` | per call: the SHA-256 of every input and of every file PLINK wrote, and PLINK's exit status. Its own SHA-256, `143e7de871f0022aa4c2e3c441db7fb7edd76a248a14a257692f0ab1660b37f3`, was posted before plink_fast was run on the set |
| `compare_rules.txt` | what is compared and which lines of the log are left out, written before the first run |
| `repro_result.txt` | PLINK run twice on 17 of the calls |
| `run_tool.py`, `compare.py` | run plink_fast on the calls; compare with PLINK's files |
| `first_run.tsv`, `second_run.tsv` | the comparison of each call, on 0.2.1 and on 0.3.0 |

The inputs and PLINK's files (0.8 GB) are not stored: `make_set.py` makes them again, and
`manifest.tsv` says whether they came out the same. To run the set:

```bash
mkdir work && cd work && cp ../validation/heldout/2026-12-08/* .
mkdir tools panels
ln -s /path/to/plink tools/plink                 # PLINK 1.9 v1.90b7.2 (container/original)
cp /path/to/simulate.py tools/simulate.py        # of the review-port skill (fast-genetics/skills)
for e in bed bim fam; do ln -s /path/to/EUR.$e panels/EUR.$e; done   # the panel of validation/public
python3 make_set.py all                          # about 2.5 CPU minutes; then compare the manifest's hash
python3 run_tool.py /path/to/plink_fast got
python3 compare.py got > result.tsv
```

The logs differ in every call under `compare_rules.txt`, which was written
from the wording the documents had then; see the account for why.
