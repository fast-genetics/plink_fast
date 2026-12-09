# The public campaign

PLINK 1.9 and plink_fast on the same public data, every file compared byte for byte and
every run timed. Everything here is public and free to download.

**The data.** Both are made by the public campaign of
[mr_fast](https://github.com/fast-genetics/mr_fast) (`validation/public` there):

* The panel: 1000 Genomes phase 3, European samples (503 people, 8,550,156 variants), the
  PLINK fileset that the ieugwasr documentation points to for local clumping.
  `01_download.sh DATA_DIR` of mr_fast fetches it to `DATA_DIR/panel/EUR.{bed,bim,fam}`.
* The table: variants, p-values and gene ids of gene expression in blood (eQTL Catalogue),
  4,564 genes with 709,545 rows, as mr_fast's `03_run_qtl.R` (stage `instruments`) writes it
  to `QTL_DIR/work/clumped/in.tsv` (columns `rsid`, `pval`, `id`).

**PLINK.** The pinned build, v1.90b7.2 64-bit (11 Dec 2023), from
<https://www.cog-genomics.org/plink/1.9/>. The script stops on any other.

**Running it.**

```bash
cargo build --release
python3 validation/public/campaign.py --plink /path/plink --plink-fast target/release/plink_fast \
    --bfile DATA_DIR/panel/EUR --table QTL_DIR/work/clumped/in.tsv --work WORK --every 9 --jobs 4
```

`--every N` takes every N-th trait of the sorted ids (9 gives 508 traits; 1 gives all, about
four CPU hours of PLINK). The script's own header says what is run and compared. It writes
`WORK/runs.tsv` (one line per run: exit status, wall time, CPU time, peak memory) and
`WORK/summary.tsv`, and exits 1 if any exit status, `.clumped` file or log differs from
PLINK's. The results of the run that the documents quote are in `docs/results/`.

**The LD matrix.** `ld_campaign.py` takes the same arguments (`--every 23` by default) and
compares `--extract FILE --r square --keep-allele-order` for the variants of every N-th trait
and for windows of the panel; it writes `WORK/ld_runs.tsv` and `WORK/ld_summary.tsv`.

**The parts added after 0.3.0.** `parts_campaign.py PART` runs one of four parts on the same
panel and table: `clump` (the options of `--clump`), `ld` (the LD reports of PLINK 1.9),
`prune` (`--indep-pairwise`, `--indep-pairphase`) and `plink2` (the matrix of
`--r-unphased ... ref-based` and `plink_fast ld`). The last needs the pinned plink2,
2.0.0-b.1.4 (`container/original/plink2_original.def`), as `--plink2`.

```bash
for part in clump ld prune plink2; do
  python3 validation/public/parts_campaign.py $part --plink /path/plink --plink2 /path/plink2 \
      --plink-fast target/release/plink_fast --bfile DATA_DIR/panel/EUR \
      --table QTL_DIR/work/clumped/in.tsv --work WORK
done
```

Every case is run by the original with one thread and with four, and by plink_fast on the
plain path, with one thread and with four, one run at a time; the script's header lists the
cases. PLINK's filters are not in plink_fast, so the script cuts one fileset per chromosome
from the panel with PLINK itself (`--chr N --keep-allele-order --make-bed`, into `WORK/chr`)
and gives that fileset to both programs. It writes `WORK/PART_runs.tsv`,
`WORK/PART_cases.tsv` (the command line of every case) and `WORK/PART_summary.tsv`, and
exits 1 if any exit status, file or log differs. The tables of the run that the documents
quote are `docs/results/parts_*`. Peak memory is the
`ru_maxrss` of the child process, which is never below that of the process that started it:
the runs are started by a small helper (about 10 MB), so values near that are the helper's
floor, not the program.

**Simulated cohorts.** `validation/synthetic/scaling.py` (its header says how) makes the
cohorts of `validation/synthetic/cohorts.tsv` with `simulate.py` there and times one command
of every part on each; `validation/bench_report.py` turns the tables of both into the tables
and charts of `docs/BENCHMARKS.md`.
