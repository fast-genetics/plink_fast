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
