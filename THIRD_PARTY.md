# Third-party work this repository is built on

plink_fast is distributed under the GNU General Public License, version 3 or (at your option)
any later version (see `LICENSE`). Its routines follow the code of other projects operation
for operation. This file lists, per part, the files that were followed. (The two sections
below are those of fast_core's `THIRD_PARTY.md` at commit 77841bb, from which the crates
were taken.)

## PLINK 1.9, v1.90b7.2 (GPL-3, Shaun Purcell and Christopher Chang)

* `crates/plink/src/` (`panel.rs`, `numfmt.rs`, `wrap.rs`): `plink_common.c` and `.h`
  (`dtoa_g` and its relatives, `wordwrap`, `get_chrom_code_raw`, `chrom_error`, `eval_affection`,
  `populate_id_htable`, `scan_double`, `scan_doublex`), `plink_data.c` (`load_bim`,
  `load_fam`), `plink_filter.c` (`calc_freqs_and_hwe`, for the allele PLINK counts),
  `plink_misc.c` (`calc_plink_maxsnp`), `plink.c` (the checks of the `.bed` file,
  `calc_marker_reverse_bin`). The answer key of the panel (`crates/plink/tests/fixtures/panel_key`)
  holds what PLINK 1.9 v1.90b7.2 writes for synthetic filesets.

* `crates/ld/src/` (`clump.rs`, `phase.rs`, `ldmat.rs`), taken from mr_fast's `crates/plink` at
  commit 2a4cec6: `plink_ld.c` (`clump_reports`, `update_clump_histo`, `em_phase_hethet`, and
  the correlation of `--r square`), with the command line of `plink.c`. The key of the
  program (`tests/key/expected`) holds what PLINK 1.9 v1.90b7.2 writes for a synthetic panel.

## plink2 2.0.0-b.1.4 (GPL-3.0-or-later, Christopher Chang)

* `crates/plink2`: susie_fast's `src/panel.rs` and the two bit-counting loops of its
  `src/simd.rs` (commit 7eed6d0). The arithmetic of the correlation follows plink2's
  `ComputeR2` and `VcorMatrixThread`; the filesets and matrices of its key were made by
  plink2 2.0.0-b.1.4.
