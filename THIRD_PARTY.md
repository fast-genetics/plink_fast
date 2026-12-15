# Third-party work this repository is built on

plink_fast is distributed under the GNU General Public License, version 3 or (at your option)
any later version (see `LICENSE`). Its routines follow the code of other projects operation
for operation. This file lists, per part, the files that were followed. (The two sections
below are those of fast_core's `THIRD_PARTY.md` at commit 77841bb, from which the crates
were taken, with the files followed for the parts that were added here since.)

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

* `crates/ld/src/clump_opts.rs` (the options of `--clump`, several files): `plink_ld.c`
  (`clump_reports`, `update_clump_histo`), `plink.c` (the reading of the `--clump...` flags
  in `main`, `alloc_and_flatten`, `alloc_and_flatten_comma_delim`, `enforce_param_ct_range`).

* `crates/ld/src/ldrep.rs` (the LD matrices and the LD table) and `crates/cli/src/ldtab.rs`
  (their command line): `plink_ld.c` (`ld_report`, `ld_report_matrix`, `ld_matrix_emitn`,
  `ld_block_thread`, `ld_report_regular`, `ld_regular_emitn`, `ld_report_dprime`,
  `ld_dprime_thread`, and `em_phase_hethet` through `phase.rs`), `plink.c` (the flags `--ld`,
  `--ld-snp`, `--ld-snp-list`, `--ld-snps`, `--ld-window`, `--ld-window-kb`,
  `--ld-window-cm`, `--ld-window-r2`, `--r`, `--r2` in `main`, the checks after the flag
  loop, `parse_next_range`, `parse_name_ranges`, `enforce_param_ct_range`,
  `calc_marker_reverse_bin` and the order of the steps), `plink_common.c` and `.h`
  (`window_back`, `window_forward`, `uint32arr_greater_than`, `doublearr_greater_than`,
  `string_range_list_to_bitarr2`, `scan_token_ct_len`, `scan_posint_cappedx`, the
  constants), `plink_data.c` (`load_bim`, the centimorgan column), `plink_filter.c`
  (`calc_freqs_and_hwe`), `plink_misc.c` (`calc_plink_maxsnp`).

* `crates/ld/src/twolocus.rs` (`--ld`): `plink_ld.c` (`twolocus`), `plink_common.c`
  (`cubic_real_roots`, `dtoa_f_w9p6`, `dtoa_f_w9p6_spaced`, `dtoa_f_w9p6_clipped`),
  `plink_stats.c` (`SNPHWE2`).

* `crates/ld/src/prune.rs` (`--indep-pairwise`, `--indep-pairphase`): `plink_ld.c`
  (`ld_process_load`, `ld_prune_start_chrom`, `ld_prune_write`, `ld_prune`,
  `indep_pairphase`, and `em_phase_hethet` through `phase.rs`), `plink.c` (the reading of the
  two flags and the dispatch), `plink_common.c` (`chrom_window_max`, `scan_posint_capped`,
  `scan_posint_cappedx`), `plink_filter.c` (the allele frequencies and the reversal of
  alleles: `calc_freqs_and_hwe`, `calc_marker_reverse_bin`).

  The cases of these four files in the key of the program (`tests/key/expected`) hold what
  PLINK 1.9 v1.90b7.2 writes for synthetic filesets.

## plink2 2.0.0-b.1.4 (GPL-3.0-or-later, Christopher Chang)

* `crates/plink2`: susie_fast's `src/panel.rs` and the two bit-counting loops of its
  `src/simd.rs` (commit 7eed6d0). The arithmetic of the correlation follows plink2's
  `ComputeR2` and `VcorMatrixThread`; the filesets and matrices of its key were made by
  plink2 2.0.0-b.1.4.

* `crates/cli/src/ld2.rs` (plink2's command line for that matrix, and `plink_fast ld`): no
  file of plink2 was followed. Which variants plink2 keeps, in which order, and where and
  with which exit status it stops was taken from running the pinned executable (the build
  of `container/original/plink2_original.def`); the key `tests/key2/expected` was made by
  that executable, and holds its files and, where it stops, its messages. The arithmetic is
  that of `crates/plink2`, above. The program's own log and messages for this command are
  written after plink2's wording and are not plink2's text.

## Zstandard input

The plink2 command reads Zstandard variant lists with `ruzstd` and verifies frame checksums with its `twox-hash` dependency. Both use the MIT licence.

```text
MIT License

Copyright (c) 2019 Moritz Borcherding

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

```

```text
The MIT License (MIT)

Copyright (c) 2015 Jake Goulding

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

```
