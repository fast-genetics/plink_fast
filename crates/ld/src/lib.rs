// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE. Taken from
// mr_fast's crates/plink at commit 2a4cec6.
//! PLINK 1.9 `--clump` and `--r square` on a PLINK 1 binary fileset, with the same bytes in
//! PLINK's files and the same lines in its log. PLINK is not needed.
//!
//! * `panel`: the fileset (`Panel::open`), from `fast_plink`.
//! * `clump`: `plink --clump` (`plink_clump`), `phase`: its r2 of two variants.
//! * `ldmat`: `plink --extract --r square --keep-allele-order` (`ld_matrix`, `plink_r_square`).
//! * `order`: an order a caller may impose among the index candidates before PLINK's own.
//! * `numfmt`, `wrap`: PLINK's numbers and log lines, from `fast_plink`.
//!
//! Every computation has a plain path, which follows PLINK step by step on one thread, and a
//! fast path that gives the same bytes sooner; a `Run` chooses (`Panel::open_with`,
//! `plink_clump_with`, `plink_r_square_with`).
//!
//! What is refused with a message that starts with "plink_fast: not ported" (a status of
//! -1), instead of being computed some other way:
//! * a panel with a variant on X, Y, XY or MT, with a `#CHROM` header line in its `.bim` file,
//!   or whose `.bed` file is not variant-major: PLINK's rules for these are not ported;
//! * a `--clump` file in which a variant has several lines and the last of them has a
//!   p-value that reads as "nan" (PLINK itself reads past the end of a list there);
//! * a parameter that PLINK's command line would take for a flag ("-Inf"), `--clump-kb nan`.
pub mod clump;
pub mod clump_opts;
pub mod ldmat;
pub mod ldrep;
pub mod order;
pub mod phase;
pub mod prune;
pub mod twolocus;

pub use fast_plink::{numfmt, panel, par, wrap};

pub use clump::{plink_clump, plink_clump_with, ClumpResult, GenoCache};
pub use ldmat::{ld_matrix, ld_matrix_v2, plink_r_square, plink_r_square_v2, plink_r_square_with, plink_r_square_with_v2, LdResult, Triangle};
pub use panel::{Panel, Run, Stop};
