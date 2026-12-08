// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE. Taken from
// mr_fast's crates/plink at commit 2a4cec6.
//! An order among the index candidates of a clumping that the caller may impose before
//! PLINK's own (mr_fast's change `clump-tiny-p` uses it). Without ranks the order is PLINK's.
use std::collections::HashMap;

/// The order of the index candidates with the change: those with a rank first, by rank, then
/// by their place in the panel; the others as `original` orders them. `marker` gives the
/// number of a candidate's variant in the panel.
pub fn sort_candidates(order: &mut [(f64, usize)], marker: &dyn Fn(usize) -> usize, ranks: &HashMap<usize, u32>) {
    use std::cmp::Ordering::{Greater, Less};
    order.sort_by(|a, b| {
        let (ma, mb) = (marker(a.1), marker(b.1));
        match (ranks.get(&ma), ranks.get(&mb)) {
            (Some(x), Some(y)) => x.cmp(y).then(ma.cmp(&mb)),
            (Some(_), None) => Less,
            (None, Some(_)) => Greater,
            // clump_reports: the sign of the difference of two p-values, then the place in the panel
            (None, None) => { let cc = a.0 - b.0; if cc > 0.0 { Greater } else if cc < 0.0 { Less } else { ma.cmp(&mb) } }
        }
    });
}
