// SPDX-License-Identifier: GPL-3.0-or-later
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! The repeated singleton cases of plink2 2.0.0-b.1.4, --r-unphased square bin4 ref-based.
//! The first variant has one copy of A1 and the second has one copy of A2.
//! At 625 calls, division in place of reciprocal multiplication keeps both.
//! At 648 calls it wrongly drops the first variant.
use fast_plink2::Genotypes;

#[test]
fn singleton_filter_at_the_threshold() {
    for (called, maf, expected) in [
        (1000, 0.0005, [false, true]),
        (625, 0.0008, [false, true]),
        (648, 0.0007716049382716049, [true, true]),
    ] {
        let mut raw = vec![0x55; 3 * 250]; // missing, including the entire third row
        for (row, hom) in raw.chunks_mut(250).zip([3u8, 0]) {
            for s in 0..called {
                let gt = if s == 0 { 2 } else { hom };
                row[s / 4] ^= (1 ^ gt) << (2 * (s % 4));
            }
        }
        let g = Genotypes::new(raw, 3, 1000);
        assert_eq!([0, 1].map(|i| g.passes_maf_v2(i, maf)), expected, "{called} calls");
        assert_eq!(g.maf_v2(2), 0.5);
        assert!(g.passes_maf_v2(2, 0.5));
        if called == 1000 {
            // The old methods remain A1-first for callers pinned to their output.
            assert_eq!([0, 1].map(|i| g.passes_maf(i, maf)), [true, false]);
            assert_eq!(g.maf(0).to_bits(), g.maf_v2(1).to_bits());
            assert_eq!(g.maf(1).to_bits(), g.maf_v2(0).to_bits());
        }
    }
}
