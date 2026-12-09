// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE. Taken from
// mr_fast's crates/plink at commit 2a4cec6.
//! The haplotype frequencies of two variants from their table of genotype counts, by maximum
//! likelihood, as `--clump` needs them for r2. Follows plink_ld.c (`em_phase_hethet_nobase`,
//! `em_phase_hethet`, `calc_lnlike`) and plink_common.c (`cubic_real_roots`), operation for
//! operation. `acos`, `cos`, `pow` and `log` are glibc's, from `fast_libm`, so that every
//! platform gives the same bits.
//! The constants are written as plink_common.h writes them.
#![allow(clippy::excessive_precision, clippy::approx_constant)]

use fast_libm::Glibc;

const EPSILON: f64 = 0.000000000931322574615478515625;
const SMALLISH_EPSILON: f64 = 0.00000000002910383045673370361328125;
pub const SMALL_EPSILON: f64 = 0.00000000000005684341886080801486968994140625;
const PI: f64 = 3.1415926535897932;

/// The real roots of x^3 + a x^2 + b x + c, in increasing order, a multiple root once.
/// Returns how many there are.
fn cubic_real_roots(coef_a: f64, coef_b: f64, coef_c: f64, solutions: &mut [f64; 3]) -> usize {
    let a2 = coef_a * coef_a;
    let qq = (a2 - 3.0 * coef_b) * (1.0 / 9.0);
    let rr = (2.0 * a2 * coef_a - 9.0 * coef_a * coef_b + 27.0 * coef_c) * (1.0 / 54.0);
    let r2 = rr * rr;
    let q3 = qq * qq * qq;
    let adiv3 = coef_a * (1.0 / 3.0);
    if r2 < q3 {
        // three real roots
        let mut sq = qq.sqrt();
        let mut dxx = (rr / (qq * sq)).glibc_acos() * (1.0 / 3.0);
        sq *= -2.0;
        solutions[0] = sq * dxx.glibc_cos() - adiv3;
        solutions[1] = sq * (dxx + (2.0 * PI / 3.0)).glibc_cos() - adiv3;
        solutions[2] = sq * (dxx - (2.0 * PI / 3.0)).glibc_cos() - adiv3;
        // now sort and check for within-epsilon equality
        if solutions[0] > solutions[1] {
            dxx = solutions[0];
            solutions[0] = solutions[1];
            if dxx > solutions[2] {
                solutions[1] = solutions[2];
                solutions[2] = dxx;
            } else {
                solutions[1] = dxx;
            }
            if solutions[0] > solutions[1] {
                dxx = solutions[0];
                solutions[0] = solutions[1];
                solutions[1] = dxx;
            }
        } else if solutions[1] > solutions[2] {
            dxx = solutions[1];
            solutions[1] = solutions[2];
            solutions[2] = dxx;
        }
        if solutions[1] - solutions[0] < EPSILON {
            solutions[1] = solutions[2];
            return if solutions[1] - solutions[0] < EPSILON { 1 } else { 2 };
        }
        return if solutions[2] - solutions[1] < EPSILON { 2 } else { 3 };
    }
    let mut dxx = -(rr.abs() + (r2 - q3).sqrt()).glibc_powf(1.0 / 3.0);
    if dxx == 0.0 {
        solutions[0] = -adiv3;
        return 1;
    }
    if rr < 0.0 { dxx = -dxx; }
    let sq = qq / dxx;
    solutions[0] = dxx + sq - adiv3;
    if (dxx - sq).abs() >= EPSILON * 8.0 { return 1; }
    if dxx >= 0.0 {
        solutions[1] = solutions[0];
        solutions[0] = -dxx - adiv3;
    } else {
        solutions[1] = -dxx - adiv3;
    }
    2
}

#[allow(clippy::too_many_arguments)]
fn calc_lnlike(known11: f64, known12: f64, known21: f64, known22: f64, center_ct_d: f64,
               mut freq11: f64, mut freq12: f64, mut freq21: f64, mut freq22: f64, half_hethet_share: f64, freq11_incr: f64) -> f64 {
    freq11 += freq11_incr;
    freq22 += freq11_incr;
    freq12 += half_hethet_share - freq11_incr;
    freq21 += half_hethet_share - freq11_incr;
    let mut lnlike = center_ct_d * (freq11 * freq22 + freq12 * freq21).glibc_ln();
    if known11 != 0.0 { lnlike += known11 * freq11.glibc_ln(); }
    if known12 != 0.0 { lnlike += known12 * freq12.glibc_ln(); }
    if known21 != 0.0 { lnlike += known21 * freq21.glibc_ln(); }
    if known22 != 0.0 { lnlike += known22 * freq22.glibc_ln(); }
    lnlike
}

/// The frequencies PLINK derives from the 3 x 3 table of two variants.
#[derive(Clone, Copy, Debug)]
pub struct Freqs {
    pub freq1x: f64,
    pub freq2x: f64,
    pub freqx1: f64,
    pub freqx2: f64,
    pub freq11: f64,
}

/// `em_phase_hethet_nobase` for autosomes. `counts[3 i + j]` is the number of samples with
/// genotype i at the first variant and j at the second (0: two copies of the first allele,
/// 1: one, 2: none), among the samples called at both. None when a variant shows one allele
/// only among them.
pub fn em_phase_hethet(counts: &[u32; 9]) -> Option<Freqs> {
    let known11 = (2 * counts[0] + counts[1] + counts[3]) as f64;
    let known12 = (2 * counts[2] + counts[1] + counts[5]) as f64;
    let known21 = (2 * counts[6] + counts[3] + counts[7]) as f64;
    let known22 = (2 * counts[8] + counts[5] + counts[7]) as f64;
    em_phase_known(known11, known12, known21, known22, counts[4])
}

/// The body of `em_phase_hethet` from the four sums of known haplotypes on: PLINK's
/// `em_phase_hethet()` itself, for autosomes. `indep_pairphase` hands over sums that are not
/// those of a table (prune.rs), which is why they are an argument here.
pub(crate) fn em_phase_known(known11: f64, known12: f64, known21: f64, known22: f64, center_ct: u32) -> Option<Freqs> {
    let center_ct_d = center_ct as i32 as f64;
    let twice_tot = known11 + known12 + known21 + known22 + 2.0 * center_ct_d;
    let mut sol_start_idx = 0usize;
    let mut sol_end_idx;
    let mut solutions = [0.0f64; 3];
    if twice_tot == 0.0 { return None; }
    let twice_tot_recip = 1.0 / twice_tot;
    let mut freq11 = known11 * twice_tot_recip;
    let freq12 = known12 * twice_tot_recip;
    let freq21 = known21 * twice_tot_recip;
    let freq22 = known22 * twice_tot_recip;
    let prod_1122 = freq11 * freq22;
    let prod_1221 = freq12 * freq21;
    let half_hethet_share = center_ct_d * twice_tot_recip;
    let freq1x = freq11 + freq12 + half_hethet_share;
    let freq2x = 1.0 - freq1x;
    let freqx1 = freq11 + freq21 + half_hethet_share;
    let freqx2 = 1.0 - freqx1;
    if center_ct != 0 {
        if prod_1122 != 0.0 || prod_1221 != 0.0 {
            sol_end_idx = cubic_real_roots(0.5 * (freq11 + freq22 - freq12 - freq21 - 3.0 * half_hethet_share),
                0.5 * (prod_1122 + prod_1221 + half_hethet_share * (freq12 + freq21 - freq11 - freq22 + half_hethet_share)),
                -0.5 * half_hethet_share * prod_1122, &mut solutions);
            while sol_end_idx != 0 && solutions[sol_end_idx - 1] > half_hethet_share + SMALLISH_EPSILON { sol_end_idx -= 1; }
            while sol_start_idx < sol_end_idx && solutions[sol_start_idx] < -SMALLISH_EPSILON { sol_start_idx += 1; }
            if sol_start_idx == sol_end_idx {
                // the lost root is a double root at one of the boundary points
                sol_start_idx = 0;
                sol_end_idx = 2;
                solutions[0] = 0.0;
                solutions[1] = half_hethet_share;
            } else {
                if solutions[sol_start_idx] < 0.0 { solutions[sol_start_idx] = 0.0; }
                if solutions[sol_end_idx - 1] > half_hethet_share { solutions[sol_end_idx - 1] = half_hethet_share; }
            }
        } else {
            solutions[0] = 0.0;
            let nonzero_freq_xx = freq11 + freq22;
            let nonzero_freq_xy = freq12 + freq21;
            if (nonzero_freq_xx + SMALLISH_EPSILON < half_hethet_share + nonzero_freq_xy) && (nonzero_freq_xy + SMALLISH_EPSILON < half_hethet_share + nonzero_freq_xx) {
                sol_end_idx = 3;
                solutions[1] = (half_hethet_share + nonzero_freq_xy - nonzero_freq_xx) * 0.5;
                solutions[2] = half_hethet_share;
            } else {
                sol_end_idx = 2;
                solutions[1] = half_hethet_share;
            }
        }
        let mut best_sol = solutions[sol_start_idx];
        if sol_end_idx > sol_start_idx + 1 {
            // select largest log likelihood
            let mut best_lnlike = calc_lnlike(known11, known12, known21, known22, center_ct_d, freq11, freq12, freq21, freq22, half_hethet_share, best_sol);
            let mut cur_sol_idx = sol_start_idx + 1;
            loop {
                let incr_1122 = solutions[cur_sol_idx];
                let cur_lnlike = calc_lnlike(known11, known12, known21, known22, center_ct_d, freq11, freq12, freq21, freq22, half_hethet_share, incr_1122);
                if cur_lnlike > best_lnlike {
                    best_lnlike = cur_lnlike;
                    best_sol = incr_1122;
                }
                cur_sol_idx += 1;
                if cur_sol_idx >= sol_end_idx { break; }
            }
        }
        freq11 += best_sol;
    } else if prod_1122 == 0.0 && prod_1221 == 0.0 {
        return None;
    }
    Some(Freqs { freq1x, freq2x, freqx1, freqx2, freq11 })
}

/// The signed r2 of `clump_reports`: |D| D / (p1 p2 q1 q2) with the frequencies above, 0 when
/// |D| is below PLINK's small epsilon. None when the frequencies do not exist.
pub fn clump_r2(counts: &[u32; 9]) -> Option<f64> {
    let f = em_phase_hethet(counts)?;
    let freq11_expected = f.freqx1 * f.freq1x;
    let dxx = f.freq11 - freq11_expected;
    let mut cur_r2 = dxx.abs();
    if cur_r2 >= SMALL_EPSILON {
        cur_r2 = cur_r2 * dxx / (freq11_expected * f.freq2x * f.freqx2);
    } else {
        cur_r2 = 0.0;
    }
    Some(cur_r2)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `em_phase_hethet` as released up to 0.3.0, word for word: the reference of
    /// `the_split_routine_gives_the_released_bits`.
    fn em_phase_hethet_released(counts: &[u32; 9]) -> Option<Freqs> {
        let known11 = (2 * counts[0] + counts[1] + counts[3]) as f64;
        let known12 = (2 * counts[2] + counts[1] + counts[5]) as f64;
        let known21 = (2 * counts[6] + counts[3] + counts[7]) as f64;
        let known22 = (2 * counts[8] + counts[5] + counts[7]) as f64;
        let center_ct = counts[4];
        let center_ct_d = center_ct as i32 as f64;
        let twice_tot = known11 + known12 + known21 + known22 + 2.0 * center_ct_d;
        let mut sol_start_idx = 0usize;
        let mut sol_end_idx;
        let mut solutions = [0.0f64; 3];
        if twice_tot == 0.0 { return None; }
        let twice_tot_recip = 1.0 / twice_tot;
        let mut freq11 = known11 * twice_tot_recip;
        let freq12 = known12 * twice_tot_recip;
        let freq21 = known21 * twice_tot_recip;
        let freq22 = known22 * twice_tot_recip;
        let prod_1122 = freq11 * freq22;
        let prod_1221 = freq12 * freq21;
        let half_hethet_share = center_ct_d * twice_tot_recip;
        let freq1x = freq11 + freq12 + half_hethet_share;
        let freq2x = 1.0 - freq1x;
        let freqx1 = freq11 + freq21 + half_hethet_share;
        let freqx2 = 1.0 - freqx1;
        if center_ct != 0 {
            if prod_1122 != 0.0 || prod_1221 != 0.0 {
                sol_end_idx = cubic_real_roots(0.5 * (freq11 + freq22 - freq12 - freq21 - 3.0 * half_hethet_share),
                    0.5 * (prod_1122 + prod_1221 + half_hethet_share * (freq12 + freq21 - freq11 - freq22 + half_hethet_share)),
                    -0.5 * half_hethet_share * prod_1122, &mut solutions);
                while sol_end_idx != 0 && solutions[sol_end_idx - 1] > half_hethet_share + SMALLISH_EPSILON { sol_end_idx -= 1; }
                while sol_start_idx < sol_end_idx && solutions[sol_start_idx] < -SMALLISH_EPSILON { sol_start_idx += 1; }
                if sol_start_idx == sol_end_idx {
                    // the lost root is a double root at one of the boundary points
                    sol_start_idx = 0;
                    sol_end_idx = 2;
                    solutions[0] = 0.0;
                    solutions[1] = half_hethet_share;
                } else {
                    if solutions[sol_start_idx] < 0.0 { solutions[sol_start_idx] = 0.0; }
                    if solutions[sol_end_idx - 1] > half_hethet_share { solutions[sol_end_idx - 1] = half_hethet_share; }
                }
            } else {
                solutions[0] = 0.0;
                let nonzero_freq_xx = freq11 + freq22;
                let nonzero_freq_xy = freq12 + freq21;
                if (nonzero_freq_xx + SMALLISH_EPSILON < half_hethet_share + nonzero_freq_xy) && (nonzero_freq_xy + SMALLISH_EPSILON < half_hethet_share + nonzero_freq_xx) {
                    sol_end_idx = 3;
                    solutions[1] = (half_hethet_share + nonzero_freq_xy - nonzero_freq_xx) * 0.5;
                    solutions[2] = half_hethet_share;
                } else {
                    sol_end_idx = 2;
                    solutions[1] = half_hethet_share;
                }
            }
            let mut best_sol = solutions[sol_start_idx];
            if sol_end_idx > sol_start_idx + 1 {
                // select largest log likelihood
                let mut best_lnlike = calc_lnlike(known11, known12, known21, known22, center_ct_d, freq11, freq12, freq21, freq22, half_hethet_share, best_sol);
                let mut cur_sol_idx = sol_start_idx + 1;
                loop {
                    let incr_1122 = solutions[cur_sol_idx];
                    let cur_lnlike = calc_lnlike(known11, known12, known21, known22, center_ct_d, freq11, freq12, freq21, freq22, half_hethet_share, incr_1122);
                    if cur_lnlike > best_lnlike {
                        best_lnlike = cur_lnlike;
                        best_sol = incr_1122;
                    }
                    cur_sol_idx += 1;
                    if cur_sol_idx >= sol_end_idx { break; }
                }
            }
            freq11 += best_sol;
        } else if prod_1122 == 0.0 && prod_1221 == 0.0 {
            return None;
        }
        Some(Freqs { freq1x, freq2x, freqx1, freqx2, freq11 })
    }

    /// From 0.4.0 on `em_phase_hethet` computes its four sums and hands them to
    /// `em_phase_known`, which is the rest of the released body. On fresh tables of every
    /// size the two forms must give the same bits.
    #[test]
    fn the_split_routine_gives_the_released_bits() {
        let mut st = 0x9E3779B97F4A7C15u64;
        let mut next = move || { st ^= st << 13; st ^= st >> 7; st ^= st << 17; st };
        let bits = |f: Option<Freqs>| f.map(|f| [f.freq1x, f.freq2x, f.freqx1, f.freqx2, f.freq11].map(f64::to_bits));
        let (mut with, mut without) = (0u32, 0u32);
        for k in 0..400_000u32 {
            // cells up to 3, 15, 255, 4,095 or a million, and tables with many empty cells
            let top = [4u64, 16, 256, 4096, 1_000_001][(k % 5) as usize];
            let mut c = [0u32; 9];
            for x in c.iter_mut() { *x = if (k / 5) % 3 == 0 && next() % 3 == 0 { 0 } else { (next() % top) as u32 }; }
            let (new, old) = (bits(em_phase_hethet(&c)), bits(em_phase_hethet_released(&c)));
            assert_eq!(new, old, "table {c:?}");
            if new.is_some() { with += 1 } else { without += 1 }
        }
        assert!(with > 300_000 && without > 100, "{with} {without}");
    }
}
