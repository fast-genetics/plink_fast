// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! `plink --ld A B [hwe-midp]` of PLINK v1.90b7.2: the haplotype frequencies of two variants,
//! printed to the log. Follows plink_ld.c (`twolocus` with no output name), plink_common.c
//! (`cubic_real_roots`, `dtoa_f_w9p6`, `dtoa_f_w9p6_spaced`, `dtoa_f_w9p6_clipped`) and
//! plink_stats.c (`SNPHWE2`), operation for operation.
//!
//! This is not the estimate of `--r2 dprime`: the cubic is solved in the same way, but every
//! root in range is reported as a solution of its own, and none is chosen by its likelihood.
//! The constants are written as plink_common.h writes them.
#![allow(clippy::excessive_precision, clippy::approx_constant)]

use crate::numfmt::dtoa_g;
use crate::panel::{marker_reverse, Geno, Panel, Stop};
use crate::wrap::wordwrap;
use fast_libm::Glibc;

const EPSILON: f64 = 0.000000000931322574615478515625;
const SMALLISH_EPSILON: f64 = 0.00000000002910383045673370361328125;
const SMALL_EPSILON: f64 = 0.00000000000005684341886080801486968994140625;
const EXACT_TEST_BIAS: f64 = 0.00000000000000000000000010339757656912845935892608650874535669572651386260986328125;
const PI: f64 = 3.1415926535897932;

/// `cubic_real_roots` of plink_common.c: the real roots of x^3 + a x^2 + b x + c in
/// increasing order, a multiple root once. Returns how many there are. The same routine as
/// the one `phase` holds for `--clump`, which is private there.
fn cubic_real_roots(coef_a: f64, coef_b: f64, coef_c: f64, solutions: &mut [f64; 3]) -> usize {
    let a2 = coef_a * coef_a;
    let qq = (a2 - 3.0 * coef_b) * (1.0 / 9.0);
    let rr = (2.0 * a2 * coef_a - 9.0 * coef_a * coef_b + 27.0 * coef_c) * (1.0 / 54.0);
    let r2 = rr * rr;
    let q3 = qq * qq * qq;
    let adiv3 = coef_a * (1.0 / 3.0);
    if r2 < q3 {
        let mut sq = qq.sqrt();
        let mut dxx = (rr / (qq * sq)).glibc_acos() * (1.0 / 3.0);
        sq *= -2.0;
        solutions[0] = sq * dxx.glibc_cos() - adiv3;
        solutions[1] = sq * (dxx + (2.0 * PI / 3.0)).glibc_cos() - adiv3;
        solutions[2] = sq * (dxx - (2.0 * PI / 3.0)).glibc_cos() - adiv3;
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

/// `SNPHWE2`: the p-value of the exact test of Hardy-Weinberg equilibrium, with the mid-p
/// adjustment when `midp`.
pub fn snphwe2(obs_hets: i32, obs_hom1: i32, obs_hom2: i32, midp: bool) -> f64 {
    let (obs_homc, obs_homr) = if obs_hom1 < obs_hom2 { (obs_hom2 as i64, obs_hom1 as i64) } else { (obs_hom1 as i64, obs_hom2 as i64) };
    let rare_copies: i64 = 2 * obs_homr + obs_hets as i64;
    let genotypes2: i64 = (obs_hets as i64 + obs_homc + obs_homr) * 2;
    let mut tie_ct: i32 = 1;
    let mut curr_hets_t2 = obs_hets as f64;
    let mut curr_homr_t2 = obs_homr as f64;
    let mut curr_homc_t2 = obs_homc as f64;
    let mut tailp = (1.0 - SMALL_EPSILON) * EXACT_TEST_BIAS;
    let mut centerp = 0.0f64;
    let mut lastp2 = tailp;
    let mut lastp1 = tailp;
    if genotypes2 == 0 { return if midp { 0.5 } else { 1.0 }; }
    if obs_hets as i64 * genotypes2 > rare_copies * (genotypes2 - rare_copies) {
        while curr_hets_t2 > 1.5 {
            curr_homr_t2 += 1.0;
            curr_homc_t2 += 1.0;
            lastp2 *= (curr_hets_t2 * (curr_hets_t2 - 1.0)) / (4.0 * curr_homr_t2 * curr_homc_t2);
            curr_hets_t2 -= 2.0;
            if lastp2 < EXACT_TEST_BIAS {
                if lastp2 > (1.0 - 2.0 * SMALL_EPSILON) * EXACT_TEST_BIAS { tie_ct += 1; }
                tailp += lastp2;
                break;
            }
            centerp += lastp2;
            if centerp == f64::INFINITY { return 0.0; }
        }
        if centerp == 0.0 && !midp { return 1.0; }
        while curr_hets_t2 > 1.5 {
            curr_homr_t2 += 1.0;
            curr_homc_t2 += 1.0;
            lastp2 *= (curr_hets_t2 * (curr_hets_t2 - 1.0)) / (4.0 * curr_homr_t2 * curr_homc_t2);
            curr_hets_t2 -= 2.0;
            let preaddp = tailp;
            tailp += lastp2;
            if tailp <= preaddp { break; }
        }
        let mut curr_hets_t1 = (obs_hets + 2) as f64;
        let mut curr_homr_t1 = obs_homr as f64;
        let mut curr_homc_t1 = obs_homc as f64;
        while curr_homr_t1 > 0.5 {
            lastp1 *= (4.0 * curr_homr_t1 * curr_homc_t1) / (curr_hets_t1 * (curr_hets_t1 - 1.0));
            let preaddp = tailp;
            tailp += lastp1;
            if tailp <= preaddp { break; }
            curr_hets_t1 += 2.0;
            curr_homr_t1 -= 1.0;
            curr_homc_t1 -= 1.0;
        }
    } else {
        while curr_homr_t2 > 0.5 {
            curr_hets_t2 += 2.0;
            lastp2 *= (4.0 * curr_homr_t2 * curr_homc_t2) / (curr_hets_t2 * (curr_hets_t2 - 1.0));
            curr_homr_t2 -= 1.0;
            curr_homc_t2 -= 1.0;
            if lastp2 < EXACT_TEST_BIAS {
                if lastp2 > (1.0 - 2.0 * SMALL_EPSILON) * EXACT_TEST_BIAS { tie_ct += 1; }
                tailp += lastp2;
                break;
            }
            centerp += lastp2;
            if centerp == f64::INFINITY { return 0.0; }
        }
        if centerp == 0.0 && !midp { return 1.0; }
        while curr_homr_t2 > 0.5 {
            curr_hets_t2 += 2.0;
            lastp2 *= (4.0 * curr_homr_t2 * curr_homc_t2) / (curr_hets_t2 * (curr_hets_t2 - 1.0));
            curr_homr_t2 -= 1.0;
            curr_homc_t2 -= 1.0;
            let preaddp = tailp;
            tailp += lastp2;
            if tailp <= preaddp { break; }
        }
        let mut curr_hets_t1 = obs_hets as f64;
        let mut curr_homr_t1 = obs_homr as f64;
        let mut curr_homc_t1 = obs_homc as f64;
        while curr_hets_t1 > 1.5 {
            curr_homr_t1 += 1.0;
            curr_homc_t1 += 1.0;
            lastp1 *= (curr_hets_t1 * (curr_hets_t1 - 1.0)) / (4.0 * curr_homr_t1 * curr_homc_t1);
            let preaddp = tailp;
            tailp += lastp1;
            if tailp <= preaddp { break; }
            curr_hets_t1 -= 2.0;
        }
    }
    if !midp { tailp / (tailp + centerp) } else { (tailp - ((1.0 - SMALL_EPSILON) * EXACT_TEST_BIAS * 0.5) * tie_ct as f64) / (tailp + centerp) }
}

/// C's `%g` of a double: six significant digits, correctly rounded as glibc rounds, the
/// trailing zeros dropped, an exponent of at least two digits below 1e-4 and from 1e6 on.
pub fn c_g(x: f64) -> String {
    if x.is_nan() { return if x.is_sign_negative() { "-nan".into() } else { "nan".into() }; }
    if x.is_infinite() { return if x < 0.0 { "-inf".into() } else { "inf".into() }; }
    if x == 0.0 { return if x.is_sign_negative() { "-0".into() } else { "0".into() }; }
    let e = format!("{x:.5e}");
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let strip = |s: &str| -> String { if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s.to_string() } };
    if !(-4..6).contains(&exp) {
        format!("{}e{}{:02}", strip(mant), if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        strip(&format!("{:.*}", (5 - exp) as usize, x))
    }
}

/// `double_bround6`.
fn double_bround6(dxx: f64, banker_round: &[f64; 2]) -> (u32, u32) {
    let dxx = dxx * 1000000.0;
    let mut remainder = dxx as i32 as u32;
    remainder = remainder.wrapping_add(((dxx - (remainder as i32) as f64) + banker_round[(remainder & 1) as usize]) as i32 as u32);
    let quotient = remainder / 1000000;
    (quotient, remainder - quotient * 1000000)
}

/// `dtoa_f_w9p6`: six decimals in at least nine characters. None for a number of 1000 or
/// more, which PLINK hands to `sprintf` and which a frequency never is.
fn dtoa_f_w9p6(mut dxx: f64, out: &mut Vec<u8>) -> Option<()> {
    const BANKER_ROUND5: [f64; 2] = [0.499995, 0.500005];
    const BANKER_ROUND6: [f64; 2] = [0.4999995, 0.5000005];
    const BANKER_ROUND7: [f64; 2] = [0.49999995, 0.50000005];
    let dec = |out: &mut Vec<u8>, remainder: u32| { out.push(b'.'); out.extend_from_slice(format!("{remainder:06}").as_bytes()); };
    if dxx.is_nan() { out.extend_from_slice(b"      nan"); return Some(()); }
    if dxx < 9.9999994999999 {
        let mut small = true;
        if dxx < 0.0 {
            out.push(b'-');
            dxx = -dxx;
            if dxx >= 9.9999994999999 { small = false; }
        } else {
            out.push(b' ');
        }
        if small {
            let (q, r) = double_bround6(dxx, &BANKER_ROUND7);
            out.push(b'0' + q as u8);
            dec(out, r);
            return Some(());
        }
    }
    if dxx < 999.99999949999 {
        let (q, r) = double_bround6(dxx, if dxx < 99.999999499999 { &BANKER_ROUND6 } else { &BANKER_ROUND5 });
        out.extend_from_slice(q.to_string().as_bytes());
        dec(out, r);
        return Some(());
    }
    None
}

/// Whether `dtoa_f_w9p6_spaced` and `_clipped` leave the six decimals as they are.
fn keeps_zeros(dxx: f64) -> Option<bool> {
    let dyy = dxx * 100000.0 + 0.00000005;
    // the C code converts to int32_t, which is defined for these values only
    if !(dyy > -2147483648.0 && dyy < 2147483647.0) { return None; }
    Some(dyy - (dyy as i32) as f64 >= 0.0000001)
}

/// `dtoa_f_w9p6_spaced`: trailing zeros become spaces when the number looks exact.
fn dtoa_f_w9p6_spaced(dxx: f64, out: &mut Vec<u8>) -> Option<()> {
    dtoa_f_w9p6(dxx, out)?;
    if keeps_zeros(dxx)? { return Some(()); }
    let mut k = out.len() - 1;
    while out[k] == b'0' { out[k] = b' '; k -= 1; }
    if out[k] == b'.' { out[k] = b' '; }
    Some(())
}

/// `dtoa_f_w9p6_clipped`: trailing zeros are dropped when the number looks exact.
fn dtoa_f_w9p6_clipped(dxx: f64, out: &mut Vec<u8>) -> Option<()> {
    dtoa_f_w9p6(dxx, out)?;
    if keeps_zeros(dxx)? { return Some(()); }
    while out.last() == Some(&b'0') { out.pop(); }
    if out.last() == Some(&b'.') { out.pop(); }
    Some(())
}

fn refuse(what: &str) -> Stop { Stop { status: -1, log: vec![format!("plink_fast: not ported: {what}")] } }
fn popcount(v: &[u64]) -> u32 { v.iter().map(|w| w.count_ones()).sum() }
fn and_count(a: &[u64], b: &[u64]) -> u32 { a.iter().zip(b).map(|(x, y)| (x & y).count_ones()).sum() }
fn lossy(b: &[u8]) -> String { String::from_utf8_lossy(b).into_owned() }

/// `--ld mkr1 mkr2`: the lines PLINK adds to its log (the empty ones left out, as everywhere
/// in this port), or PLINK's stop. `kept` are the variants left after `--extract`, in the
/// order of the panel.
pub fn twolocus(panel: &Panel, kept: &[usize], keep_allele_order: bool, mkr1: &str, mkr2: &str, hwe_midp: bool) -> Result<Vec<String>, Stop> {
    if panel.founder_ct() == 0 {
        return Ok(wordwrap("Warning: Skipping --ld since there are no founders.  (--make-founders may come\nin handy here.)\n"));
    }
    let not_found = || Stop { status: 5, log: vec!["Error: --ld variant name not found.".to_string()] };
    // the search of twolocus(): one pass over the variants, each name taken once, the first
    // name tried first
    let (mut want1, mut want2) = (true, true);
    let mut idx: [usize; 2] = [0, 0];
    let mut found = false;
    for &i in kept {
        let id = panel.id(i);
        if want1 && id == mkr1.as_bytes() {
            idx[0] = i;
            if !want2 { found = true; break; }
            want1 = false;
        } else if want2 && id == mkr2.as_bytes() {
            idx[1] = i;
            if !want1 { found = true; break; }
            want2 = false;
        }
    }
    if !found { return Err(not_found()); }
    let mut genos: Vec<Geno> = Vec::with_capacity(2);
    let mut alleles: Vec<[Vec<u8>; 2]> = Vec::with_capacity(2);
    for &i in &idx {
        let g = panel.geno(i).map_err(|_| Stop { status: 7, log: vec!["Error: File read failure.".to_string()] })?;
        let rev = !keep_allele_order && marker_reverse(&g);
        alleles.push(if rev { [panel.allele2(i).to_vec(), panel.allele1(i).to_vec()] } else { [panel.allele1(i).to_vec(), panel.allele2(i).to_vec()] });
        genos.push(if rev { g.reversed() } else { g });
    }
    // counts_all[4 a + b]: a and b are the codes of the two genotypes, 0 two copies of the
    // first allele, 1 no call, 2 one copy, 3 none
    let sets = |g: &Geno| -> [Vec<u64>; 3] { [g.hom1.clone(), g.het.clone(), g.hom2.clone()] };
    let (s0, s1) = (sets(&genos[0]), sets(&genos[1]));
    const CODE: [usize; 3] = [0, 2, 3];
    let mut counts_all = [0u32; 16];
    let (mut row, mut col) = ([0u32; 3], [0u32; 3]);
    for a in 0..3 {
        for b in 0..3 {
            let c = and_count(&s0[a], &s1[b]);
            counts_all[4 * CODE[a] + CODE[b]] = c;
            row[a] += c;
            col[b] += c;
        }
    }
    let mut called = 0u32;
    for a in 0..3 { let t = popcount(&s0[a]); counts_all[4 * CODE[a] + 1] = t - row[a]; called += t; }
    let mut called1 = 0u32;
    for b in 0..3 { let t = popcount(&s1[b]); counts_all[4 + CODE[b]] = t - col[b]; called1 += t; }
    let both: u32 = row.iter().sum();
    counts_all[5] = panel.founder_ct() as u32 + both - called - called1;
    let mut counts_cc = [0u32; 8];
    counts_cc[0] = counts_all[0] + counts_all[2] + counts_all[3];
    counts_cc[2] = counts_all[8] + counts_all[10] + counts_all[11];
    counts_cc[3] = counts_all[12] + counts_all[14] + counts_all[15];
    counts_cc[4] = counts_all[0] + counts_all[8] + counts_all[12];
    counts_cc[6] = counts_all[2] + counts_all[10] + counts_all[14];
    counts_cc[7] = counts_all[3] + counts_all[11] + counts_all[15];
    let count_total = counts_cc[0] + counts_cc[2] + counts_cc[3];
    if count_total == 0 { return Err(Stop { status: 5, log: vec!["Error: No valid observations for --ld.".to_string()] }); }
    if counts_cc[2] == 0 && (counts_cc[0] == 0 || counts_cc[3] == 0) {
        return Err(Stop::new(5, &format!("Error: {mkr1} is monomorphic across all valid observations.\n")));
    } else if counts_cc[6] == 0 && (counts_cc[4] == 0 || counts_cc[7] == 0) {
        return Err(Stop::new(5, &format!("Error: {mkr2} is monomorphic across all valid observations.\n")));
    } else if alleles.iter().any(|a| a[0].len() > 131072 / 4 - 16 || a[1].len() > 131072 / 4 - 16) {
        return Err(refuse("--ld on a variant with an allele code of more than 32752 characters"));
    }
    let mut log = vec![format!("--ld {mkr1} {mkr2}:")];
    let mut ulii = 0usize;
    let mut uljj;
    let mut solutions = [0.0f64; 3];
    let mut freq11 = (2 * counts_all[0] + counts_all[2] + counts_all[8]) as f64;
    let mut freq12 = (2 * counts_all[3] + counts_all[2] + counts_all[11]) as f64;
    let mut freq21 = (2 * counts_all[12] + counts_all[8] + counts_all[14]) as f64;
    let mut freq22 = (2 * counts_all[15] + counts_all[11] + counts_all[14]) as f64;
    let hethet = counts_all[10] as i32;
    let twice_tot_recip = 1.0 / (freq11 + freq12 + freq21 + freq22 + (2 * hethet) as f64);
    freq11 *= twice_tot_recip;
    freq12 *= twice_tot_recip;
    freq21 *= twice_tot_recip;
    freq22 *= twice_tot_recip;
    let half_hethet_share = hethet as f64 * twice_tot_recip;
    let freq1x = freq11 + freq12 + half_hethet_share;
    let freq2x = 1.0 - freq1x;
    let freqx1 = freq11 + freq21 + half_hethet_share;
    let freqx2 = 1.0 - freqx1;
    if counts_all[10] != 0 {
        if (freq11 * freq22 != 0.0) || (freq12 * freq21 != 0.0) {
            uljj = cubic_real_roots(0.5 * (freq11 + freq22 - freq12 - freq21 - 3.0 * half_hethet_share),
                0.5 * (freq11 * freq22 + freq12 * freq21 + half_hethet_share * (freq12 + freq21 - freq11 - freq22 + half_hethet_share)),
                -0.5 * half_hethet_share * freq11 * freq22, &mut solutions);
            if uljj > 1 {
                // PLINK's two loops have no bound: where they would leave the three roots,
                // PLINK reads what lies beside them, and this port stops
                let outside = || refuse("--ld on a pair of variants whose cubic has no root in range (PLINK reads past its list of roots there)");
                while solutions[uljj - 1] > half_hethet_share + SMALLISH_EPSILON {
                    uljj -= 1;
                    if uljj == 0 { return Err(outside()); }
                }
                if solutions[uljj - 1] > half_hethet_share - SMALLISH_EPSILON { solutions[uljj - 1] = half_hethet_share; }
                while solutions[ulii] < -SMALLISH_EPSILON {
                    ulii += 1;
                    if ulii == 3 { return Err(outside()); }
                }
                if solutions[ulii] < SMALLISH_EPSILON { solutions[ulii] = 0.0; }
            }
        } else {
            solutions[0] = 0.0;
            let nonzero_freq_xx = freq11 + freq22;
            let nonzero_freq_xy = freq12 + freq21;
            if (nonzero_freq_xx + SMALLISH_EPSILON < half_hethet_share + nonzero_freq_xy) && (nonzero_freq_xy + SMALLISH_EPSILON < half_hethet_share + nonzero_freq_xx) {
                uljj = 3;
                solutions[1] = (half_hethet_share + nonzero_freq_xy - nonzero_freq_xx) * 0.5;
                solutions[2] = half_hethet_share;
            } else {
                uljj = 2;
                solutions[1] = half_hethet_share;
            }
        }
        if uljj > ulii + 1 {
            log.push("Multiple haplotype phasing solutions; sample size, HWE, or random mating".to_string());
            log.push("assumption may be violated.".to_string());
            log.push("HWE exact test p-values".to_string());
            log.push("-----------------------".to_string());
            let p1 = snphwe2((counts_cc[2] + counts_all[9]) as i32, (counts_cc[0] + counts_all[1]) as i32, (counts_cc[3] + counts_all[13]) as i32, hwe_midp);
            log.push(format!("   {mkr1}: {}", c_g(p1)));
            let p2 = snphwe2((counts_cc[6] + counts_all[6]) as i32, (counts_cc[4] + counts_all[4]) as i32, (counts_cc[7] + counts_all[7]) as i32, hwe_midp);
            log.push(format!("   {mkr2}: {}", c_g(p2)));
        }
    } else {
        uljj = 1;
        solutions[0] = 0.0;
    }
    let (a00, a01, a10, a11) = (&alleles[0][0], &alleles[0][1], &alleles[1][0], &alleles[1][1]);
    let unprintable = || refuse("--ld with a haplotype frequency of 1000 or more in PLINK's arithmetic");
    for ulkk in ulii..uljj {
        if uljj - ulii > 1 { log.push(format!("Solution #{}:", ulkk + 1 - ulii)); }
        let mut dxx = freq11 + solutions[ulkk] - freqx1 * freq1x;
        if dxx.abs() < SMALL_EPSILON { dxx = 0.0; }
        let mut line: Vec<u8> = b"   R-sq = ".to_vec();
        let at = line.len();
        dtoa_g(dxx * dxx / (freq1x * freqx1 * freq2x * freqx2), &mut line);
        let len = line.len() - at;
        if len > 15 { return Err(refuse("--ld with an R-sq of more than 15 characters")); }
        line.extend(std::iter::repeat(b' ').take(15 - len));
        line.extend_from_slice(b"D' = ");
        let minv = |aa: f64, bb: f64| if aa > bb { bb } else { aa };
        if dxx >= 0.0 { dtoa_g(dxx / minv(freqx1 * freq2x, freqx2 * freq1x), &mut line); }
        else { dtoa_g(-dxx / minv(freqx1 * freq1x, freqx2 * freq2x), &mut line); }
        log.push(lossy(&line));
        log.push("   Haplotype     Frequency    Expectation under LE".to_string());
        log.push("   ---------     ---------    --------------------".to_string());
        for (x, y, freq, expected) in [
            (a00, a10, freq11 + solutions[ulkk], freqx1 * freq1x),
            (a01, a10, freq21 + half_hethet_share - solutions[ulkk], freqx1 * freq2x),
            (a00, a11, freq12 + half_hethet_share - solutions[ulkk], freqx2 * freq1x),
            (a01, a11, freq22 + solutions[ulkk], freqx2 * freq2x),
        ] {
            let mut line: Vec<u8> = b"   ".to_vec();
            if x.len() + y.len() < 9 { line.extend(std::iter::repeat(b' ').take(9 - x.len() - y.len())); }
            line.extend_from_slice(x);
            line.extend_from_slice(y);
            line.extend_from_slice(b"     ");
            dtoa_f_w9p6_spaced(freq, &mut line).ok_or_else(unprintable)?;
            line.extend(std::iter::repeat(b' ').take(15));
            dtoa_f_w9p6_clipped(expected, &mut line).ok_or_else(unprintable)?;
            log.push(lossy(&line));
        }
        let mut line: Vec<u8> = b"   In phase alleles are ".to_vec();
        let (second, fourth) = if dxx > 0.0 { (a10, a11) } else { (a11, a10) };
        line.extend_from_slice(a00);
        line.extend_from_slice(second);
        line.push(b'/');
        line.extend_from_slice(a01);
        line.extend_from_slice(fourth);
        log.push(lossy(&line));
    }
    Ok(log)
}
