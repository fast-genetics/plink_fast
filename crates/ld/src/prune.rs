// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! `plink --bfile B --indep-pairwise W [kb] S T --out O` and `--indep-pairphase` of PLINK
//! v1.90b7.2: pruning by linkage disequilibrium, with the lists `O.prune.in` and
//! `O.prune.out`. Follows plink.c (the two flags), plink_ld.c (`ld_prune`, `indep_pairphase`,
//! `ld_prune_start_chrom`, `ld_prune_next_valid_chrom_start`, `ld_process_load`,
//! `ld_dot_prod`, `ld_dot_prod_nm`, `ld_prune_write`), plink_common.c (`chrom_window_max`,
//! `scan_posint_capped`, `scan_posint_cappedx`) and plink_filter.c (`calc_freqs_and_hwe`, for
//! the allele frequencies).
//!
//! The walk. A chromosome is worked through in windows of W variants (or of the variants
//! within W kb of the first one), moved on by S variants at a time. Within a window every
//! pair of variants not yet removed is tried in PLINK's order, and of a pair whose r2 is
//! above the threshold one variant is removed: the first one if its minor allele frequency
//! is lower than the second one's (by more than a factor of 1 - 2^-44), else the second.
//! This is repeated until a pass removes nothing. A variant is also removed when it is
//! loaded and shows no variation among the founders.
//!
//! r2 of `--indep-pairwise` is the squared correlation of the genotypes (-1, 0, 1) over the
//! founders called at both variants, from integer sums; that of `--indep-pairphase` is
//! computed from the haplotype frequencies of `phase::em_phase_hethet`, as `--clump` does.
//! Allele frequencies are those of the founders. Chromosome 0 is left out, as PLINK leaves
//! it out. The sex chromosomes are refused by the panel (`Panel::not_ported`).
//!
//! PLINK sizes its buffers for W variants and, when S is larger than W and a chromosome has
//! more variants than fit, loads S variants into them: it writes past their end and its
//! result is no longer that of any rule. This port stops with a message there
//! (`PAST_THE_WINDOW`) and gives PLINK's result wherever PLINK stays inside its buffers.
//!
//! `plink_indep` runs the plain path or, with a `Run` that is not plain, the fast one: the
//! same walk with the chromosomes side by side, the genotypes read in stretches, and the
//! sums of a pair from fewer counts. Both write the same bytes.
use crate::clump::{founders_line, load_log, not_ported, pass_line};
use crate::ldmat::extract_step_v2;
use crate::numfmt::scan_doublex;
use crate::panel::{Geno, Panel, Run, Stop};
use crate::phase::{em_phase_known, SMALL_EPSILON};
use crate::wrap::wordwrap;

const MORE: &str = "For more information, try \"plink --help <flag name>\" or \"plink --help | more\".";
const PAST_THE_WINDOW: &str = "a step size above the window size on a chromosome with more variants than the window holds (PLINK writes past the end of its buffers there)";

/// The parameters of `--indep-pairwise` or `--indep-pairphase`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PruneParams {
    /// `--indep-pairphase`: r2 from haplotype frequencies.
    pub pairphase: bool,
    /// The window: a number of variants, or of kilobases with `window_is_kb`.
    pub window_size: u32,
    pub window_is_kb: bool,
    /// The step, in variants.
    pub window_incr: u32,
    /// The r2 threshold as it stands on the command line.
    pub last_param: f64,
}

/// scan_posint_capped() with the default cap 0x7ffffffe: the positive integer at the start of
/// `s`, whatever follows its digits. A "+" may stand in front, and zeros before the number.
fn scan_posint_defcap(s: &[u8]) -> Option<u32> {
    let at = |k: usize| s.get(k).copied().unwrap_or(0);
    let digit = |k: usize| (at(k) as u32).wrapping_sub(48);
    let mut k = 0;
    let mut val = digit(k);
    k += 1;
    if val >= 10 {
        if at(0) != b'+' { return None; }
        val = digit(k);
        k += 1;
        if val >= 10 { return None; }
    }
    while val == 0 {
        val = digit(k);
        k += 1;
        if val >= 10 { return None; }
    }
    let mut val = val as u64;
    while digit(k) < 10 {
        val = val * 10 + digit(k) as u64;
        k += 1;
        if val > 0x7ffffffe { return None; }
    }
    Some(val as u32)
}

/// scan_posint_cappedx() with the default cap: a number that is the whole text, read as a
/// double, and an integer from 1 to 0x7ffffffe.
fn scan_posint_defcapx(s: &[u8]) -> Option<u32> {
    let val = scan_doublex(s)?;
    if val < 1.0 || val > 0x7ffffffeu32 as f64 { return None; }
    let v = val as u32;
    if val != v as f64 { return None; }
    Some(v)
}

/// match_upper(): `s` is `fixed` (capital letters), in either case.
fn match_upper(s: &[u8], fixed: &[u8]) -> bool { s.len() == fixed.len() && s.iter().zip(fixed).all(|(a, b)| a & 0xdf == *b) }

/// The parameters of the flag `flag` ("indep-pairwise" or "indep-pairphase") as plink.c reads
/// them, and the warning it may log before it goes on. An error is how PLINK stops: its
/// status 5 and the lines of its log.
// The tests are negated as in the C code, where a threshold that is not a number passes them.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn parse_params(flag: &str, vals: &[String]) -> Result<(PruneParams, Vec<String>), Stop> {
    let stop = |lines: Vec<String>| { let mut log = lines; log.push(MORE.to_string()); Stop { status: 5, log } };
    let n = vals.len();
    if n < 3 { return Err(stop(vec![format!("Error: --{flag} requires at least 3 parameters.")])); }
    if n > 4 { return Err(stop(vec![format!("Error: --{flag} accepts at most 4 parameters.")])); }
    for t in vals {
        // as for --clump: a text PLINK's reader of numbers is never given in practice
        if t.is_empty() || t.bytes().any(|c| c <= 32) { return Err(Stop { status: -1, log: vec![format!("plink_fast: not ported: the PLINK command line with the parameter '{t}'")] }); }
    }
    let window_size = match scan_posint_defcap(vals[0].as_bytes()) {
        Some(w) if !(w == 1 && n == 3) => w,
        _ => return Err(stop(wordwrap(&format!("Error: Invalid --{flag} window size '{}'.\n", vals[0])))),
    };
    let window_is_kb = if n == 4 {
        if !match_upper(vals[1].as_bytes(), b"KB") { return Err(stop(vec![format!("Error: Invalid --{flag} parameter sequence.")])); }
        true
    } else {
        let b = vals[0].as_bytes();
        b.len() > 2 && match_upper(&b[b.len() - 2..], b"KB")
    };
    let window_incr = match scan_posint_defcapx(vals[n - 2].as_bytes()) {
        Some(s) => s,
        None => return Err(stop(wordwrap(&format!("Error: Invalid increment '{}' for --{flag}.\n", vals[n - 2])))),
    };
    let mut warnings = Vec::new();
    if window_is_kb && window_incr > 1 { warnings = wordwrap(&format!("Warning: --{flag} step size should be 1 when window size is in kb units.\n")); }
    let last_param = match scan_doublex(vals[n - 1].as_bytes()) {
        Some(x) if !(x < 0.0) && !(x >= 1.0) => x,
        _ => { let mut log = warnings; log.extend(wordwrap(&format!("Error: Invalid --{flag} r^2 threshold '{}'.\n", vals[n - 1]))); return Err(stop(log)); }
    };
    Ok((PruneParams { pairphase: flag == "indep-pairphase", window_size, window_is_kb, window_incr, last_param }, warnings))
}

/// What a run of `plink --indep-pairwise` or `--indep-pairphase` leaves behind.
#[derive(Clone, Debug, PartialEq)]
pub struct PruneResult {
    /// PLINK's exit status (-1: a case this port refuses, the log says which).
    pub status: i32,
    /// The lines of the log this port produces (see `ClumpResult::log`).
    pub log: Vec<String>,
    /// The bytes of the `.prune.in` file, when PLINK writes one: the names of the variants
    /// kept, one per line, by chromosome number.
    pub prune_in: Option<Vec<u8>>,
    /// The bytes of the `.prune.out` file: the names of the variants removed.
    pub prune_out: Option<Vec<u8>>,
}
impl PruneResult {
    fn stop(mut log: Vec<String>, stop: Stop) -> PruneResult {
        log.extend(stop.log);
        PruneResult { status: stop.status, log, prune_in: None, prune_out: None }
    }
}

/// get_maf() of the frequency `calc_freqs_and_hwe` and `calc_marker_reverse_bin` leave for a
/// variant with `ll` founders with two copies of the first allele, `lh` with one and `hh`
/// with none; and whether PLINK exchanges the alleles of the variant.
fn maf_and_reverse(ll: u32, lh: u32, hh: u32, keep_allele_order: bool) -> (f64, bool) {
    let uii = 2 * (ll + lh + hh);
    let mut freq = if uii == 0 { 0.5 } else { ((2 * hh + lh) as f64) / (uii as f64) };
    let mut reverse = false;
    if !keep_allele_order && freq < 0.5 {
        reverse = true;
        freq = 1.0 - freq;
    }
    (if freq <= 0.5 { freq } else { 1.0 - freq }, reverse)
}

/// Why a walk ends early.
enum Fail {
    /// The `.bed` file could not be read.
    Read,
    /// PLINK writes past the end of its buffers.
    PastTheWindow,
}

/// The variants of one chromosome as a walk sees them: how one is loaded, the r2 of two, and
/// their minor allele frequencies.
trait Source {
    type V;
    /// Variant `k` (its number among the variants of the chromosome that passed the
    /// filters), and whether it stays: false when it shows no variation.
    fn load(&mut self, k: usize) -> Result<(Self::V, bool), Fail>;
    /// r2 of the pair, the variant earlier in the window first; None when PLINK skips the pair.
    /// `tots` are the totals PLINK holds for the two (`indep_pairphase` only).
    fn r2(&self, fixed: &Self::V, var: &Self::V, tots: [&[u32; 3]; 2]) -> Option<f64>;
    /// The numbers of founders with each genotype, as `indep_pairphase` stores them.
    fn tots(&self, v: &Self::V) -> [u32; 3];
    fn maf(&self, v: &Self::V) -> f64;
    /// A variant that left the window.
    fn done(&mut self, _v: Self::V) {}
}

/// chrom_window_max(): the largest number of variants of a chromosome (their positions in
/// `pos`) within `bp_max` base pairs of each other, at least `cur_window_max`.
fn chrom_window_max(pos: &[u32], ct_max: u32, bp_max: u32, mut cur_window_max: u32) -> u32 {
    if cur_window_max >= ct_max { return ct_max; }
    let marker_ct = pos.len();
    if marker_ct <= cur_window_max as usize { return cur_window_max; }
    let mut window_idx_first = 0usize;
    let mut window_pos_first = pos[0];
    for (marker_idx, &p) in pos.iter().enumerate() {
        let marker_pos_thresh = if p < bp_max { 0 } else { p - bp_max };
        if marker_pos_thresh > window_pos_first {
            loop {
                window_idx_first += 1;
                window_pos_first = pos[window_idx_first];
                if marker_pos_thresh <= window_pos_first { break; }
            }
        } else if marker_idx - window_idx_first == cur_window_max as usize {
            cur_window_max += 1;
            if cur_window_max == ct_max { return cur_window_max; }
        }
    }
    cur_window_max
}

/// One chromosome of `ld_prune` (pairwise) or `indep_pairphase`: `pos` holds the positions of
/// its variants that passed the filters, `window_max` the number of variants PLINK's buffers
/// hold. Returns which variants were removed, and how many.
fn walk<S: Source>(src: &mut S, pos: &[u32], p: &PruneParams, window_max: usize) -> Result<(Vec<bool>, usize), Fail> {
    let chrom_end = pos.len();
    let prune_ld_thresh = p.last_param * (1.0 + SMALL_EPSILON);
    // the positions are 32-bit unsigned numbers in PLINK, and so is the width of the window
    let reach = 1000u32.wrapping_mul(p.window_size);
    let within = |uii: usize, start: usize| pos[uii] <= pos[start].wrapping_add(reach);
    let mut pruned = vec![false; chrom_end];
    let mut cur_exclude_ct = 0usize;
    // the window: the variants it holds, where the search of each one's partners starts, and
    // their genotypes
    let mut live_indices: Vec<usize> = Vec::new();
    let mut start_arr: Vec<usize> = Vec::new();
    let mut vars: Vec<S::V> = Vec::new();
    // indep_pairphase: the genotype totals of the variants in the window (cur_tots), and the
    // number of bits its array of flags (zmiss) holds before the totals begin: PLINK rounds
    // an allocation up to 64 bytes
    let mut tots: Vec<[u32; 3]> = Vec::new();
    let zmiss_bits = 512 * window_max.div_ceil(64).div_ceil(8);

    // ld_prune_start_chrom()
    let mut window_unfiltered_start = 0usize;
    let mut window_unfiltered_end = 1usize;
    live_indices.push(0);
    let window_size = if p.window_is_kb {
        let mut window_size = 1usize;
        let mut uii = window_unfiltered_end;
        while uii < chrom_end && within(uii, 0) { window_size += 1; uii += 1; }
        window_size
    } else {
        p.window_size as usize
    };
    for _ in 1..window_size {
        if window_unfiltered_end == chrom_end { break; }
        start_arr.push(window_unfiltered_end);
        live_indices.push(window_unfiltered_end);
        window_unfiltered_end += 1;
    }
    start_arr.push(window_unfiltered_end);
    let mut cur_window_size = live_indices.len();
    if cur_window_size > window_max { return Err(Fail::PastTheWindow); }

    // a window of one variant is not loaded
    if cur_window_size > 1 {
        for &uii in live_indices.iter() {
            let (v, stays) = src.load(uii)?;
            tots.push(src.tots(&v));
            vars.push(v);
            if !stays { pruned[uii] = true; cur_exclude_ct += 1; }
        }
    }
    while window_unfiltered_start < chrom_end || cur_window_size > 1 {
        if cur_window_size > 1 {
            loop {
                let mut at_least_one_prune = false;
                for uii in 0..cur_window_size - 1 {
                    if pruned[live_indices[uii]] { continue; }
                    let mut ujj = uii + 1;
                    while live_indices[ujj] < start_arr[uii] {
                        ujj += 1;
                        if ujj == cur_window_size { break; }
                    }
                    while ujj < cur_window_size {
                        if pruned[live_indices[ujj]] { ujj += 1; continue; }
                        if let Some(dxx) = src.r2(&vars[uii], &vars[ujj], [&tots[uii], &tots[ujj]]) {
                            if dxx > prune_ld_thresh {
                                at_least_one_prune = true;
                                cur_exclude_ct += 1;
                                // remove marker with lower MAF
                                if src.maf(&vars[uii]) < (1.0 - SMALL_EPSILON) * src.maf(&vars[ujj]) {
                                    pruned[live_indices[uii]] = true;
                                } else {
                                    pruned[live_indices[ujj]] = true;
                                    ujj += 1;
                                    while ujj < cur_window_size {
                                        if !pruned[live_indices[ujj]] { break; }
                                        ujj += 1;
                                    }
                                    if ujj < cur_window_size { start_arr[uii] = live_indices[ujj]; }
                                }
                                break;
                            }
                        }
                        ujj += 1;
                    }
                    if ujj == cur_window_size { start_arr[uii] = window_unfiltered_end; }
                }
                if !at_least_one_prune { break; }
            }
        }
        // the window moves on by the step
        window_unfiltered_start += (p.window_incr as usize).min(chrom_end - window_unfiltered_start);
        if window_unfiltered_start == chrom_end { break; }
        if window_unfiltered_end < window_unfiltered_start { window_unfiltered_end = window_unfiltered_start; }

        // copy back previously loaded/computed results. (With an empty window PLINK looks
        // through what its arrays held before, and copies nothing.)
        let mut ujj = 0usize;
        if cur_window_size != 0 {
            while live_indices[ujj] < window_unfiltered_start {
                ujj += 1;
                if ujj == cur_window_size { break; }
            }
        }
        let mut uii = 0usize;
        let mut old: Vec<Option<S::V>> = vars.drain(..).map(Some).collect();
        while ujj < cur_window_size {
            if !pruned[live_indices[ujj]] {
                live_indices[uii] = live_indices[ujj];
                start_arr[uii] = start_arr[ujj];
                vars.push(old[ujj].take().unwrap());
                tots[uii] = tots[ujj];
                uii += 1;
            }
            ujj += 1;
        }
        for v in old.into_iter().flatten() { src.done(v); }
        live_indices.truncate(uii);
        start_arr.truncate(uii);
        tots.truncate(uii);
        if p.pairphase {
            // PLINK clears the flags of the slots that are free now with
            // clear_bits(ulii, window_max, zmiss), whose second argument is a length, not an
            // end: the bits from ulii to ulii + window_max are cleared, and those past the
            // end of zmiss are the first bits of cur_tots, the array allocated after it. The
            // totals of the first variants of the window lose them, and with the totals the
            // counts PLINK takes from them by subtraction. (plink_ld.c, indep_pairphase())
            let over = (uii + window_max).saturating_sub(zmiss_bits);
            for q in 0..over.div_ceil(32) {
                if q / 3 >= uii { break; }
                let cleared = (over - 32 * q).min(32);
                tots[q / 3][q % 3] &= if cleared == 32 { 0 } else { !((1u32 << cleared) - 1) };
            }
        }

        let prev_end = uii;
        cur_window_size = uii;
        let to_load = if p.window_is_kb {
            let mut ujj = 0usize;
            let mut ukk = window_unfiltered_end;
            while ukk < chrom_end && within(ukk, window_unfiltered_start) { ujj += 1; ukk += 1; }
            ujj
        } else {
            p.window_incr as usize
        };
        for _ in 0..to_load {
            if window_unfiltered_end == chrom_end { break; }
            if cur_window_size >= window_max { return Err(Fail::PastTheWindow); }
            live_indices.push(window_unfiltered_end);
            start_arr.push(0);
            if cur_window_size > prev_end { start_arr[cur_window_size - 1] = window_unfiltered_end; }
            let (v, stays) = src.load(window_unfiltered_end)?;
            tots.push(src.tots(&v));
            vars.push(v);
            if !stays { pruned[window_unfiltered_end] = true; cur_exclude_ct += 1; }
            cur_window_size += 1;
            window_unfiltered_end += 1;
        }
        if cur_window_size > prev_end { start_arr[cur_window_size - 1] = window_unfiltered_end; }
    }
    Ok((pruned, cur_exclude_ct))
}

fn count(a: &[u64], b: &[u64]) -> i32 { a.iter().zip(b).map(|(x, y)| (x & y).count_ones() as i32).sum() }
fn popcount(a: &[u64]) -> u32 { a.iter().map(|w| w.count_ones()).sum() }

/// r2 of `ld_prune` for a pair without a missing call: the product of the genotypes summed
/// over the founders, their two sums, and the two values `ld_process_load` keeps.
fn r2_nm(dot: i32, founder_ct: u32, sum_fixed: f64, sum_var: f64, recip_fixed: f64, recip_var: f64) -> f64 {
    let cov12 = ((dot as i64 * founder_ct as i64) as f64) - sum_fixed * sum_var;
    let dxx = recip_fixed * recip_var;
    cov12 * cov12 * dxx
}

/// r2 of `ld_prune` from the number of founders called at both variants and the five sums
/// `ld_dot_prod` leaves in `dp_result`.
fn r2_of_sums(non_missing_ct: u32, dp: [i32; 5]) -> f64 {
    let non_missing_ctd = (non_missing_ct as i32) as f64;
    let mut dxx = dp[1] as f64;
    let dyy = dp[2] as f64;
    let cov12 = dp[0] as f64 * non_missing_ctd - dxx * dyy;
    dxx = 1.0 / ((dp[3] as f64 * non_missing_ctd + dxx * dxx) * (dp[4] as f64 * non_missing_ctd + dyy * dyy));
    cov12 * cov12 * dxx
}

/// What `ld_process_load` computes of a variant with `hom1` founders with the genotype -1,
/// `hom2` with 1, and `missing_ct` without a call: whether it varies, and, without a missing
/// call, its sum and the reciprocal of n times its sum of squares minus its squared sum.
fn process_load(hom1: u32, hom2: u32, missing_ct: u32, founder_ct: u32) -> (bool, f64, f64) {
    let ssq = (hom1 + hom2) as i64;
    let sum = hom2 as i64 - hom1 as i64;
    if missing_ct == 0 {
        let llii = ssq * founder_ct as i64 - sum * sum;
        if llii == 0 { return (false, 0.0, 0.0); }
        return (true, sum as f64, 1.0 / (llii as f64));
    }
    (ssq * (founder_ct - missing_ct) as i64 - sum * sum != 0, 0.0, 0.0)
}

/// r2 of `indep_pairphase` from the table of the pair, as `phase_table` gives it.
fn r2_phase(counts: &[u32; 9]) -> Option<f64> {
    // em_phase_hethet_nobase(): the sums are those of 32-bit unsigned numbers, and the counts
    // need not be those of a table (see `walk`)
    let known = |a: usize, b: usize, c: usize| counts[a].wrapping_mul(2).wrapping_add(counts[b]).wrapping_add(counts[c]) as f64;
    let f = em_phase_known(known(0, 1, 3), known(2, 1, 5), known(6, 3, 7), known(8, 5, 7), counts[4])?;
    let freq11_expected = f.freqx1 * f.freq1x;
    let rsq = f.freq11 - freq11_expected;
    Some(rsq * rsq / (freq11_expected * f.freq2x * f.freqx2))
}

/// The table of `indep_pairphase` for a pair: `d` holds the counts taken from the genotypes
/// (`d[3 i + j]`: genotype i of the earlier variant with j of the later one), `zmiss` whether
/// each variant has a call for every founder, `tots` the totals PLINK holds for each. With
/// such a variant PLINK counts four or six cells and takes the others from the totals, in
/// 32-bit unsigned arithmetic; the cells of `d` it does not count are not read here.
fn phase_table(d: &[u32; 9], zmiss: [bool; 2], tots: [&[u32; 3]; 2]) -> [u32; 9] {
    let (t1, t2) = (tots[0], tots[1]);
    let mut c = *d;
    if zmiss[1] {
        c[2] = t1[0].wrapping_sub(c[0]).wrapping_sub(c[1]);
        c[5] = t1[1].wrapping_sub(c[3]).wrapping_sub(c[4]);
    }
    if zmiss[0] {
        c[6] = t2[0].wrapping_sub(c[0]).wrapping_sub(c[3]);
        c[7] = t2[1].wrapping_sub(c[1]).wrapping_sub(c[4]);
        c[8] = t2[2].wrapping_sub(c[2]).wrapping_sub(c[5]);
    } else if zmiss[1] {
        c[8] = t1[2].wrapping_sub(c[6]).wrapping_sub(c[7]);
    }
    c
}

/// Whether `indep_pairphase` keeps a variant with these numbers of founders per genotype: not
/// when all of them that have a call are homozygous for the same allele.
fn phase_stays(tots: [u32; 3]) -> bool { !(tots[1] == 0 && (tots[0] == 0 || tots[2] == 0)) }

// ---- the plain path: a variant is read from the file when the window reaches it ----

/// A variant in the window of the plain path.
struct PlainVar {
    /// The genotypes among the founders, the alleles exchanged where PLINK exchanges them.
    g: Geno,
    /// The founders with a call, those without, and those with a genotype of -1 or 1.
    called: Vec<u64>,
    missing: Vec<u64>,
    hom: Vec<u64>,
    missing_ct: u32,
    sum: f64,
    variance_recip: f64,
    maf: f64,
}

struct Plain<'a> {
    panel: &'a Panel,
    /// The variants of the chromosome, by their number in the panel.
    markers: &'a [u32],
    pairphase: bool,
    keep_allele_order: bool,
    /// The founders among the samples.
    founders: &'a [u64],
    raw: Vec<u8>,
}

impl Source for Plain<'_> {
    type V = PlainVar;
    fn load(&mut self, k: usize) -> Result<(PlainVar, bool), Fail> {
        self.panel.read_raw(self.markers[k] as usize, &mut self.raw).map_err(|_| Fail::Read)?;
        let mut g = self.panel.decode(&self.raw);
        let (ll, lh, hh) = (popcount(&g.hom1), popcount(&g.het), popcount(&g.hom2));
        let (maf, reverse) = maf_and_reverse(ll, lh, hh, self.keep_allele_order);
        if reverse { g = g.reversed(); }
        let (hom1, hom2) = if reverse { (hh, ll) } else { (ll, hh) };
        let founder_ct = self.panel.founder_ct() as u32;
        let missing_ct = founder_ct - (ll + lh + hh);
        let called: Vec<u64> = (0..g.het.len()).map(|w| g.hom1[w] | g.het[w] | g.hom2[w]).collect();
        let missing: Vec<u64> = (0..g.het.len()).map(|w| self.founders[w] & !called[w]).collect();
        let hom: Vec<u64> = (0..g.het.len()).map(|w| g.hom1[w] | g.hom2[w]).collect();
        let (stays, sum, variance_recip) = if self.pairphase { (phase_stays([hom1, lh, hom2]), 0.0, 0.0) } else { process_load(hom1, hom2, missing_ct, founder_ct) };
        Ok((PlainVar { g, called, missing, hom, missing_ct, sum, variance_recip, maf }, stays))
    }
    fn tots(&self, v: &PlainVar) -> [u32; 3] { [popcount(&v.g.hom1), popcount(&v.g.het), popcount(&v.g.hom2)] }
    fn r2(&self, fixed: &PlainVar, var: &PlainVar, tots: [&[u32; 3]; 2]) -> Option<f64> {
        let (y, x) = (fixed, var);
        if self.pairphase {
            // counts[3 i + j]: genotype i of the earlier variant with genotype j of the later one
            fn class(v: &Geno, c: usize) -> &[u64] { match c { 0 => &v.hom1, 1 => &v.het, _ => &v.hom2 } }
            let mut counts = [0u32; 9];
            for i in 0..3 { for j in 0..3 { counts[3 * i + j] = count(class(&y.g, i), class(&x.g, j)) as u32; } }
            return r2_phase(&phase_table(&counts, [y.missing_ct == 0, x.missing_ct == 0], tots));
        }
        // the product of the two genotypes, summed over the founders (a missing call is 0)
        let dot = count(&y.g.hom1, &x.g.hom1) + count(&y.g.hom2, &x.g.hom2) - count(&y.g.hom1, &x.g.hom2) - count(&y.g.hom2, &x.g.hom1);
        let founder_ct = self.panel.founder_ct() as u32;
        if y.missing_ct == 0 && x.missing_ct == 0 {
            return Some(r2_nm(dot, founder_ct, y.sum, x.sum, y.variance_recip, x.variance_recip));
        }
        let dp = [
            dot,
            count(&x.g.hom2, &y.called) - count(&x.g.hom1, &y.called),     // the sum of the later variant
            count(&y.g.hom2, &x.called) - count(&y.g.hom1, &x.called),     // the sum of the earlier one
            -count(&x.hom, &y.called),                                     // minus the sums of squares
            -count(&y.hom, &x.called),
        ];
        let mut non_missing_ct = founder_ct - y.missing_ct - x.missing_ct;
        if y.missing_ct != 0 && x.missing_ct != 0 {
            // the founders without a call at either variant were taken off twice
            non_missing_ct += count(&y.missing, &x.missing) as u32;
        }
        Some(r2_of_sums(non_missing_ct, dp))
    }
    fn maf(&self, v: &PlainVar) -> f64 { v.maf }
}
// ---- the fast path: the same walk, sooner ----

/// A count over sets of founders, compiled twice: for any processor, and for an x86-64 one
/// with the population-count instruction, which is taken when the processor has it. Both
/// give the same integers.
macro_rules! counted {
    ($(#[$doc:meta])* fn $name:ident / $body:ident ($($arg:ident: $ty:ty),*) -> $ret:ty $code:block) => {
        #[inline(always)]
        fn $body($($arg: $ty),*) -> $ret $code
        $(#[$doc])*
        #[inline]
        fn $name($($arg: $ty),*) -> $ret {
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "popcnt")]
                unsafe fn with($($arg: $ty),*) -> $ret { $body($($arg),*) }
                // SAFETY: the instruction is there, as just asked
                if !plain_counts() && std::arch::is_x86_feature_detected!("popcnt") { return unsafe { with($($arg),*) }; }
            }
            $body($($arg),*)
        }
    };
}
/// PLINK_FAST_PLAIN_COUNTS=1: the counts without the instruction, for the tests.
fn plain_counts() -> bool {
    static PLAIN: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *PLAIN.get_or_init(|| std::env::var_os("PLINK_FAST_PLAIN_COUNTS").is_some())
}
counted! {
    /// The founders with the same homozygous genotype at both variants, and with opposite ones.
    fn k_dot / k_dot_body(y1: &[u64], y2: &[u64], x1: &[u64], x2: &[u64]) -> [u32; 2] {
        let n = y1.len();
        let (y2, x1, x2) = (&y2[..n], &x1[..n], &x2[..n]);
        let (mut same, mut opposite) = (0u32, 0u32);
        for w in 0..n {
            same += ((y1[w] & x1[w]) | (y2[w] & x2[w])).count_ones();
            opposite += ((y1[w] & x2[w]) | (y2[w] & x1[w])).count_ones();
        }
        [same, opposite]
    }
}
counted! {
    /// The founders of the sets `a1` and `a2` among those in one of the three sets of `b`.
    fn k_among / k_among_body(a1: &[u64], a2: &[u64], b: [&[u64]; 3]) -> [u32; 2] {
        let n = a1.len();
        let (a2, b0, b1, b2) = (&a2[..n], &b[0][..n], &b[1][..n], &b[2][..n]);
        let (mut c1, mut c2) = (0u32, 0u32);
        for w in 0..n {
            let called = b0[w] | b1[w] | b2[w];
            c1 += (a1[w] & called).count_ones();
            c2 += (a2[w] & called).count_ones();
        }
        [c1, c2]
    }
}
counted! {
    /// The founders in one of the three sets of `a` and in one of the three of `b`.
    fn k_both / k_both_body(a: [&[u64]; 3], b: [&[u64]; 3]) -> u32 {
        let n = a[0].len();
        let (a0, a1, a2, b0, b1, b2) = (&a[0][..n], &a[1][..n], &a[2][..n], &b[0][..n], &b[1][..n], &b[2][..n]);
        let mut c = 0u32;
        for w in 0..n { c += ((a0[w] | a1[w] | a2[w]) & (b0[w] | b1[w] | b2[w])).count_ones(); }
        c
    }
}
counted! {
    /// Four cells of the table of two variants: the first two sets of one with those of the other.
    fn k_four / k_four_body(y1: &[u64], yh: &[u64], x1: &[u64], xh: &[u64]) -> [u32; 4] {
        let n = y1.len();
        let (yh, x1, xh) = (&yh[..n], &x1[..n], &xh[..n]);
        let mut c = [0u32; 4];
        for w in 0..n {
            c[0] += (y1[w] & x1[w]).count_ones();
            c[1] += (y1[w] & xh[w]).count_ones();
            c[2] += (yh[w] & x1[w]).count_ones();
            c[3] += (yh[w] & xh[w]).count_ones();
        }
        c
    }
}
counted! {
    /// The nine cells of the table of two variants.
    fn k_nine / k_nine_body(a: [&[u64]; 3], b: [&[u64]; 3]) -> [u32; 9] {
        let n = a[0].len();
        let mut c = [0u32; 9];
        for i in 0..3 { for j in 0..3 {
            let (x, y) = (&a[i][..n], &b[j][..n]);
            let mut t = 0u32;
            for w in 0..n { t += (x[w] & y[w]).count_ones(); }
            c[3 * i + j] = t;
        } }
        c
    }
}

/// A variant in the window of the fast path: its three sets of founders (two copies of the
/// first allele of the file, one, none) and its own counts.
struct FastVar {
    sets: Vec<u64>,
    hom1: u32,
    hom2: u32,
    called: u32,
    /// Every founder has a call.
    complete: bool,
    /// PLINK exchanges the alleles of the variant.
    reverse: bool,
    sum: f64,
    variance_recip: f64,
    maf: f64,
}

struct Fast<'a> {
    panel: &'a Panel,
    markers: &'a [u32],
    pairphase: bool,
    keep_allele_order: bool,
    words: usize,
    /// The genotypes of a stretch of variants, read together, and the first of them.
    buf: Vec<u64>,
    buf_first: usize,
    buf_len: usize,
    /// Sets of variants that left the window, to be used again.
    spare: Vec<Vec<u64>>,
}

/// How many variants the fast path reads at a time.
const STRETCH: usize = 512;

impl Source for Fast<'_> {
    type V = FastVar;
    fn load(&mut self, k: usize) -> Result<(FastVar, bool), Fail> {
        let (words, per) = (self.words, 3 * self.words);
        if k < self.buf_first || k >= self.buf_first + self.buf_len {
            let n = STRETCH.min(self.markers.len() - k);
            self.buf.resize(n * per, 0);
            self.panel.load_genos(&self.markers[k..k + n], false, &mut self.buf[..n * per], 1).map_err(|_| Fail::Read)?;
            self.buf_first = k;
            self.buf_len = n;
        }
        let at = (k - self.buf_first) * per;
        let mut sets = self.spare.pop().unwrap_or_default();
        sets.clear();
        sets.extend_from_slice(&self.buf[at..at + per]);
        let (ll, lh, hh) = (popcount(&sets[..words]), popcount(&sets[words..2 * words]), popcount(&sets[2 * words..]));
        let (maf, reverse) = maf_and_reverse(ll, lh, hh, self.keep_allele_order);
        let founder_ct = self.panel.founder_ct() as u32;
        let called = ll + lh + hh;
        // the sign of a variant's genotypes changes nothing in the r2 of --indep-pairwise:
        // every sum of a pair changes its sign or keeps it, and the products are exact
        let (hom1, hom2) = if reverse { (hh, ll) } else { (ll, hh) };
        let (stays, sum, variance_recip) = if self.pairphase { (phase_stays([hom1, lh, hom2]), 0.0, 0.0) } else { process_load(hom1, hom2, founder_ct - called, founder_ct) };
        Ok((FastVar { sets, hom1, hom2, called, complete: called == founder_ct, reverse, sum, variance_recip, maf }, stays))
    }
    fn tots(&self, v: &FastVar) -> [u32; 3] { [v.hom1, v.called - v.hom1 - v.hom2, v.hom2] }
    fn r2(&self, fixed: &FastVar, var: &FastVar, tots: [&[u32; 3]; 2]) -> Option<f64> {
        let words = self.words;
        let (y, x) = (fixed, var);
        // the sets of each variant by PLINK's genotype: -1 (two copies of its first allele), 0, 1
        let (y1, yh, y2) = if y.reverse { (&y.sets[2 * words..], &y.sets[words..2 * words], &y.sets[..words]) } else { (&y.sets[..words], &y.sets[words..2 * words], &y.sets[2 * words..]) };
        let (x1, xh, x2) = if x.reverse { (&x.sets[2 * words..], &x.sets[words..2 * words], &x.sets[..words]) } else { (&x.sets[..words], &x.sets[words..2 * words], &x.sets[2 * words..]) };
        if self.pairphase {
            // four counts of the table, the others from the totals of the variants when no
            // call is missing
            let mut c = [0u32; 9];
            if y.complete && x.complete {
                let [c00, c01, c10, c11] = k_four(y1, yh, x1, xh);
                c[0] = c00; c[1] = c01; c[3] = c10; c[4] = c11;
            } else {
                c = k_nine([y1, yh, y2], [x1, xh, x2]);
            }
            return r2_phase(&phase_table(&c, [y.complete, x.complete], tots));
        }
        // the founders with the same homozygous genotype at both, and with opposite ones: the
        // two sets of each count share no founder
        let [same, opposite] = k_dot(y1, y2, x1, x2);
        let dot = same as i32 - opposite as i32;
        let founder_ct = self.panel.founder_ct() as u32;
        if y.complete && x.complete {
            return Some(r2_nm(dot, founder_ct, y.sum, x.sum, y.variance_recip, x.variance_recip));
        }
        // the homozygous founders of one variant among those called at the other: all of
        // them when the other has no missing call
        let (mut x1cy, mut x2cy, mut y1cx, mut y2cx) = (x.hom1, x.hom2, y.hom1, y.hom2);
        let mut non_missing_ct = if y.complete { x.called } else { y.called };
        if !y.complete {
            [x1cy, x2cy] = k_among(x1, x2, [y1, yh, y2]);
        }
        if !x.complete {
            [y1cx, y2cx] = k_among(y1, y2, [x1, xh, x2]);
        }
        if !y.complete && !x.complete {
            non_missing_ct = k_both([y1, yh, y2], [x1, xh, x2]);
        }
        let dp = [dot, x2cy as i32 - x1cy as i32, y2cx as i32 - y1cx as i32, -((x1cy + x2cy) as i32), -((y1cx + y2cx) as i32)];
        Some(r2_of_sums(non_missing_ct, dp))
    }
    fn maf(&self, v: &FastVar) -> f64 { v.maf }
    fn done(&mut self, v: FastVar) { if self.spare.len() < 64 { self.spare.push(v.sets); } }
}

/// The whole run: `plink --bfile <panel> [--extract <file>] [--keep-allele-order]
/// --indep-pairwise ... --out <out_name>` (or `--indep-pairphase`). `panel` is the fileset, or
/// how PLINK stopped when it could not load it; `extract_file` holds the bytes of the file
/// given to `--extract`; `warnings` are the lines `parse_params` returned with the
/// parameters. A status of -1 marks a case this port refuses (the log then ends with a line
/// starting with "plink_fast: not ported").
pub fn plink_indep(panel: Result<&Panel, &Stop>, extract_file: Option<&[u8]>, keep_allele_order: bool, params: &PruneParams, warnings: &[String], out_name: &str, run: Run) -> PruneResult {
    let flag = if params.pairphase { "-pairphase" } else { "-pairwise" };
    // the fileset, --extract, and the lines up to "... pass filters and QC."
    let (mut log, kept): (Vec<String>, Vec<u32>) = match extract_file {
        Some(file) => match extract_step_v2(panel, file) {
            Ok((log, kept)) => (log, kept.into_iter().map(|i| i as u32).collect()),
            Err(r) => return PruneResult { status: r.status, log: if r.status == -1 { r.log } else { warnings.iter().cloned().chain(r.log).collect() }, prune_in: None, prune_out: None },
        },
        None => {
            let panel = match panel { Ok(p) => p, Err(stop) => return PruneResult::stop(warnings.to_vec(), stop.clone()) };
            if let Some(what) = panel.not_ported() { return PruneResult::stop(Vec::new(), not_ported(what)); }
            let mut log = load_log(panel);
            if let Some(stop) = panel.bed_stop() { let mut l = warnings.to_vec(); l.extend(log); return PruneResult::stop(l, stop.clone()); }
            log.extend(founders_line(panel));
            log.extend(pass_line(panel.len(), panel));
            (log, (0..panel.len() as u32).collect())
        }
    };
    log.splice(0..0, warnings.iter().cloned());
    let panel = panel.ok().unwrap();
    if panel.unsorted_bp() {
        return PruneResult::stop(log, Stop::new(5, "Error: LD-based pruning requires a sorted .bim.  Retry this command after using\n--make-bed to sort your data.\n"));
    }
    if panel.founder_ct() < 2 {
        log.push(format!("Warning: Skipping --indep{flag} since there are less than two founders."));
        log.push("(--make-founders may come in handy here.)".into());
        return PruneResult { status: 0, log, prune_in: None, prune_out: None };
    }
    // the chromosomes in the order of the file, each with its variants that passed the filters
    let mut chroms: Vec<(u8, &[u32])> = Vec::new();
    let mut marker_ct = kept.len();
    let mut k = 0usize;
    while k < kept.len() {
        let b = panel.block(kept[k] as usize);
        let end = k + kept[k..].partition_point(|&i| (i as usize) < b.end);
        if b.chrom != 0 { chroms.push((b.chrom, &kept[k..end])); } else { marker_ct -= end - k; }
        k = end;
    }
    if panel.has_chromosome(0) {
        let ulii = kept.len() - marker_ct;
        log.push(format!("--indep{flag}: Ignoring {ulii} chromosome 0 variant{}.", if ulii == 1 { "" } else { "s" }));
    }
    if marker_ct < 2 {
        log.push(if params.pairphase { "Error: Too few variants for --indep-pairphase.".to_string() } else { "Error: Too few valid variants for --indep-pairwise.".to_string() });
        return PruneResult { status: 3, log, prune_in: None, prune_out: None };
    }
    let positions: Vec<Vec<u32>> = chroms.iter().map(|(_, m)| m.iter().map(|&i| panel.pos(i as usize)).collect()).collect();
    // the number of variants PLINK's buffers hold
    let mut window_max: u32 = 1;
    if params.window_is_kb {
        // by chromosome number, as PLINK goes through them
        let mut order: Vec<usize> = (0..chroms.len()).collect();
        order.sort_by_key(|&c| chroms[c].0);
        for c in order { window_max = chrom_window_max(&positions[c], 0x7fffffff, params.window_size.wrapping_mul(1000), window_max); }
    } else {
        window_max = params.window_size;
    }
    let founders: Vec<u64> = (0..panel.words()).map(|w| (64 * w..(64 * w + 64).min(panel.n_samples())).filter(|&s| panel.is_founder(s)).fold(0u64, |f, s| f | 1 << (s % 64))).collect();
    let one = |c: usize| -> Result<(Vec<bool>, usize), Fail> {
        let markers = chroms[c].1;
        if run.plain {
            let mut src = Plain { panel, markers, pairphase: params.pairphase, keep_allele_order, founders: &founders, raw: vec![0u8; panel.bytes_per_variant()] };
            walk(&mut src, &positions[c], params, window_max as usize)
        } else {
            let mut src = Fast { panel, markers, pairphase: params.pairphase, keep_allele_order, words: panel.words(), buf: Vec::new(), buf_first: 0, buf_len: 0, spare: Vec::new() };
            walk(&mut src, &positions[c], params, window_max as usize)
        }
    };
    // PLINK works through the chromosomes one after the other, and stops at the first failure
    let results: Vec<Result<(Vec<bool>, usize), Fail>> = if run.plain || run.threads == 1 {
        let mut r = Vec::new();
        for c in 0..chroms.len() { r.push(one(c)); if r.last().unwrap().is_err() { break; } }
        r
    } else {
        // the chromosomes with the most variants first
        let mut order: Vec<usize> = (0..chroms.len()).collect();
        order.sort_by_key(|&c| std::cmp::Reverse(chroms[c].1.len()));
        let mut by_order: Vec<Option<Result<(Vec<bool>, usize), Fail>>> = crate::par::map(order.len(), run.threads, &|j| Some(one(order[j])));
        let mut r: Vec<Option<Result<(Vec<bool>, usize), Fail>>> = (0..chroms.len()).map(|_| None).collect();
        for (j, &c) in order.iter().enumerate() { r[c] = by_order[j].take(); }
        r.into_iter().map(|x| x.unwrap()).collect()
    };
    let mut tot_exclude_ct = 0usize;
    let mut pruned: Vec<Vec<bool>> = Vec::with_capacity(chroms.len());
    for (c, r) in results.into_iter().enumerate() {
        match r {
            Ok((p, cur_exclude_ct)) => {
                log.push(format!("Pruned {cur_exclude_ct} variant{} from chromosome {}, leaving {}.", if cur_exclude_ct == 1 { "" } else { "s" }, chroms[c].0, chroms[c].1.len() - cur_exclude_ct));
                tot_exclude_ct += cur_exclude_ct;
                pruned.push(p);
            }
            Err(Fail::Read) => { log.push("Error: File read failure.".into()); return PruneResult { status: 7, log, prune_in: None, prune_out: None }; }
            Err(Fail::PastTheWindow) => return PruneResult::stop(Vec::new(), not_ported(PAST_THE_WINDOW)),
        }
    }
    log.push(format!("Pruning complete.  {tot_exclude_ct} of {marker_ct} variants removed."));
    // ld_prune_write(): the two lists, by chromosome number
    let mut order: Vec<usize> = (0..chroms.len()).collect();
    order.sort_by_key(|&c| chroms[c].0);
    let (mut prune_in, mut prune_out) = (Vec::new(), Vec::new());
    for c in order {
        for (k, &i) in chroms[c].1.iter().enumerate() {
            let list = if pruned[c][k] { &mut prune_out } else { &mut prune_in };
            list.extend_from_slice(panel.id(i as usize));
            list.push(b'\n');
        }
    }
    log.extend(wordwrap(&format!("Marker lists written to {out_name}.prune.in and {out_name}.prune.out .\n")));
    PruneResult { status: 0, log, prune_in: Some(prune_in), prune_out: Some(prune_out) }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn numbers_of_the_command_line() {
        assert_eq!(scan_posint_defcap(b"50"), Some(50));
        assert_eq!(scan_posint_defcap(b"50kb"), Some(50));
        assert_eq!(scan_posint_defcap(b"+0050x"), Some(50));
        assert_eq!(scan_posint_defcap(b"2.5"), Some(2));
        assert_eq!(scan_posint_defcap(b"0"), None);
        assert_eq!(scan_posint_defcap(b"0kb"), None);
        assert_eq!(scan_posint_defcap(b"-5"), None);
        assert_eq!(scan_posint_defcap(b"++5"), None);
        assert_eq!(scan_posint_defcap(b"2147483646"), Some(2147483646));
        assert_eq!(scan_posint_defcap(b"2147483647"), None);
        assert_eq!(scan_posint_defcapx(b"5.0"), Some(5));
        assert_eq!(scan_posint_defcapx(b"5e0"), Some(5));
        assert_eq!(scan_posint_defcapx(b"2.5"), None);
        assert_eq!(scan_posint_defcapx(b"0"), None);
        assert_eq!(scan_posint_defcapx(b"nan"), None);
        assert_eq!(scan_posint_defcapx(b"5x"), None);
        assert!(match_upper(b"kB", b"KB") && !match_upper(b"kbx", b"KB") && !match_upper(b"k", b"KB"));
    }
    #[test]
    fn the_frequency_plink_keeps() {
        // 0.1 as PLINK holds it after it has exchanged the alleles: 1 - (1 - 0.1)
        assert_eq!(maf_and_reverse(81, 18, 1, false), (1.0 - (1.0 - 0.1), true));
        assert_eq!(maf_and_reverse(81, 18, 1, true), (0.1, false));
        assert_eq!(maf_and_reverse(1, 18, 81, false), (1.0 - 0.9, false));
        assert_eq!(maf_and_reverse(0, 0, 0, false), (0.5, false));
    }
}
