// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! The LD reports of PLINK v1.90b7.2: `--r` and `--r2` as a matrix (`square`, `square0`,
//! `triangle`, with `spaces`, `bin` or `bin4`) and as a table of pairs (with `inter-chr`,
//! `in-phase`, `with-freqs`, `d`, `dprime`, `dprime-signed`, the windows `--ld-window`,
//! `--ld-window-kb`, `--ld-window-cm`, `--ld-window-r2` and the lists `--ld-snp`, `--ld-snps`,
//! `--ld-snp-list`), with or without `--keep-allele-order` and `--extract`, and `--ld`.
//! Follows plink_ld.c (`ld_report`, `ld_report_matrix`, `ld_matrix_emitn`, `ld_block_thread`,
//! `ld_report_regular`, `ld_regular_emitn`, `ld_report_dprime`, `ld_dprime_thread`),
//! plink_common.c (`window_back`, `window_forward`, `uint32arr_greater_than`,
//! `doublearr_greater_than`, `string_range_list_to_bitarr2`, `scan_token_ct_len`),
//! plink_data.c (`load_bim`, the centimorgan column), plink_filter.c (`calc_freqs_and_hwe`),
//! plink_misc.c (`calc_plink_maxsnp`) and plink.c (`calc_marker_reverse_bin`, the order of
//! the steps).
//!
//! Two different numbers carry the name r here, as in PLINK. Without `d`, `dprime` or
//! `dprime-signed` it is the correlation of the allele counts of `ldmat` (five integer sums
//! over the founders called at both variants). With one of the three it comes from the
//! haplotype frequencies that `phase` estimates for `--clump`.
//!
//! Every report has a plain path (one variant read at a time, every count taken directly,
//! one thread) and a fast path (the variants of a stretch read together, fewer counts, the
//! rows side by side) that writes the same bytes.
#![allow(clippy::excessive_precision, clippy::too_many_arguments)]

use crate::clump::{founders_line, load_log, not_ported, pass_line};
use crate::ldmat::extract_v2;
use crate::numfmt::{dtoa_g, right, scan_double};
use crate::panel::{tokens, Panel, Run, Stop};
use crate::phase::{em_phase_hethet, SMALL_EPSILON};
use crate::wrap::{wordwrap, wordwrap_open};
use std::collections::HashMap;

/// The shape of a matrix.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shape { Square, Square0, Triangle }

/// How the cells of a matrix are written: text with tabs, text with spaces, doubles, floats.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Cells { Tabs, Spaces, Bin, Bin4 }

/// The second column of numbers of a table.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Dx { No, D, Dprime, DprimeSigned }

/// The variants a table has rows for.
#[derive(Clone, Debug)]
pub enum Subset {
    All,
    /// `--ld-snp ID`
    Snp(String),
    /// `--ld-snp-list FILE`: the name of the file, and its bytes, or whether what could not
    /// be read is a directory.
    List { name: String, file: Result<Vec<u8>, bool> },
    /// `--ld-snps`: the names in the order of the command line; `true` marks a name that
    /// starts a range, which the next name ends.
    Snps(Vec<(Vec<u8>, bool)>),
}

/// `--r` or `--r2` with its modifiers and the `--ld-window` flags, as PLINK holds them after
/// its command line is read.
#[derive(Clone, Debug)]
pub struct Report {
    pub r2: bool,
    pub matrix: Option<(Shape, Cells)>,
    pub inter_chr: bool,
    pub in_phase: bool,
    pub with_freqs: bool,
    pub dx: Dx,
    pub yes_really: bool,
    /// `--ld-window` (10)
    pub window_size: u32,
    /// `--ld-window-kb` in base pairs (1000000)
    pub window_bp: u32,
    /// `--ld-window-r2` (0.2)
    pub window_r2: f64,
    /// `--ld-window-cm`, already multiplied by 1 + 2^-44 as PLINK's command line does
    pub window_cm: Option<f64>,
    pub subset: Subset,
}

/// One run of PLINK with `--ld`, `--r` or `--r2`.
#[derive(Clone, Debug)]
pub struct Job {
    /// The value of `--bfile` (the `.bim` file is read again for the centimorgans).
    pub bfile: String,
    /// `--extract FILE`: the name, and the bytes or whether what could not be read is a directory.
    pub extract: Option<(String, Result<Vec<u8>, bool>)>,
    pub keep_allele_order: bool,
    /// `--ld A B [hwe-midp]`
    pub ld: Option<(String, String, bool)>,
    pub report: Option<Report>,
}

/// What the run leaves behind.
#[derive(Clone, Debug, PartialEq)]
pub struct LdRun {
    /// PLINK's exit status (-1: a case this port refuses, the log says which).
    pub status: i32,
    pub log: Vec<String>,
    /// The file PLINK writes: what follows the value of `--out` in its name ("ld", "ld.bin"),
    /// and its bytes.
    pub file: Option<(&'static str, Vec<u8>)>,
}

fn stop(status: i32, line: &str) -> Stop { Stop { status, log: vec![line.to_string()] } }
fn unreadable(name: &str, is_dir: bool) -> Stop { if is_dir { stop(7, "Error: File read failure.") } else { stop(2, &format!("Error: Failed to open {name}.")) } }
fn popcount(v: &[u64]) -> u32 { v.iter().map(|w| w.count_ones()).sum() }
fn and_count(a: &[u64], b: &[u64]) -> i32 { a.iter().zip(b).map(|(x, y)| (x & y).count_ones() as i32).sum() }

/// The 0.4.0 routine. With `--ld-window-cm` it always takes column three for centimorgans,
/// even in a five-column `.bim` file. See [`plink_ld_v2`] for PLINK's rule.
pub fn plink_ld(panel: Result<&Panel, &Stop>, job: &Job, out_name: &str, run: Run) -> LdRun {
    plink_ld_by(panel, job, out_name, run, false)
}

/// The whole run. `out_name` is the value of `--out` (it appears in the log).
/// Like PLINK, treat a missing centimorgan column as zeros.
pub fn plink_ld_v2(panel: Result<&Panel, &Stop>, job: &Job, out_name: &str, run: Run) -> LdRun {
    plink_ld_by(panel, job, out_name, run, true)
}

fn plink_ld_by(panel: Result<&Panel, &Stop>, job: &Job, out_name: &str, run: Run, detect_layout: bool) -> LdRun {
    let mut log = Vec::new();
    match run_job(panel, job, out_name, run, &mut log, detect_layout) {
        Ok(file) => LdRun { status: 0, log, file },
        Err(stop) => { log.extend(stop.log); LdRun { status: stop.status, log, file: None } }
    }
}

fn run_job(panel: Result<&Panel, &Stop>, job: &Job, out_name: &str, run: Run, log: &mut Vec<String>, detect_layout: bool) -> Result<Option<(&'static str, Vec<u8>)>, Stop> {
    // load_bim() reads the centimorgans for a table with --ld-window-cm, and stops on one it
    // cannot read before anything is logged
    let cm_needed = job.report.as_ref().is_some_and(|r| r.matrix.is_none() && r.window_cm.is_some());
    let mut bim: Option<Vec<BimLine>> = None;
    if cm_needed {
        match std::fs::read(format!("{}.bim", job.bfile)).ok().map(|b| scan_bim(&b, detect_layout)) {
            Some(Ok(lines)) => bim = Some(lines),
            Some(Err(BimStop::BadCm(line))) => {
                if panel.is_err() { return Err(not_ported("a fileset that cannot be loaded and has a centimorgan position that cannot be read, with --ld-window-cm")); }
                return Err(stop(3, &format!("Error: Invalid centimorgan position on line {line} of .bim file.")));
            }
            Some(Err(BimStop::Other)) | None => if panel.is_ok() { return Err(not_ported("--ld-window-cm on this .bim file")); },
        }
    }
    let panel = match panel { Ok(p) => p, Err(s) => return Err(s.clone()) };
    if let Some(what) = panel.not_ported() { return Err(not_ported(what)); }
    log.extend(load_log(panel));
    let kept: Vec<usize> = match &job.extract {
        None => (0..panel.len()).collect(),
        Some((name, Err(is_dir))) => return Err(unreadable(name, *is_dir)),
        Some((_, Ok(bytes))) => {
            let (kept, duplicate_ct) = extract_v2(panel, bytes);
            if kept.is_empty() { return Err(Stop::new(12, "Error: No variants remaining after --extract.\n")); }
            log.push(format!("--extract: {} variant{} remaining.", kept.len(), if kept.len() == 1 { "" } else { "s" }));
            if duplicate_ct != 0 { log.push(format!("Warning: At least {duplicate_ct} duplicate ID{} in --extract file.", if duplicate_ct == 1 { "" } else { "s" })); }
            kept
        }
    };
    if let Some(s) = panel.bed_stop() { return Err(s.clone()); }
    log.extend(founders_line(panel));
    log.extend(pass_line(kept.len(), panel));
    if let Some((a, b, midp)) = &job.ld {
        log.extend(crate::twolocus::twolocus(panel, &kept, job.keep_allele_order, a, b, *midp)?);
    }
    let Some(rep) = &job.report else { return Ok(None) };
    let windowed = rep.matrix.is_none() && !rep.inter_chr;
    let mut space: Option<USpace> = None;
    if windowed {
        if panel.unsorted_bp() {
            return Err(Stop::new(5, "Error: Windowed --r/--r2 runs require a sorted .bim.  Retry this command after\nusing --make-bed to sort your data.\n"));
        }
        space = Some(match &bim {
            Some(lines) => {
                let (space, unsorted_cm) = USpace::from_bim(panel, &kept, lines)?;
                if unsorted_cm {
                    return Err(Stop::new(5, "Error: --ld-window-cm requires nondecreasing CM values on each chromosome.\nRetry this command after regenerating your CM coordinates.\n"));
                }
                space
            }
            None => USpace::from_panel(panel, &kept),
        });
    }
    let name = if rep.r2 { "2" } else { "" };
    if panel.founder_ct() < 2 {
        log.push(format!("Warning: Skipping --r{name} since there are less than two founders."));
        log.push("(--make-founders may come in handy here.)".into());
        return Ok(None);
    }
    if panel.founder_ct() >= 0x20000000 { return Err(stop(5, "Error: --r/--r2 does not support >= 2^29 samples.")); }
    let whole = matches!(rep.subset, Subset::All);
    if kept.len() > 400000 && !rep.yes_really && (rep.matrix.is_some() || (rep.inter_chr && whole && (!rep.r2 || rep.window_r2 == 0.0))) {
        return Err(Stop::new(5, "Error: Gigantic (over 400k loci) --r/--r2 unfiltered, non-distributed\ncomputation.  Rerun with the 'yes-really' modifier if you are SURE you have\nenough hard drive space and want to do this.\n"));
    }
    if rep.in_phase && (0..panel.len()).any(|i| panel.allele1(i).len().max(panel.allele2(i).len()) > 30000) {
        return Err(not_ported("--r/--r2 in-phase on a fileset with an allele code of more than 30000 characters"));
    }
    match rep.matrix {
        Some((shape, cells)) => matrix(panel, &kept, job.keep_allele_order, rep, shape, cells, out_name, run, log),
        None => table(panel, &kept, job.keep_allele_order, rep, space.as_ref(), out_name, run, log),
    }
}

// ---- the genotypes of a stretch of variants ----

/// Variants ready for the counts: for each its three sets (two copies of the first allele,
/// one, none; after the exchange of the alleles where PLINK exchanges them), the founders
/// with a call, those with a homozygous call, and the sizes of the sets.
struct Loaded {
    words: usize,
    sets: Vec<u64>,
    called: Vec<u64>,
    hom: Vec<u64>,
    tot: Vec<[u32; 3]>,
    /// whether the alleles are exchanged (`marker_reverse`)
    rev: Vec<bool>,
    /// `set_allele_freqs`: the frequency of the second allele after the exchange
    freq: Vec<f64>,
    founder_ct: u32,
}
impl Loaded {
    fn set(&self, v: usize, k: usize) -> &[u64] { &self.sets[(3 * v + k) * self.words..(3 * v + k + 1) * self.words] }
    fn called(&self, v: usize) -> &[u64] { &self.called[v * self.words..(v + 1) * self.words] }
    fn hom(&self, v: usize) -> &[u64] { &self.hom[v * self.words..(v + 1) * self.words] }
    fn full(&self, v: usize) -> bool { self.tot[v][0] + self.tot[v][1] + self.tot[v][2] == self.founder_ct }

    /// The variants `markers` of the panel. On the plain path one at a time, as PLINK reads
    /// them; otherwise together.
    fn load(panel: &Panel, markers: &[usize], keep_allele_order: bool, run: Run) -> Result<Loaded, Stop> {
        let words = panel.words();
        let n = markers.len();
        let read_fail = |_| stop(7, "Error: File read failure.");
        let mut sets = vec![0u64; 3 * words * n];
        if run.plain {
            for (v, &i) in markers.iter().enumerate() {
                let g = panel.geno(i).map_err(read_fail)?;
                sets[3 * v * words..(3 * v + 1) * words].copy_from_slice(&g.hom1);
                sets[(3 * v + 1) * words..(3 * v + 2) * words].copy_from_slice(&g.het);
                sets[(3 * v + 2) * words..(3 * v + 3) * words].copy_from_slice(&g.hom2);
            }
        } else {
            let m: Vec<u32> = markers.iter().map(|&i| i as u32).collect();
            panel.load_genos(&m, false, &mut sets, run.threads).map_err(read_fail)?;
        }
        let mut l = Loaded { words, sets, called: vec![0u64; words * n], hom: vec![0u64; words * n], tot: Vec::with_capacity(n), rev: Vec::with_capacity(n), freq: Vec::with_capacity(n), founder_ct: panel.founder_ct() as u32 };
        for v in 0..n {
            let (ll, lh, hh) = (popcount(l.set(v, 0)), popcount(l.set(v, 1)), popcount(l.set(v, 2)));
            // calc_freqs_and_hwe(): the frequency of the second allele among the founders
            let uii = 2 * (ll + lh + hh);
            let freq = if uii == 0 { 0.5 } else { (2 * hh + lh) as f64 / uii as f64 };
            // calc_marker_reverse_bin(): the first allele becomes the rarer one
            let rev = !keep_allele_order && freq < 0.5;
            if rev {
                let (a, b) = l.sets[3 * v * words..(3 * v + 3) * words].split_at_mut(2 * words);
                a[..words].swap_with_slice(b);
                l.freq.push(1.0 - freq);
                l.tot.push([hh, lh, ll]);
            } else {
                l.freq.push(freq);
                l.tot.push([ll, lh, hh]);
            }
            l.rev.push(rev);
            for w in 0..words {
                let (a, h, b) = (l.sets[3 * v * words + w], l.sets[(3 * v + 1) * words + w], l.sets[(3 * v + 2) * words + w]);
                l.called[v * words + w] = a | h | b;
                l.hom[v * words + w] = a | b;
            }
        }
        Ok(l)
    }

    /// The number of founders called at both variants and the five sums of `ld_dot_prod`
    /// (a genotype counts -1, 0 or 1).
    fn sums(&self, y: usize, x: usize, plain: bool) -> (i32, [i32; 5]) {
        let (y1, y2, x1, x2) = (self.set(y, 0), self.set(y, 2), self.set(x, 0), self.set(x, 2));
        if plain {
            let n = and_count(self.called(y), self.called(x));
            let dp0 = and_count(y1, x1) + and_count(y2, x2) - and_count(y1, x2) - and_count(y2, x1);
            let dp1 = and_count(x2, self.called(y)) - and_count(x1, self.called(y));
            let dp2 = and_count(y2, self.called(x)) - and_count(y1, self.called(x));
            let dp3 = -and_count(self.hom(x), self.called(y));
            let dp4 = -and_count(self.hom(y), self.called(x));
            return (n, [dp0, dp1, dp2, dp3, dp4]);
        }
        // the same integers from fewer counts: the two sets of equal genotypes share no
        // founder, nor do the two of opposite ones, and a variant without a missing call
        // brings its own totals
        let (mut same, mut opposite) = (0u32, 0u32);
        for w in 0..self.words {
            same += ((y1[w] & x1[w]) | (y2[w] & x2[w])).count_ones();
            opposite += ((y1[w] & x2[w]) | (y2[w] & x1[w])).count_ones();
        }
        let dp0 = same as i32 - opposite as i32;
        let (ty, tx) = (self.tot[y], self.tot[x]);
        let (fy, fx) = (self.full(y), self.full(x));
        let n = if fy { (tx[0] + tx[1] + tx[2]) as i32 } else if fx { (ty[0] + ty[1] + ty[2]) as i32 } else { and_count(self.called(y), self.called(x)) };
        let (dp1, dp3) = if fy { (tx[2] as i32 - tx[0] as i32, -((tx[0] + tx[2]) as i32)) }
            else { (and_count(x2, self.called(y)) - and_count(x1, self.called(y)), -and_count(self.hom(x), self.called(y))) };
        let (dp2, dp4) = if fx { (ty[2] as i32 - ty[0] as i32, -((ty[0] + ty[2]) as i32)) }
            else { (and_count(y2, self.called(x)) - and_count(y1, self.called(x)), -and_count(self.hom(y), self.called(x))) };
        (n, [dp0, dp1, dp2, dp3, dp4])
    }

    /// The table of genotype counts of two variants among the founders called at both:
    /// `counts[3 a + b]`, a the genotype of the first variant.
    fn table(&self, a: usize, b: usize, plain: bool) -> [u32; 9] {
        let mut c = [0u32; 9];
        if plain || (!self.full(a) && !self.full(b)) {
            for i in 0..3 { for j in 0..3 { c[3 * i + j] = and_count(self.set(a, i), self.set(b, j)) as u32; } }
            return c;
        }
        // four counts, the rest from the totals of a variant where the other has no missing call
        for i in 0..2 { for j in 0..2 { c[3 * i + j] = and_count(self.set(a, i), self.set(b, j)) as u32; } }
        if self.full(b) {
            for i in 0..2 { c[3 * i + 2] = self.tot[a][i] - c[3 * i] - c[3 * i + 1]; }
        } else {
            for i in 0..2 { c[3 * i + 2] = and_count(self.set(a, i), self.set(b, 2)) as u32; }
        }
        if self.full(a) {
            for j in 0..3 { c[6 + j] = self.tot[b][j] - c[j] - c[3 + j]; }
        } else {
            for j in 0..3 { c[6 + j] = and_count(self.set(a, 2), self.set(b, j)) as u32; }
        }
        c
    }
}

/// The correlation of `ld_block_thread` in doubles: r, or r2 with the sign of r (`signed`:
/// the tables) or without it (the matrices).
fn corr(n: i32, dp: &[i32; 5], r2: bool, signed: bool) -> f64 {
    let non_missing_ctd = n as f64;
    let mut dxx = dp[1] as f64;
    let dyy = dp[2] as f64;
    let cov12 = dp[0] as f64 * non_missing_ctd - dxx * dyy;
    dxx = (dp[3] as f64 * non_missing_ctd + dxx * dxx) * (dp[4] as f64 * non_missing_ctd + dyy * dyy);
    if !r2 { cov12 / dxx.sqrt() } else if !signed { (cov12 * cov12) / dxx } else { (cov12.abs() * cov12) / dxx }
}

/// The same in floats, for `bin4`.
fn corr_f(n: i32, dp: &[i32; 5], r2: bool) -> f32 {
    let non_missing_ctf = n as f32;
    let mut fxx = dp[1] as f32;
    let fyy = dp[2] as f32;
    let cov12_f = dp[0] as f32 * non_missing_ctf - fxx * fyy;
    fxx = (dp[3] as f32 * non_missing_ctf + fxx * fxx) * (dp[4] as f32 * non_missing_ctf + fyy * fyy);
    if !r2 { cov12_f / fxx.sqrt() } else { (cov12_f * cov12_f) / fxx }
}

/// "--r square to O.ld ... " is logged first, and "done." completes the line.
fn open_done(message: &str) -> Vec<String> {
    format!("{}done.", wordwrap_open(message, 16)).split('\n').map(|s| s.to_string()).collect()
}

// ---- the matrices ----

fn matrix(panel: &Panel, kept: &[usize], keep_allele_order: bool, rep: &Report, shape: Shape, cells: Cells, out_name: &str, run: Run, log: &mut Vec<String>) -> Result<Option<(&'static str, Vec<u8>)>, Stop> {
    let m = kept.len();
    let l = Loaded::load(panel, kept, keep_allele_order, run)?;
    let row = |y: usize| -> Vec<u8> {
        let end = if shape == Shape::Square { m } else { y + 1 };
        let mut out: Vec<u8> = Vec::new();
        match cells {
            Cells::Bin => {
                out.reserve(8 * m);
                for x in 0..end { let (n, dp) = l.sums(y, x, run.plain); out.extend_from_slice(&nan_x86(corr(n, &dp, rep.r2, false)).to_le_bytes()); }
                if shape == Shape::Square0 { out.resize(8 * m, 0); }
            }
            Cells::Bin4 => {
                out.reserve(4 * m);
                for x in 0..end { let (n, dp) = l.sums(y, x, run.plain); out.extend_from_slice(&nan_x86_f(corr_f(n, &dp, rep.r2)).to_le_bytes()); }
                if shape == Shape::Square0 { out.resize(4 * m, 0); }
            }
            Cells::Tabs | Cells::Spaces => {
                let delimiter = if cells == Cells::Spaces { b' ' } else { b'\t' };
                for x in 0..end {
                    let (n, dp) = l.sums(y, x, run.plain);
                    dtoa_g(corr(n, &dp, rep.r2, false), &mut out);
                    out.push(delimiter);
                }
                if shape == Shape::Square0 { for _ in end..m { out.push(b'0'); out.push(delimiter); } }
                // the last tab gives way to the end of the line; a space stays
                if delimiter == b'\t' { out.pop(); }
                out.push(b'\n');
            }
        }
        out
    };
    let rows: Vec<Vec<u8>> = crate::par::map(m, run.threads, &row);
    let file = rows.concat();
    let binary = matches!(cells, Cells::Bin | Cells::Bin4);
    let ext: &'static str = if binary { "ld.bin" } else { "ld" };
    let shape_name = match shape { Shape::Square => "square", Shape::Square0 => "square0", Shape::Triangle => "triangle" };
    let cells_name = match cells { Cells::Bin => " bin", Cells::Bin4 => " bin4", _ => "" };
    log.extend(open_done(&format!("--r{} {shape_name}{cells_name} to {out_name}.{ext} ... ", if rep.r2 { "2" } else { "" })));
    Ok(Some((ext, file)))
}

// ---- the centimorgans, and PLINK's numbering of the variants ----

/// One line of the `.bim` file that holds a variant.
struct BimLine {
    chrom: Vec<u8>,
    /// None for the token "0", which PLINK does not read as a number
    cm: Option<f64>,
    negative_bp: bool,
}
enum BimStop { BadCm(usize), Other }

/// The centimorgan column as `load_bim` reads it: the token "0" (a `0` followed by nothing
/// that C's `char` holds above the space) is left alone, anything else goes through strtod.
fn scan_bim(bytes: &[u8], detect_layout: bool) -> Result<Vec<BimLine>, BimStop> {
    let mut lines = Vec::new();
    let mut has_cm = true;
    let body = bytes.strip_suffix(b"\n").unwrap_or(bytes);
    if body.is_empty() { return Ok(lines); }
    for (n, line) in body.split(|&c| c == b'\n').enumerate() {
        let t = tokens(line);
        if t.is_empty() || t[0][0] == b'#' { continue; }
        // As in Panel::load_bim, the first variant decides the layout for every row.
        if detect_layout && lines.is_empty() {
            if t.len() < 5 { return Err(BimStop::Other); }
            has_cm = t.len() >= 6;
        }
        let bp = t.get(if has_cm { 3 } else { 2 }).ok_or(BimStop::Other)?;
        let c = if has_cm { t[2] } else { b"0" };
        let zero = c[0] == b'0' && (c.len() == 1 || c[1] >= 0x80);
        let cm = if zero { None } else { Some(scan_double(c).ok_or(BimStop::BadCm(n + 1))?) };
        lines.push(BimLine { chrom: t[0].to_vec(), cm, negative_bp: bp[0] == b'-' && bp.iter().any(|d| (b'1'..=b'9').contains(d)) });
    }
    Ok(lines)
}

/// The variants as PLINK numbers them for its windows: every line of the `.bim` file has a
/// number, also the lines PLINK does not load (a negative position), and the window
/// functions walk bit sets of 64 of these numbers at a time.
struct USpace {
    pos: Vec<u32>,
    cms: Option<Vec<f64>>,
    /// one bit per number, set for a variant that is not in the run; a spare word at the end
    excl: Vec<u64>,
    /// the number of each kept variant
    kept_u: Vec<u32>,
    /// for each kept variant, the first and the last kept variant of its chromosome
    /// (positions in the list of kept variants)
    chrom_range: Vec<(u32, u32)>,
}
impl USpace {
    fn finish(panel: &Panel, kept: &[usize], pos: Vec<u32>, cms: Option<Vec<f64>>, kept_u: Vec<u32>) -> USpace {
        let n = pos.len();
        let mut excl = vec![!0u64; n / 64 + 2];
        // PLINK's bit sets are zero beyond the last variant
        for u in n..excl.len() * 64 { excl[u / 64] &= !(1u64 << (u % 64)); }
        for &u in &kept_u { excl[u as usize / 64] &= !(1u64 << (u % 64)); }
        let mut chrom_range = vec![(0u32, 0u32); kept.len()];
        let mut a = 0;
        while a < kept.len() {
            let mut b = a;
            while b + 1 < kept.len() && panel.chrom(kept[b + 1]) == panel.chrom(kept[a]) { b += 1; }
            for r in &mut chrom_range[a..=b] { *r = (a as u32, b as u32); }
            a = b + 1;
        }
        USpace { pos, cms, excl, kept_u, chrom_range }
    }
    /// Without centimorgans the windows depend on the order of the variants and their
    /// positions only, and the variants PLINK loads can be numbered alone.
    fn from_panel(panel: &Panel, kept: &[usize]) -> USpace {
        USpace::finish(panel, kept, panel.positions().to_vec(), None, kept.iter().map(|&i| i as u32).collect())
    }
    /// With centimorgans: PLINK's own numbering, with the values it stores for the lines it
    /// does not load. Returns also whether PLINK finds the centimorgans out of order.
    fn from_bim(panel: &Panel, kept: &[usize], lines: &[BimLine]) -> Result<(USpace, bool), Stop> {
        let mismatch = || not_ported("--ld-window-cm on this .bim file");
        let mut pos = Vec::with_capacity(lines.len());
        let mut cms = Vec::with_capacity(lines.len());
        let mut u_of = Vec::with_capacity(panel.len());
        let (mut last_pos, mut last_cm) = (0u32, -f64::MAX);
        let mut unsorted_cm = false;
        let mut i = 0usize;
        // the chromosome of the line before: its code where PLINK loaded the line
        let mut prev: Option<(&[u8], Option<u8>)> = None;
        for line in lines {
            let code = if line.negative_bp { None } else { if i >= panel.len() { return Err(mismatch()); } Some(panel.chrom(i)) };
            let same = match (prev, code) {
                (None, _) => false,
                (Some((_, Some(a))), Some(b)) => a == b,
                // a line PLINK does not load: its chromosome is known where it is written
                // as on a neighbouring line
                (Some((tok, _)), _) => {
                    if tok != line.chrom.as_slice() { return Err(not_ported("--ld-window-cm with a variant of negative position where the chromosome changes")); }
                    true
                }
            };
            if !same { last_pos = 0; last_cm = -f64::MAX; }
            let mut cm = 0.0;
            if let Some(cur_cm) = line.cm {
                if cur_cm.is_nan() || cur_cm.is_infinite() { return Err(not_ported("--ld-window-cm with a centimorgan position that is not a finite number")); }
                if cur_cm < last_cm { unsorted_cm = true; } else { last_cm = cur_cm; }
                cm = cur_cm;
            }
            if line.negative_bp {
                pos.push(last_pos);
                cms.push(last_cm);
            } else {
                let p = panel.pos(i);
                if p >= last_pos { last_pos = p; }
                u_of.push(pos.len() as u32);
                pos.push(p);
                cms.push(cm);
                i += 1;
            }
            prev = Some((line.chrom.as_slice(), code.or(prev.and_then(|p| p.1))));
        }
        if i != panel.len() || lines.len() != panel.n_lines() { return Err(mismatch()); }
        let kept_u = kept.iter().map(|&k| u_of[k]).collect();
        Ok((USpace::finish(panel, kept, pos, Some(cms), kept_u), unsorted_cm))
    }
    fn is_set(&self, u: u32) -> Option<bool> { Some(self.excl.get(u as usize / 64)? >> (u % 64) & 1 == 1) }
    /// `next_unset_unsafe_ck`: the variant itself, or the next one in the run.
    fn next_unset(&self, mut u: u32) -> Option<u32> {
        loop {
            if !self.is_set(u)? { return if (u as usize) < self.pos.len() { Some(u) } else { None }; }
            u += 1;
        }
    }
    /// `prev_unset_unsafe`: the last variant of the run before this one.
    fn prev_unset(&self, mut u: u32) -> Option<u32> {
        loop {
            u = u.checked_sub(1)?;
            if !self.is_set(u)? { return Some(u); }
        }
    }
    /// `popcount_bit_idx`: the variants out of the run from `a` up to `b`.
    fn excluded(&self, a: u32, b: u32) -> Option<u32> {
        if b < a || b as usize > self.excl.len() * 64 { return None; }
        let mut n = 0;
        for u in a..b { n += self.is_set(u)? as u32; }
        Some(n)
    }
    fn p(&self, u: u32) -> Option<u32> { self.pos.get(u as usize).copied() }
    fn c(&self, u: u32) -> Option<f64> { self.cms.as_ref()?.get(u as usize).copied() }
    fn out_low(&self, u: u32, min_pos: u32, min_cm: f64) -> Option<bool> {
        Some(self.p(u)? < min_pos || (self.cms.is_some() && self.c(u)? < min_cm))
    }
    fn out_high(&self, u: u32, max_pos: u32, max_cm: f64) -> Option<bool> {
        Some(self.p(u)? > max_pos || (self.cms.is_some() && self.c(u)? > max_cm))
    }

    /// `uint32arr_greater_than` on the positions from `from` on.
    fn pos_greater_than(&self, from: u32, arr_length: u32, uii: u32) -> Option<u32> {
        let mut min_idx: i32 = 0;
        let mut max_idx: i32 = arr_length as i32 - 1;
        while min_idx < max_idx {
            let mid_idx = (min_idx as u32 + max_idx as u32) / 2;
            if uii > self.p(from + mid_idx)? { min_idx = mid_idx as i32 + 1; } else { max_idx = mid_idx as i32 - 1; }
        }
        Some(if uii > self.p(from + min_idx as u32)? { min_idx as u32 + 1 } else { min_idx as u32 })
    }
    /// `doublearr_greater_than` on the centimorgans from `from` on.
    fn cm_greater_than(&self, from: u32, arr_length: u32, dxx: f64) -> Option<u32> {
        let mut min_idx: i64 = 0;
        let mut max_idx: i64 = arr_length as i64 - 1;
        while min_idx < max_idx {
            let mid_idx = (min_idx + max_idx) / 2;
            if dxx > self.c(from + mid_idx as u32)? { min_idx = mid_idx + 1; } else { max_idx = mid_idx - 1; }
        }
        Some(if dxx > self.c(from + min_idx as u32)? { min_idx as u32 + 1 } else { min_idx as u32 })
    }

    /// `window_back`: the earliest variant within `count_max` variants, `bp_max` base pairs
    /// and `cm_max` centimorgans before `start`, not before `uidx_min`; and how many
    /// variants of the run lie from it up to `start`. None where the C code would read
    /// outside its arrays.
    fn window_back(&self, uidx_min: u32, uidx_start: u32, count_max: u32, bp_max: u32, cm_max: f64) -> Option<(u32, u32)> {
        if uidx_min == uidx_start { return Some((uidx_min, 0)); }
        let min_cm = if self.cms.is_some() { self.c(uidx_start)? - cm_max } else { 0.0 };
        let mut min_pos = 0u32;
        let mut word_idx = (uidx_start / 64) as usize;
        let mut uii = uidx_start % 64;
        let mut uidx_last = uidx_start;
        let mut remaining_count = count_max;
        let mut uwidx_cur = (word_idx * 64) as u32;
        if bp_max <= self.p(uidx_start)? { min_pos = self.p(uidx_start)? - bp_max; }
        let mut cur_word = 0u64;
        let mut zstart = uii == 0;
        if !zstart { cur_word = !*self.excl.get(word_idx)? & ((1u64 << uii) - 1); }
        #[derive(PartialEq)]
        enum At { Count, FindFirst, Min, Next }
        loop {
            if zstart {
                word_idx = word_idx.checked_sub(1)?;
                cur_word = !*self.excl.get(word_idx)?;
                uwidx_cur = uwidx_cur.checked_sub(64)?;
            }
            zstart = true;
            let mut at = At::Next;
            if uwidx_cur <= uidx_min {
                cur_word &= !((1u64 << (uidx_min % 64)) - 1);
                uwidx_cur = uidx_min;
                uii = cur_word.count_ones();
                at = if uii >= remaining_count { At::Count } else if self.out_low(uwidx_cur, min_pos, min_cm)? { At::FindFirst } else { At::Min };
            } else {
                uii = cur_word.count_ones();
                if uii >= remaining_count { at = At::Count; } else if self.out_low(uwidx_cur, min_pos, min_cm)? { at = At::FindFirst; }
            }
            if at == At::Count {
                uii -= remaining_count;
                while uii != 0 { cur_word &= cur_word - 1; uii -= 1; }
                if cur_word == 0 { return None; }
                uwidx_cur = (uwidx_cur & !63) + cur_word.trailing_zeros();
                if self.out_low(uwidx_cur, min_pos, min_cm)? { at = At::FindFirst; } else { return Some((uwidx_cur, count_max)); }
            }
            if at == At::FindFirst {
                let len = uidx_last.checked_sub(uwidx_cur)?;
                let mut ujj = self.pos_greater_than(uwidx_cur, len, min_pos)?;
                if self.cms.is_some() {
                    let ukk = self.cm_greater_than(uwidx_cur, len, min_cm)?;
                    if ujj < ukk { ujj = ukk; }
                }
                uwidx_cur += ujj;
                if uwidx_cur > uidx_min { uwidx_cur = self.next_unset(uwidx_cur)?; }
                at = At::Min;
            }
            if at == At::Min {
                let trail = uidx_start.checked_sub(uwidx_cur)?.checked_sub(self.excluded(uwidx_cur, uidx_start)?)?;
                return Some((uwidx_cur, trail));
            }
            remaining_count -= uii;
            uidx_last = uwidx_cur;
        }
    }

    /// `window_forward`: the last variant within `count_max` variants, `bp_max` base pairs
    /// and `cm_max` centimorgans after `start`, not after `uidx_last`; and how many
    /// variants of the run lie after `start` up to it.
    fn window_forward(&self, uidx_start: u32, uidx_last: u32, count_max: u32, bp_max: u32, cm_max: f64) -> Option<(u32, u32)> {
        if uidx_start == uidx_last { return Some((uidx_start, 0)); }
        let max_cm = if self.cms.is_some() { cm_max + self.c(uidx_start)? } else { 0.0 };
        let mut uwidx_prev = uidx_start;
        let max_pos = bp_max.wrapping_add(self.p(uidx_start)?);
        let mut word_idx = ((uidx_start + 1) / 64) as usize;
        let mut uii = (uidx_start + 1) % 64;
        let mut remaining_count = count_max;
        let mut uwidx_cur = (word_idx * 64) as u32;
        let mut cur_word = !(*self.excl.get(word_idx)? | ((1u64 << uii) - 1));
        let last_in = |s: &USpace| -> Option<bool> { Some(!s.out_high(uidx_last, max_pos, max_cm)?) };
        let ret = |s: &USpace, prev: u32| -> Option<(u32, u32)> {
            let lead = prev.checked_sub(uidx_start)?.checked_sub(s.excluded(uidx_start, prev)?)?;
            Some((prev, lead))
        };
        loop {
            uii = cur_word.count_ones();
            if uii >= remaining_count {
                if remaining_count == 0 { return None; }
                loop { remaining_count -= 1; if remaining_count == 0 { break; } cur_word &= cur_word - 1; }
                uwidx_cur += cur_word.trailing_zeros();
                if uwidx_cur <= uidx_last {
                    if self.out_high(uwidx_cur, max_pos, max_cm)? { break; }
                    return Some((uwidx_cur, count_max));
                }
                if last_in(self)? { return ret(self, uidx_last); }
                uwidx_cur = uidx_last;
                break;
            }
            uwidx_cur += 64;
            if uwidx_cur >= uidx_last {
                if last_in(self)? { return ret(self, uidx_last); }
                uwidx_cur = uidx_last;
                break;
            } else if self.out_high(uwidx_cur, max_pos, max_cm)? {
                break;
            }
            uwidx_prev = uwidx_cur;
            remaining_count -= uii;
            word_idx += 1;
            cur_word = !*self.excl.get(word_idx)?;
        }
        let len = uwidx_cur.checked_sub(uwidx_prev)?;
        let mut ujj = self.pos_greater_than(uwidx_prev, len, max_pos.wrapping_add(1))?;
        if self.cms.is_some() {
            let ukk = self.cm_greater_than(uwidx_prev, len, max_cm * (1.0 + SMALL_EPSILON))?;
            if ujj > ukk { ujj = ukk; }
        }
        uwidx_prev += ujj;
        // prev_unset_unsafe_ck(): one back, and further back to a variant of the run. Where
        // nothing was counted (a window of 0 centimorgans at a position of 0 or below),
        // PLINK lands before the variant it started from
        uwidx_prev = uwidx_prev.checked_sub(1)?;
        if self.is_set(uwidx_prev)? { uwidx_prev = self.prev_unset(uwidx_prev)?; }
        ret(self, uwidx_prev)
    }
}

/// For each variant a table has rows for (`idx1`, positions in the list of kept variants,
/// ascending), the stretch of kept variants it is paired with: the loop of
/// `ld_report_regular`, with its incremental update of the window from one variant to the
/// next. None where PLINK's own loop leaves what its arrays hold.
fn intervals(space: Option<&USpace>, m: usize, idx1: &[usize], subset: bool, rep: &Report) -> Option<Vec<(usize, usize)>> {
    let mut out = Vec::with_capacity(idx1.len());
    if rep.inter_chr {
        for &k in idx1 { out.push((if subset { 0 } else { k + 1 }, m)); }
        return Some(out);
    }
    let s = space?;
    let window_size_m1 = rep.window_size - 1;
    let window_bp = rep.window_bp;
    let window_cm = rep.window_cm.unwrap_or(-1.0);
    let has_cms = s.cms.is_some();
    let (mut back, mut fwd, mut fwd2) = (0u32, 0u32, 0u32);
    let (mut trail, mut lead) = (0u32, 0u32);
    let mut before: Option<usize> = None;
    for &k in idx1 {
        let u = s.kept_u[k];
        let (first, last) = s.chrom_range[k];
        let chrom_last = s.kept_u[last as usize];
        // from scratch at the first variant of a chromosome, and after a gap in the list
        let scratch = match before { None => true, Some(b) => b + 1 != k || s.chrom_range[b] != s.chrom_range[k] };
        if scratch {
            if subset { (back, trail) = s.window_back(s.kept_u[first as usize], u, window_size_m1, window_bp, window_cm)?; }
            (fwd, lead) = s.window_forward(u, chrom_last, window_size_m1, window_bp, window_cm)?;
            fwd2 = fwd;
            if fwd < chrom_last { fwd2 = s.next_unset(fwd2 + 1)?; }
        } else {
            if subset {
                if trail == window_size_m1 { back = s.next_unset(back + 1)?; } else { trail += 1; }
                let mut cur_marker_pos = s.p(u)?;
                if cur_marker_pos > window_bp {
                    cur_marker_pos -= window_bp;
                    while s.p(back)? < cur_marker_pos { trail = trail.checked_sub(1)?; back = s.next_unset(back + 1)?; }
                }
                if has_cms {
                    let cur_marker_cm = s.c(u)? - window_cm;
                    while s.c(back)? < cur_marker_cm { trail = trail.checked_sub(1)?; back = s.next_unset(back + 1)?; }
                }
            }
            if fwd < chrom_last {
                let cur_marker_pos = s.p(u)?.wrapping_add(window_bp);
                let cur_marker_cm = if has_cms { s.c(u)? + window_cm } else { 0.0 };
                while s.p(fwd2)? <= cur_marker_pos && (!has_cms || s.c(fwd2)? <= cur_marker_cm) {
                    fwd = fwd2;
                    lead += 1;
                    if fwd == chrom_last { break; }
                    fwd2 = s.next_unset(fwd2 + 1)?;
                    if lead > window_size_m1 { break; }
                }
            }
            lead = lead.checked_sub(1)?;
        }
        let start = if subset { k.checked_sub(trail as usize)? } else { k + 1 };
        let end = k + lead as usize + 1;
        if end > m || start > end { return None; }
        out.push((start, end));
        before = Some(k);
    }
    // PLINK loads the variants from the first start to the last end, and walks them
    // forward only
    if out.windows(2).any(|w| w[1].0 < w[0].0 || w[1].1 < w[0].1) { return None; }
    Some(out)
}

// ---- the tables ----

/// The variants of `--ld-snp`, `--ld-snps` and `--ld-snp-list` among the kept ones
/// (positions in `kept`, ascending).
fn subset_of(panel: &Panel, kept: &[usize], subset: &Subset) -> Result<Vec<usize>, Stop> {
    let empty = || stop(5, "Error: No valid variants specified by --ld-snp/--ld-snps/--ld-snp-list.");
    let mut chosen = vec![false; kept.len()];
    match subset {
        Subset::All => return Ok((0..kept.len()).collect()),
        Subset::Snp(name) => {
            let k = kept.iter().position(|&i| panel.id(i) == name.as_bytes()).ok_or_else(empty)?;
            return Ok(vec![k]);
        }
        Subset::List { .. } | Subset::Snps(_) => {}
    }
    // sort_item_ids(): the names must differ; the first double in the order of strcmp is named
    let mut at: HashMap<&[u8], usize> = HashMap::with_capacity(kept.len());
    let mut double: Option<&[u8]> = None;
    for (k, &i) in kept.iter().enumerate() {
        let id = panel.id(i);
        if at.insert(id, k).is_some() && double.is_none_or(|d| id < d) { double = Some(id); }
    }
    if let Some(d) = double { return Err(Stop::new(3, &format!("Error: Duplicate ID '{}'.\n", String::from_utf8_lossy(d)))); }
    match subset {
        Subset::List { name, file } => {
            let bytes = match file { Ok(b) => b, Err(is_dir) => return Err(unreadable(name, *is_dir)) };
            // scan_token_ct_len(): a token ends at a char that is not above the space
            let toks: Vec<&[u8]> = bytes.split(|&c| c <= b' ' || c >= 0x80).filter(|t| !t.is_empty()).collect();
            if toks.iter().any(|t| t.len() > 65536) { return Err(not_ported("a --ld-snp-list file with a name of more than 65536 characters")); }
            if toks.is_empty() { return Err(empty()); }
            for t in toks {
                if let Some(&k) = at.get(t) {
                    if chosen[k] { return Err(stop(3, "Error: Duplicate variant ID in --ld-snp-list file.")); }
                    chosen[k] = true;
                }
            }
        }
        Subset::Snps(names) => {
            let find = |n: &[u8]| at.get(n).copied().ok_or_else(|| stop(5, "Error: --ld-snps ID not found."));
            let mut j = 0;
            while j < names.len() {
                let k = find(&names[j].0)?;
                if names[j].1 && j + 1 < names.len() {
                    j += 1;
                    let k2 = find(&names[j].0)?;
                    if k2 < k { return Err(stop(5, "Error: Second element of --ld-snps range appears before first.")); }
                    for c in &mut chosen[k..=k2] { *c = true; }
                } else {
                    chosen[k] = true;
                }
                j += 1;
            }
        }
        _ => {}
    }
    let idx1: Vec<usize> = (0..kept.len()).filter(|&k| chosen[k]).collect();
    if idx1.is_empty() { return Err(empty()); }
    Ok(idx1)
}

/// `calc_plink_maxsnp` over the variants of the run: the width of the SNP columns.
fn maxsnp(panel: &Panel, kept: &[usize]) -> usize {
    let mut w = 4;
    for &i in kept {
        let slen = panel.id(i).len();
        if slen > w { w = slen + 2; }
    }
    w
}

fn table(panel: &Panel, kept: &[usize], keep_allele_order: bool, rep: &Report, space: Option<&USpace>, out_name: &str, run: Run, log: &mut Vec<String>) -> Result<Option<(&'static str, Vec<u8>)>, Stop> {
    let m = kept.len();
    let subset = !matches!(rep.subset, Subset::All);
    let idx1 = subset_of(panel, kept, &rep.subset)?;
    let name = if rep.r2 { "2" } else { "" };
    let (inter, phase, freqs) = (if rep.inter_chr { " inter-chr" } else { "" }, if rep.in_phase { " in-phase" } else { "" }, if rep.with_freqs { " with-freqs" } else { "" });
    let done = |log: &mut Vec<String>| {
        if rep.dx == Dx::No {
            log.extend(open_done(&format!("--r{name}{inter}{phase}{freqs} to {out_name}.ld ... ")));
        } else {
            let d = match rep.dx { Dx::D => "", Dx::Dprime => "prime", _ => "prime-signed" };
            log.push(format!("--r{name}{inter}{phase} d{d}{freqs}... done."));
            log.extend(wordwrap(&format!("Results written to {out_name}.ld .\n")));
        }
    };
    // with every variant in the rows and one variant in the run, PLINK has no second
    // variant to load and leaves without having opened its file
    if !subset && m == 1 { done(log); return Ok(None); }
    let iv = intervals(space, m, &idx1, subset, rep)
        .ok_or_else(|| not_ported("--r/--r2 with windows that PLINK's own loop does not define on this fileset (see NOTES)"))?;
    let w = maxsnp(panel, kept);
    let threshold = if rep.r2 { rep.window_r2 } else { rep.window_r2.sqrt() };
    let mut file: Vec<u8> = Vec::new();
    file.extend_from_slice(b" CHR_A         BP_A ");
    right(&mut file, b"SNP_A", w);
    if rep.with_freqs { file.extend_from_slice(b"      MAF_A"); }
    file.extend_from_slice(b"  CHR_B         BP_B ");
    right(&mut file, b"SNP_B", w);
    if rep.in_phase { file.extend_from_slice(b"      PHASE"); }
    if rep.with_freqs { file.extend_from_slice(b"      MAF_B"); }
    file.extend(std::iter::repeat(b' ').take(11));
    file.extend_from_slice(if rep.r2 { b"R2 " } else { b" R " });
    if rep.dx != Dx::No { file.extend_from_slice(if rep.dx == Dx::D { b"           D " } else { b"          DP " }); }
    file.push(b'\n');

    // the rows of a stretch of variants whose windows touch, with the variants they need
    let mut t0 = 0;
    while t0 < idx1.len() {
        let mut t1 = t0 + 1;
        let lo = iv[t0].0.min(idx1[t0]);
        let mut hi = iv[t0].1.max(idx1[t0] + 1);
        // (between chromosomes every variant is needed by every row: one stretch)
        while t1 < idx1.len() && (rep.inter_chr || (t1 - t0 < 2048 && iv[t1].0.min(idx1[t1]) <= hi)) {
            hi = hi.max(iv[t1].1).max(idx1[t1] + 1);
            t1 += 1;
        }
        let l = Loaded::load(panel, &kept[lo..hi], keep_allele_order, run)?;
        let chrom_text = |i: usize, out: &mut Vec<u8>| { right(out, panel.chrom(i).to_string().as_bytes(), 6); out.extend_from_slice(b"   "); };
        let alleles = |k: usize| -> [&[u8]; 2] { let i = kept[k]; if l.rev[k - lo] { [panel.allele2(i), panel.allele1(i)] } else { [panel.allele1(i), panel.allele2(i)] } };
        let maf = |k: usize, out: &mut Vec<u8>| { let mut t = Vec::new(); dtoa_g(1.0 - l.freq[k - lo], &mut t); right(out, &t, 10); out.push(b' '); };
        let rows = |t: usize| -> Vec<u8> {
            let k1 = idx1[t];
            let i1 = kept[k1];
            let mut out: Vec<u8> = Vec::new();
            let mut prefix: Vec<u8> = Vec::new();
            chrom_text(i1, &mut prefix);
            right(&mut prefix, panel.pos(i1).to_string().as_bytes(), 10);
            prefix.push(b' ');
            right(&mut prefix, panel.id(i1), w);
            prefix.push(b' ');
            if rep.with_freqs { maf(k1, &mut prefix); }
            if !rep.inter_chr { chrom_text(i1, &mut prefix); }
            let fixed = alleles(k1);
            for k2 in iv[t].0..iv[t].1 {
                let (mut dxx, second) = if rep.dx == Dx::No {
                    let (n, dp) = l.sums(k1 - lo, k2 - lo, run.plain);
                    (corr(n, &dp, rep.r2, true), 0.0)
                } else {
                    dprime_cell(&l.table(k1 - lo, k2 - lo, run.plain), rep)
                };
                // a NaN is never written
                if !(dxx.abs() >= threshold) { continue; }
                let i2 = kept[k2];
                out.extend_from_slice(&prefix);
                if rep.inter_chr { chrom_text(i2, &mut out); }
                right(&mut out, panel.pos(i2).to_string().as_bytes(), 10);
                out.push(b' ');
                right(&mut out, panel.id(i2), w);
                out.push(b' ');
                if rep.in_phase {
                    let coupling = (dxx > 0.0) as usize;
                    let other = alleles(k2);
                    let mut t = fixed[0].to_vec();
                    t.extend_from_slice(other[1 - coupling]);
                    t.push(b'/');
                    t.extend_from_slice(fixed[1]);
                    t.extend_from_slice(other[coupling]);
                    right(&mut out, &t, 10);
                    out.push(b' ');
                }
                if rep.with_freqs { maf(k2, &mut out); }
                if rep.r2 { dxx = dxx.abs(); }
                let mut t = Vec::new();
                dtoa_g(dxx, &mut t);
                right(&mut out, &t, 12);
                if rep.dx != Dx::No {
                    out.push(b' ');
                    t.clear();
                    dtoa_g(second, &mut t);
                    right(&mut out, &t, 12);
                }
                out.extend_from_slice(b" \n");
            }
            out
        };
        let mut b0 = t0;
        while b0 < t1 {
            let b1 = (b0 + 4096).min(t1);
            for r in crate::par::map(b1 - b0, run.threads, &|j| rows(b0 + j)) { file.extend_from_slice(&r); }
            b0 = b1;
        }
        t0 = t1;
    }
    done(log);
    Ok(Some(("ld", file)))
}

/// The two numbers of a pair with `d`, `dprime` or `dprime-signed`, as `ld_dprime_thread`
/// computes them from the estimated haplotype frequencies.
fn dprime_cell(counts: &[u32; 9], rep: &Report) -> (f64, f64) {
    let Some(f) = em_phase_hethet(counts) else { return (f64::NAN, f64::NAN) };
    let freq11_expected = f.freqx1 * f.freq1x;
    let mut dxx = f.freq11 - freq11_expected;
    if dxx.abs() < SMALL_EPSILON { return (0.0, 0.0); }
    let first = if rep.r2 { dxx.abs() * dxx / (freq11_expected * f.freq2x * f.freqx2) } else { dxx / (freq11_expected * f.freq2x * f.freqx2).sqrt() };
    let minv = |aa: f64, bb: f64| if aa > bb { bb } else { aa };
    if rep.dx != Dx::D {
        if dxx >= 0.0 {
            dxx /= minv(f.freqx1 * f.freq2x, f.freqx2 * f.freq1x);
        } else {
            if rep.dx == Dx::Dprime { dxx = -dxx; }
            dxx /= minv(freq11_expected, f.freqx2 * f.freq2x);
        }
    }
    (first, dxx)
}

/// A NaN as the processor PLINK was built for makes it: every NaN of a correlation comes
/// from an invalid operation on numbers (0 / 0 and the like), whose result on x86-64 has the
/// sign bit set. Other processors give another NaN, and the binary matrix holds its bytes.
fn nan_x86(v: f64) -> f64 { if v.is_nan() { f64::from_bits(0xFFF8_0000_0000_0000) } else { v } }
fn nan_x86_f(v: f32) -> f32 { if v.is_nan() { f32::from_bits(0xFFC0_0000) } else { v } }
