// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! PLINK 1.9's command line for `--ld`, `--r`, `--r2` and the `--ld-snp`, `--ld-snps`,
//! `--ld-snp-list` and `--ld-window` flags: the checks of plink.c (`main`) in its order,
//! with its messages. Follows plink.c (`enforce_param_ct_range`, `parse_next_range`,
//! `parse_name_ranges`) and plink_common.c (`scan_posint_cappedx`).
use fast_plink_ld::ldrep::{Cells, Dx, Job, Report, Shape, Subset};
use fast_plink_ld::numfmt::scan_doublex;
use fast_plink_ld::wrap::wordwrap;
use std::collections::HashMap;

use crate::MORE;

/// How the reading of the command line ends before a run.
pub enum Exit {
    /// PLINK stops with status 5; the lines of its log.
    Usage(Vec<String>),
    /// PLINK goes on, this program does not.
    Refuse(String),
}

const SMALL_EPSILON: f64 = 0.00000000000005684341886080801486968994140625;

const SQ: u32 = 1;
const SQ0: u32 = 2;
const TRI: u32 = 4;
const SHAPEMASK: u32 = 7;
const INTER_CHR: u32 = 8;
const GZ: u32 = 16;
const BIN: u32 = 32;
const BIN4: u32 = 64;
const SPACES: u32 = 128;
const INPHASE: u32 = 256;
const D: u32 = 512;
const DPRIME: u32 = 1024;
const DPRIME_SIGNED: u32 = 2048;
const DX: u32 = D | DPRIME | DPRIME_SIGNED;
const WITH_FREQS: u32 = 4096;
const YES_REALLY: u32 = 8192;
const R2: u32 = 16384;

/// What PLINK's `ld_info` and `epi_info` hold of these flags.
#[derive(Default)]
pub struct LdCli {
    modifier: u32,
    calc_ld: bool,
    snpstr: Option<String>,
    snp_list_file: bool,
    snps: Vec<(Vec<u8>, bool)>,
    window_size: Option<u32>,
    window_bp: Option<u32>,
    window_r2: Option<f64>,
    window_cm: Option<f64>,
    ld: Option<(String, String, bool)>,
}

fn more(line: &str) -> Exit { Exit::Usage(vec![line.to_string(), MORE.to_string()]) }
fn more_wrapped(message: &str) -> Exit { let mut l = wordwrap(message); l.push(MORE.to_string()); Exit::Usage(l) }
fn plain(line: &str) -> Exit { Exit::Usage(vec![line.to_string()]) }

/// `enforce_param_ct_range`
fn param_ct(flag: &str, n: usize, min_ct: usize, max_ct: usize) -> Result<(), Exit> {
    let s = if max_ct == 1 { "" } else { "s" };
    if n > max_ct {
        return Err(more(&if max_ct > min_ct { format!("Error: --{flag} accepts at most {max_ct} parameter{s}.") } else { format!("Error: --{flag} only accepts {max_ct} parameter{s}.") }));
    } else if n < min_ct {
        return Err(more(&if min_ct == 1 { format!("Error: Missing --{flag} parameter.") } else { format!("Error: --{flag} requires {}{min_ct} parameters.", if min_ct < max_ct { "at least " } else { "" }) }));
    }
    Ok(())
}

/// `parse_next_range` on the parameters joined as PLINK walks them: Ok(None) at the end,
/// Ok(Some((start, end))) for a name or a range, Err for a parameter that is not well formed.
struct Ranges<'a> { params: &'a [String], idx: usize, at: usize }
impl<'a> Ranges<'a> {
    fn byte(&self) -> u8 { self.params[self.idx].as_bytes().get(self.at).copied().unwrap_or(0) }
    #[allow(clippy::type_complexity)]
    fn next(&mut self) -> Result<Option<(&'a [u8], Option<&'a [u8]>)>, ()> {
        if self.idx >= self.params.len() { return Ok(None); }
        loop {
            let mut cc = self.byte();
            if cc == 0 {
                self.idx += 1;
                self.at = 0;
                if self.idx >= self.params.len() { return Ok(None); }
                cc = self.byte();
            }
            if cc == b'-' { return Err(()); }
            if cc != b',' { break; }
            self.at += 1;
        }
        let p: &'a [u8] = self.params[self.idx].as_bytes();
        let start = self.at;
        loop {
            self.at += 1;
            let cc = self.byte();
            if cc == 0 || cc == b',' { return Ok(Some((&p[start..self.at], None))); }
            if cc == b'-' { break; }
        }
        let rs = &p[start..self.at];
        self.at += 1;
        let cc = self.byte();
        if cc == 0 || cc == b',' || cc == b'-' { return Err(()); }
        let re_start = self.at;
        loop {
            self.at += 1;
            let cc = self.byte();
            if cc == b'-' { return Err(()); }
            if cc == 0 || cc == b',' { break; }
        }
        Ok(Some((rs, Some(&p[re_start..self.at]))))
    }
}

impl LdCli {
    /// Whether one of the three computations was asked for.
    pub fn wanted(&self) -> bool { self.calc_ld || self.ld.is_some() }
    /// The flags from `--ld` to `--ld-window-r2`, in PLINK's (alphabetical) order.
    pub fn stage_l(&mut self, map: &HashMap<String, Vec<String>>) -> Result<(), Exit> {
        if let Some(v) = map.get("ld") {
            param_ct("ld", v.len(), 2, 3)?;
            if v.len() == 3 && v[2] != "hwe-midp" { return Err(more_wrapped(&format!("Error: Invalid --ld parameter '{}'.\n", v[2]))); }
            self.ld = Some((v[0].clone(), v[1].clone(), v.len() == 3));
        }
        if let Some(v) = map.get("ld-snp") {
            param_ct("ld-snp", v.len(), 1, 1)?;
            self.snpstr = Some(v[0].clone());
        }
        if let Some(v) = map.get("ld-snp-list") {
            if self.snpstr.is_some() { return Err(more("Error: --ld-snp cannot be used with --ld-snp-list.")); }
            param_ct("ld-snp-list", v.len(), 1, 1)?;
            if v[0].len() > 4000 { return Err(Exit::Refuse("plink_fast: a --ld-snp-list file name of more than 4000 characters is not available here.".into())); }
            self.snpstr = Some(v[0].clone());
            self.snp_list_file = true;
        }
        if let Some(v) = map.get("ld-snps") {
            if self.snpstr.is_some() { return Err(more("Error: --ld-snps cannot be used with --ld-snp or --ld-snp-list.")); }
            param_ct("ld-snps", v.len(), 1, 0x7fffffff)?;
            self.snps = parse_name_ranges("ld-snps", v)?;
        }
        if let Some(v) = map.get("ld-window") {
            param_ct("ld-window", v.len(), 1, 1)?;
            // scan_posint_defcapx(), and a window of one variant is refused
            let bad = || more_wrapped(&format!("Error: Invalid --ld-window window size '{}'.\n", v[0]));
            let val = scan_doublex(v[0].as_bytes()).ok_or_else(bad)?;
            if val.is_nan() { return Err(Exit::Refuse("plink_fast: --ld-window nan is not available here (PLINK's own result is not defined).".into())); }
            if val < 1.0 || val > 2147483646.0 || val != (val as u32) as f64 || val as u32 == 1 { return Err(bad()); }
            self.window_size = Some(val as u32);
        }
        if let Some(v) = map.get("ld-window-cm") {
            param_ct("ld-window-cm", v.len(), 1, 1)?;
            let dxx = scan_doublex(v[0].as_bytes()).filter(|x| !(*x < 0.0)).ok_or_else(|| more_wrapped(&format!("Error: Invalid --ld-window-cm parameter '{}'.\n", v[0])))?;
            if !dxx.is_finite() { return Err(Exit::Refuse("plink_fast: --ld-window-cm takes a finite number here.".into())); }
            self.window_cm = Some(dxx * (1.0 + SMALL_EPSILON));
        }
        if let Some(v) = map.get("ld-window-kb") {
            param_ct("ld-window-kb", v.len(), 1, 1)?;
            let dxx = scan_doublex(v[0].as_bytes()).filter(|x| !(*x < 0.0)).ok_or_else(|| more_wrapped(&format!("Error: Invalid --ld-window-kb parameter '{}'.\n", v[0])))?;
            if dxx.is_nan() { return Err(Exit::Refuse("plink_fast: --ld-window-kb nan is not available here (PLINK's own result is not defined).".into())); }
            self.window_bp = Some(if dxx > 2147483.646 { 2147483646 } else { (dxx * 1000.0 * (1.0 + SMALL_EPSILON)) as i32 as u32 });
        }
        if let Some(v) = map.get("ld-window-r2") {
            param_ct("ld-window-r2", v.len(), 1, 1)?;
            let dxx = scan_doublex(v[0].as_bytes()).filter(|x| !(*x < 0.0) && !(*x > 1.0)).ok_or_else(|| more_wrapped(&format!("Error: Invalid --ld-window-r2 parameter '{}'.\n", v[0])))?;
            if dxx.is_nan() { return Err(Exit::Refuse("plink_fast: --ld-window-r2 nan is not available here.".into())); }
            self.window_r2 = Some(dxx);
        }
        Ok(())
    }

    /// `--r`, then `--r2`.
    pub fn stage_r(&mut self, map: &HashMap<String, Vec<String>>) -> Result<(), Exit> {
        for (flag, is_r2) in [("r", false), ("r2", true)] {
            let Some(v) = map.get(flag) else { continue };
            if self.calc_ld { return Err(plain("Error: --r and --r2 cannot be used together.")); }
            param_ct(flag, v.len(), 0, 6)?;
            if is_r2 { self.modifier |= R2; }
            let conflict = |m: u32| -> Exit {
                more(&format!("Error: --r/--r2 '{}' cannot be used with matrix output.", if m & INTER_CHR != 0 { "inter-chr" } else if m & INPHASE != 0 { "in-phase" } else if m & DX != 0 { "d'/'dprime'/'dprime-signed" } else { "with-freqs" }))
            };
            let table_only = INTER_CHR | INPHASE | DX | WITH_FREQS;
            let matrix_only = SHAPEMASK | BIN | BIN4 | SPACES;
            for p in v {
                let m = &mut self.modifier;
                match p.as_str() {
                    "square" | "square0" | "triangle" => {
                        if *m & SHAPEMASK != 0 { return Err(plain("Error: Multiple --r/--r2 shape modifiers.")); }
                        if *m & table_only != 0 { return Err(conflict(*m)); }
                        *m |= match p.as_str() { "square" => SQ, "square0" => SQ0, _ => TRI };
                    }
                    "inter-chr" => { *m |= INTER_CHR; if *m & matrix_only != 0 { return Err(conflict(*m)); } }
                    "gz" => {
                        if *m & (BIN | BIN4) != 0 { return Err(plain("Error: Conflicting --r/--r2 modifiers.")); }
                        *m |= GZ;
                    }
                    "bin" | "bin4" => {
                        let (this, other) = if p == "bin" { (BIN, BIN4) } else { (BIN4, BIN) };
                        if *m & table_only != 0 { return Err(conflict(*m)); }
                        if *m & (GZ | other) != 0 { return Err(plain("Error: Conflicting --r/--r2 modifiers.")); }
                        if *m & SPACES != 0 { return Err(plain("Error: --r/--r2 'bin[4]' and 'spaces' modifiers cannot be used together.")); }
                        *m |= this;
                    }
                    "single-prec" => return Err(plain("Error: --r/--r2 'single-prec' modifier has been retired.  Use 'bin4'.")),
                    "spaces" => {
                        if *m & table_only != 0 { return Err(conflict(*m)); }
                        if *m & (BIN | BIN4) != 0 { return Err(plain("Error: --r/--r2 'bin[4]' and 'spaces' modifiers cannot be used together.")); }
                        *m |= SPACES;
                    }
                    "in-phase" => { *m |= INPHASE; if *m & matrix_only != 0 { return Err(conflict(*m)); } }
                    "d" => {
                        *m |= D;
                        if *m & matrix_only != 0 { return Err(conflict(*m)); }
                        if *m & (DPRIME | DPRIME_SIGNED) != 0 { return Err(plain("Error: --r/--r2 'd' cannot be used with 'dprime'/'dprime-signed'.")); }
                    }
                    "dprime" => {
                        *m |= DPRIME;
                        if *m & matrix_only != 0 { return Err(conflict(*m)); }
                        if *m & (D | DPRIME_SIGNED) != 0 { return Err(plain("Error: --r/--r2 'dprime' cannot be used with 'd'/'dprime-signed'.")); }
                    }
                    "dprime-signed" => {
                        *m |= DPRIME_SIGNED;
                        if *m & matrix_only != 0 { return Err(conflict(*m)); }
                        if *m & (D | DPRIME) != 0 { return Err(plain("Error: --r/--r2 'dprime-signed' cannot be used with 'd'/'dprime'.")); }
                    }
                    "with-freqs" => { *m |= WITH_FREQS; if *m & matrix_only != 0 { return Err(conflict(*m)); } }
                    "yes-really" => *m |= YES_REALLY,
                    other => return Err(more_wrapped(&format!("Error: Invalid --r/--r2 parameter '{other}'.\n"))),
                }
            }
            if self.modifier & (BIN | BIN4) != 0 && self.modifier & SHAPEMASK == 0 { self.modifier |= SQ; }
            if self.modifier & SPACES != 0 && self.modifier & SHAPEMASK == 0 {
                return Err(more("Error: --r/--r2 'spaces' modifier must be used with a shape modifier."));
            }
            self.calc_ld = true;
        }
        Ok(())
    }

    /// The checks PLINK makes once every flag is read.
    pub fn post(&self) -> Result<(), Exit> {
        if !self.calc_ld || self.modifier & (SHAPEMASK | INTER_CHR) != 0 {
            let inter = self.modifier & INTER_CHR != 0;
            if (self.snpstr.is_some() || !self.snps.is_empty()) && !inter {
                return Err(Exit::Usage(if self.calc_ld {
                    vec!["Error: --ld-snp/--ld-snps/--ld-snp-list cannot be used with the --r/--r2 matrix".into(), "output modifiers.".into(), MORE.into()]
                } else {
                    vec!["Error: --ld-snp/--ld-snps/--ld-snp-list must be used with --r/--r2.".into(), MORE.into()]
                }));
            } else if self.window_size.is_some() {
                return Err(Exit::Usage(if self.calc_ld {
                    vec!["Error: --ld-window flag cannot be used with the --r/--r2 'inter-chr' or matrix".into(), "output modifiers.".into(), MORE.into()]
                } else {
                    vec!["Error: --ld-window flag must be used with --r/--r2.".into(), MORE.into()]
                }));
            } else if self.window_bp.is_some() {
                return Err(Exit::Usage(if self.calc_ld {
                    vec!["Error: --ld-window-kb flag cannot be used with the --r/--r2 'inter-chr' or".into(), "matrix output modifiers.".into(), MORE.into()]
                } else {
                    vec!["Error: --ld-window-kb flag must be used with --r/--r2.".into(), MORE.into()]
                }));
            } else if self.window_r2.is_some_and(|x| x != 0.2) && !inter {
                return Err(Exit::Usage(if self.calc_ld {
                    vec!["Error: --ld-window-r2 flag cannot be used with the --r/--r2 matrix output".into(), "modifiers.".into(), MORE.into()]
                } else {
                    vec!["Error: --ld-window-r2 flag must be used with --r/--r2.".into(), MORE.into()]
                }));
            }
        }
        Ok(())
    }

    /// The run, or what of it is not available here.
    pub fn job(&self, bfile: &str, extract: Option<&str>, keep_allele_order: bool) -> Result<Job, String> {
        let read = |name: &str| -> Result<Vec<u8>, bool> { std::fs::read(name).map_err(|_| std::path::Path::new(name).is_dir()) };
        let m = self.modifier;
        let report = if !self.calc_ld { None } else {
            if m & GZ != 0 { return Err("plink_fast: the 'gz' modifier of --r/--r2 is not available here (the bytes of PLINK's compressed file are not reproduced); leave it out and compress the file afterwards.".into()); }
            let matrix = if m & SHAPEMASK == 0 { None } else {
                let shape = if m & SQ != 0 { Shape::Square } else if m & SQ0 != 0 { Shape::Square0 } else { Shape::Triangle };
                Some((shape, if m & BIN != 0 { Cells::Bin } else if m & BIN4 != 0 { Cells::Bin4 } else if m & SPACES != 0 { Cells::Spaces } else { Cells::Tabs }))
            };
            let subset = match (&self.snpstr, self.snps.is_empty()) {
                (Some(name), _) if self.snp_list_file => Subset::List { name: name.clone(), file: read(name) },
                (Some(name), _) => Subset::Snp(name.clone()),
                (None, false) => Subset::Snps(self.snps.clone()),
                (None, true) => Subset::All,
            };
            Some(Report {
                r2: m & R2 != 0, matrix, inter_chr: m & INTER_CHR != 0, in_phase: m & INPHASE != 0, with_freqs: m & WITH_FREQS != 0,
                dx: if m & D != 0 { Dx::D } else if m & DPRIME != 0 { Dx::Dprime } else if m & DPRIME_SIGNED != 0 { Dx::DprimeSigned } else { Dx::No },
                yes_really: m & YES_REALLY != 0,
                window_size: self.window_size.unwrap_or(10), window_bp: self.window_bp.unwrap_or(1000000),
                window_r2: self.window_r2.unwrap_or(0.2), window_cm: self.window_cm, subset,
            })
        };
        Ok(Job { bfile: bfile.to_string(), extract: extract.map(|f| (f.to_string(), read(f))), keep_allele_order, ld: self.ld.clone(), report })
    }
}

/// `parse_name_ranges`: the names of `--ld-snps`, a name that starts a range marked.
fn parse_name_ranges(flag: &str, params: &[String]) -> Result<Vec<(Vec<u8>, bool)>, Exit> {
    let mut names: Vec<(Vec<u8>, bool)> = Vec::new();
    let mut r = Ranges { params, idx: 0, at: 0 };
    let mut found: Vec<(&[u8], Option<&[u8]>)> = Vec::new();
    loop {
        match r.next() {
            Err(()) => return Err(more_wrapped(&format!("Error: Invalid --{flag} parameter '{}'.\n", params[r.idx.min(params.len() - 1)]))),
            Ok(None) => break,
            Ok(Some(x)) => found.push(x),
        }
    }
    if found.is_empty() { return Err(more(&format!("Error: --{flag} requires at least one value."))); }
    let duplicate = |name: &[u8]| Exit::Usage(wordwrap(&format!("Error: Duplicate --{flag} parameter '{}'.\n", String::from_utf8_lossy(name))));
    for (start, end) in found {
        if names.iter().any(|n| n.0 == start) { return Err(duplicate(start)); }
        names.push((start.to_vec(), end.is_some()));
        if let Some(end) = end {
            // PLINK compares the end of a range with the names before it over the length
            // of the START of the range plus one
            let len = start.len() + 1;
            let padded = |n: &[u8]| -> Vec<u8> { let mut v = n.to_vec(); v.push(0); v };
            let e = padded(end);
            for n in &names {
                let other = padded(&n.0);
                if e.len() >= len && other.len() >= len {
                    if e[..len] == other[..len] { return Err(duplicate(end)); }
                } else if e.len() < len && other == e {
                    // the bytes behind the shorter name are whatever the memory held
                    return Err(Exit::Refuse(format!("plink_fast: --{flag} with the end of a range that is shorter than its start and repeats an earlier name is not available here (PLINK's own answer depends on what its memory holds).")));
                } else if e.len() >= len && other.len() < len && e[..other.len()] == other[..] {
                    // cannot happen: the end holds no zero byte within the length compared
                }
            }
            names.push((end.to_vec(), false));
        }
    }
    Ok(names)
}
