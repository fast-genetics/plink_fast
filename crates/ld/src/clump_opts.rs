// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! `plink --clump` of PLINK v1.90b7.2 with the options that `clump.rs` does not have:
//! several files in one clumping, `--clump-p2`, `--clump-field`, `--clump-snp-field`,
//! `--clump-index-first`, `--clump-replicate`, `--clump-allow-overlap`, `--clump-verbose`,
//! `--clump-best`, `--clump-annotate` and (with `plink_clump_opts_v2`) `--keep-allele-order`.
//! Follows `clump_reports` of plink_ld.c and the
//! reading of the `--clump...` flags in `main` of plink.c, step by step. `--clump-range` and
//! `--clump-range-border` are not ported (`parse_flags` refuses them).
//!
//! The routines of `clump.rs` are released and stay as they are; with one file and none of
//! these options, `plink_clump_opts` writes what `plink_clump` writes (the test
//! `one_file_without_options_is_plink_clump` of the program holds it to that).
//!
//! There is one path. The clumps are formed as PLINK forms them, one index variant after the
//! other on one thread; a `Run` that is not plain only reads the genotypes of the variants
//! that the files name on several threads (the same words in the same places).
//!
//! What PLINK does here that a reader of its manual may not expect (each is in the key):
//! * The files are read from the last to the first and every line is put at the head of the
//!   list of its variant, so the list of a variant holds the lines of file 1 first, the last
//!   line of a file before its earlier ones.
//! * The count NSIG is kept per variant, not per file.
//! * With `--clump-index-first` the p-value of an index variant is the one at the head of its
//!   list (the last line of file 1 that names it and was kept), not the smallest.
//! * The names of `--clump` are split at commas, and the list ends at the first empty name:
//!   `--clump a.txt, b.txt` reads `a.txt` only, while `main` has counted two files.
//! * In the verbose report, a variant with several lines of one file shows the p-value of
//!   the first of them in its list on each of these lines.
use crate::clump::{founders_line, load_log, not_ported, parse_params, pass_line, ClumpParams};
use crate::numfmt::{dtoa_g_wxp3, right, scan_double, scan_doublex};
use crate::panel::{tokens, Panel, Run, Stop};
use crate::phase::{clump_r2, SMALL_EPSILON};
use crate::wrap::wordwrap;
use std::collections::HashMap;

const MORE: &str = "For more information, try \"plink --help <flag name>\" or \"plink --help | more\".";

/// What PLINK holds after reading the `--clump...` flags (`Clump_info`).
#[derive(Clone, Debug)]
pub struct ClumpOptions {
    /// `--clump-p1`, `--clump-p2`, `--clump-r2`, `--clump-kb`.
    pub params: ClumpParams,
    /// `--clump-snp-field`: the names of the column of variant names, the first that a file
    /// has wins. Empty: `SNP`.
    pub snp_fields: Vec<Vec<u8>>,
    /// `--clump-field`: the same for the column of p-values. Empty: `P`.
    pub p_fields: Vec<Vec<u8>>,
    /// `--clump-annotate`: columns copied to the verbose report and to the `.best` file.
    pub annotate: Vec<Vec<u8>>,
    pub allow_overlap: bool,
    /// `--clump-index-first`, as `main` sets it: only when it has counted two files.
    pub index_first: bool,
    pub best: bool,
    pub verbose: bool,
    pub replicate: bool,
}
impl ClumpOptions {
    /// The options of a run with `--clump FILE` and these four parameters only.
    pub fn new(params: ClumpParams) -> ClumpOptions {
        ClumpOptions { params, snp_fields: Vec::new(), p_fields: Vec::new(), annotate: Vec::new(), allow_overlap: false, index_first: false, best: false, verbose: false, replicate: false }
    }
}

/// The parameters of `--clump` as `alloc_and_flatten_comma_delim` and the first loop of
/// `clump_reports` leave them: split at commas, runs of commas taken as one, and the list
/// ends before the first empty name (what follows a comma at the end of a parameter). A list
/// that starts with an empty name is one file without a name.
pub fn file_names(params: &[String]) -> Vec<String> {
    let mut flat: Vec<&str> = Vec::new();
    for p in params {
        let mut rest = p.as_str();
        loop {
            rest = rest.trim_start_matches(',');
            match rest.find(',') {
                Some(at) => { flat.push(&rest[..at]); rest = &rest[at + 1..]; }
                None => break,
            }
        }
        flat.push(rest);
    }
    let mut names: Vec<String> = Vec::new();
    for (k, f) in flat.iter().enumerate() {
        if f.is_empty() && k > 0 { break; }
        names.push(f.to_string());
        if f.is_empty() { break; }
    }
    names
}

/// A list given with commas or as several parameters (`--clump-annotate`).
fn comma_list(params: &[String]) -> Vec<Vec<u8>> {
    let mut out = Vec::new();
    for p in params { for part in p.split(',') { if !part.is_empty() { out.push(part.as_bytes().to_vec()); } } }
    out
}

/// The `--clump...` flags as `main` of plink.c reads them, in its order (the alphabetical
/// one), with its messages. `flags` maps the name of a flag, without the dashes, to its
/// parameters. Returns None when `--clump` is not given and no other flag of the family is;
/// else the options and the lines `main` logs on the way (a warning, a note). A stop has
/// PLINK's status 5 and its lines, or -1 and a line that starts with "plink_fast:" for what
/// is not ported.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn parse_flags(flags: &HashMap<String, Vec<String>>) -> Result<Option<(ClumpOptions, Vec<String>)>, Stop> {
    let mut notes: Vec<String> = Vec::new();
    match parse_flags_noting(flags, &mut notes) {
        Ok(Some(opts)) => Ok(Some((opts, notes))),
        Ok(None) => Ok(None),
        // a warning that main logged before it stopped stays in the log; what is refused here has one line
        Err(stop) if stop.status == 5 => { notes.extend(stop.log); Err(Stop { status: 5, log: notes }) }
        Err(stop) => Err(stop),
    }
}

#[allow(clippy::neg_cmp_op_on_partial_ord)]
fn parse_flags_noting(flags: &HashMap<String, Vec<String>>, notes: &mut Vec<String>) -> Result<Option<ClumpOptions>, Stop> {
    let get = |k: &str| flags.get(k);
    let stop = |lines: Vec<String>| Stop { status: 5, log: lines };
    let more = |line: String| stop(vec![line, MORE.to_string()]);
    let range = |k: &str, n: usize, max_one: bool| -> Result<(), Stop> {
        if max_one && n > 1 { return Err(more(format!("Error: --{k} only accepts 1 parameter."))); }
        if n == 0 { return Err(more(format!("Error: Missing --{k} parameter."))); }
        Ok(())
    };
    let zero = |k: &str, n: usize| -> Result<(), Stop> { if n > 0 { Err(more(format!("Error: --{k} doesn't accept parameters."))) } else { Ok(()) } };
    let with_clump = |k: &str| stop(vec![format!("Error: --{k} must be used with --clump.")]);
    // 0: no --clump; 1: one file; 2: several, as main counts them
    let mut fname_ct = 0;
    if let Some(v) = get("clump") {
        range("clump", v.len(), false)?;
        fname_ct = if v.len() > 1 || v[0].contains(',') { 2 } else { 1 };
    }
    let (mut kb, mut p1, mut r2) = ("250", "0.0001", "0.5");
    let mut opts = ClumpOptions::new(ClumpParams { p1: 1e-4, p2: 1e-2, r2: 0.5, bp_radius: 249999 });
    let mut p2: Option<f64> = None;
    let mut any = fname_ct != 0;
    if let Some(v) = get("clump-allow-overlap") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-allow-overlap")); }
        opts.allow_overlap = true;
        zero("clump-allow-overlap", v.len())?;
    }
    if let Some(v) = get("clump-annotate") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-annotate")); }
        range("clump-annotate", v.len(), false)?;
        opts.annotate = comma_list(v);
    }
    if let Some(v) = get("clump-best") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-best")); }
        opts.best = true;
        zero("clump-best", v.len())?;
    }
    if let Some(v) = get("clump-field") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-field")); }
        range("clump-field", v.len(), false)?;
        opts.p_fields = v.iter().map(|s| s.as_bytes().to_vec()).collect();
    }
    if let Some(v) = get("clump-index-first") {
        any = true;
        if fname_ct == 0 { return Err(more("Error: --clump-index-first must be used with --clump.".into())); }
        if fname_ct == 1 { notes.push("Warning: --clump-index-first has no effect when there is only one --clump file.".into()); }
        else { opts.index_first = true; }
        zero("clump-index-first", v.len())?;
    }
    if let Some(v) = get("clump-kb") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-kb")); }
        range("clump-kb", v.len(), true)?;
        parse_params(&v[0], "0.0001", "0.5")?;
        kb = &v[0];
    }
    if let Some(v) = get("clump-p1") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-p1")); }
        range("clump-p1", v.len(), true)?;
        parse_params("250", &v[0], "0.5")?;
        p1 = &v[0];
    }
    if let Some(v) = get("clump-p2") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-p2")); }
        range("clump-p2", v.len(), true)?;
        // as in parse_params: what PLINK's command line would not hand on as it is
        let b = v[0].as_bytes();
        if b.is_empty() || (b[0] == b'-' && b.len() > 1 && !(b[1].is_ascii_digit() || b[1] == b'.')) || b.iter().any(|&c| c <= 32) {
            return Err(not_ported(&format!("the PLINK command line with the parameter '{}'", v[0])));
        }
        let p1v = parse_params("250", p1, "0.5")?.p1;
        match scan_doublex(v[0].as_bytes()) {
            Some(x) if !(x < p1v) && !(x > 1.0) => p2 = Some(x),
            _ => return Err(Stop::new(5, &format!("Error: Invalid --clump-p2 parameter '{}'.\n", v[0]))),
        }
    }
    if let Some(v) = get("clump-r2") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-r2")); }
        range("clump-r2", v.len(), true)?;
        parse_params("250", "0.0001", &v[0])?;
        r2 = &v[0];
    }
    let mut refused: Option<&str> = None;
    if let Some(v) = get("clump-range") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-range")); }
        range("clump-range", v.len(), true)?;
        refused = Some("clump-range");
    }
    if let Some(v) = get("clump-range-border") {
        any = true;
        if !flags.contains_key("clump-range") { return Err(stop(vec!["Error: --clump-range-border must be used with --clump-range.".into()])); }
        range("clump-range-border", v.len(), true)?;
        match scan_doublex(v[0].as_bytes()) {
            Some(x) if !(x < 0.0) => {}
            _ => return Err(Stop::new(5, &format!("Error: Invalid --clump-range-border parameter '{}'.\n", v[0]))),
        }
    }
    if let Some(v) = get("clump-replicate") {
        any = true;
        if fname_ct < 2 { return Err(more("Error: --clump-replicate requires multiple --clump files.".into())); }
        if opts.best { notes.push("Note: --clump-replicate no longer has any effect when used with --clump-best.".into()); }
        else { opts.replicate = true; }
        zero("clump-replicate", v.len())?;
    }
    if let Some(v) = get("clump-snp-field") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-snp-field")); }
        range("clump-snp-field", v.len(), false)?;
        opts.snp_fields = v.iter().map(|s| s.as_bytes().to_vec()).collect();
    }
    if let Some(v) = get("clump-verbose") {
        any = true;
        if fname_ct == 0 { return Err(with_clump("clump-verbose")); }
        opts.verbose = true;
        zero("clump-verbose", v.len())?;
    }
    if !any { return Ok(None); }
    if let Some(k) = refused {
        return Err(Stop { status: -1, log: vec![format!("plink_fast: the option --{k} is not available here (the report of the ranges that a clump overlaps is not ported).")] });
    }
    opts.params = parse_params(kb, p1, r2)?;
    if let Some(x) = p2 { opts.params.p2 = x; }
    Ok(Some(opts))
}

/// One file of `--clump`: its name as given, and its bytes or how opening or reading it
/// failed (PLINK's status: 2 when it cannot be opened, 7 when it cannot be read).
pub struct ClumpFile<'a> {
    pub name: &'a str,
    pub bytes: Result<&'a [u8], i32>,
}

/// What a run of `plink --clump` leaves behind.
#[derive(Clone, Debug, PartialEq)]
pub struct ClumpOutput {
    /// PLINK's exit status; -1 for a case that is refused (the log then holds one line
    /// starting with "plink_fast: not ported").
    pub status: i32,
    /// The lines of PLINK's log that this port produces (see `ClumpResult::log`).
    pub log: Vec<String>,
    /// The bytes of the `.clumped` file, when PLINK writes one.
    pub clumped: Option<Vec<u8>>,
    /// The bytes of the `.clumped.best` file (`--clump-best`).
    pub best: Option<Vec<u8>>,
    /// The index variants of the clumps written, in the order of the file.
    pub kept: Vec<String>,
}
impl ClumpOutput {
    fn stop(mut log: Vec<String>, stop: Stop) -> ClumpOutput {
        log.extend(stop.log);
        ClumpOutput { status: stop.status, log, clumped: None, best: None, kept: Vec::new() }
    }
}

/// The whole run: `plink --bfile <panel> --clump <files> <options> --out <out_name>`.
/// `notes` are the lines `parse_flags` returned; they stand first in the log, as in PLINK's.
pub fn plink_clump_opts(panel: Result<&Panel, &Stop>, files: &[ClumpFile], out_name: &str, opts: &ClumpOptions, notes: &[String], run: Run) -> ClumpOutput {
    plink_clump_opts_v2(panel, files, out_name, opts, notes, false, run)
}

/// [`plink_clump_opts`] with PLINK's `--keep-allele-order` when `keep_allele_order` is true.
/// The order of the alleles in the .bim then applies to the genotype counts as well as
/// the report. It can change which side of the r2 threshold a pair falls on.
pub fn plink_clump_opts_v2(panel: Result<&Panel, &Stop>, files: &[ClumpFile], out_name: &str, opts: &ClumpOptions, notes: &[String], keep_allele_order: bool, run: Run) -> ClumpOutput {
    let panel = match panel { Ok(p) => p, Err(stop) => return ClumpOutput::stop(notes.to_vec(), stop.clone()) };
    let mut log = notes.to_vec();
    log.extend(load_log(panel));
    if let Some(stop) = panel.bed_stop() { return ClumpOutput::stop(log, stop.clone()); }
    if let Some(what) = panel.not_ported() { return ClumpOutput::stop(Vec::new(), not_ported(what)); }
    log.extend(founders_line(panel));
    log.extend(pass_line(panel.len(), panel));
    if panel.unsorted_bp() {
        return ClumpOutput::stop(log, Stop::new(5, "Error: --clump requires a sorted .bim.  Retry this command after using\n--make-bed to sort your data.\n"));
    }
    clump_reports_opts_by(panel, files, out_name, opts, log, keep_allele_order, run)
}

/// A line of a file that was kept (`Clump_entry`).
struct Entry {
    pval: f64,
    fidx: u32,
    annot: Vec<u8>,
}

/// A variant of the panel that the files name.
struct Touched {
    marker: usize,
    /// Its lines that were kept, in the order of PLINK's list.
    entries: Vec<Entry>,
    /// The number of its lines with p of at least 0.05 that were not kept.
    nsig: u32,
    index: bool,
    clumped: bool,
    /// Whether PLINK has exchanged its alleles (the first one is the rarer).
    reversed: bool,
}

/// A member of the clump at hand with p below p2 (`Cur_clump_info`).
struct Member {
    r2: f64,
    k: usize,
    fidx: u32,
}

fn update_clump_histo(pval: f64, histo: &mut [u64; 5]) {
    if pval < 0.001 {
        if pval < 0.0001 { histo[4] += 1; } else { histo[3] += 1; }
    } else if pval < 0.01 {
        histo[2] += 1;
    } else if pval < 0.05 {
        histo[1] += 1;
    } else {
        histo[0] += 1;
    }
}

/// `uint32arr_greater_than`: the number of elements of the nondecreasing `arr` below `uii`.
fn greater_than(arr: &[u32], uii: u32) -> usize {
    let mut min_idx: i32 = 0;
    let mut max_idx: i32 = arr.len() as i32 - 1;
    while min_idx < max_idx {
        let mid_idx = ((min_idx as u32 + max_idx as u32) / 2) as i32;
        if uii > arr[mid_idx as usize] { min_idx = mid_idx + 1; } else { max_idx = mid_idx - 1; }
    }
    if uii > arr[min_idx as usize] { (min_idx + 1) as usize } else { min_idx as usize }
}

/// The loops with which `clump_reports` pads a column of text: it walks `strs` one after the
/// other, a character at a time from the second one of each, counts `start` down by one for
/// every character that is not the end of a string, and when it reaches the end of the last
/// string with the count above 0, that many spaces are written. (An empty string is read one
/// past its end by PLINK; the byte found there was 0 in every run of the key.)
fn pad_chain(start: u32, strs: &[&[u8]]) -> usize {
    let mut uii = start;
    let mut idx = 0;
    let mut p = 0;
    while uii != 0 {
        p += 1;
        if p >= strs[idx].len() {
            if idx + 1 == strs.len() { return uii as usize; }
            idx += 1;
            p = 0;
        } else {
            uii -= 1;
        }
    }
    0
}

fn spaces(out: &mut Vec<u8>, n: usize) { out.extend(std::iter::repeat_n(b' ', n)); }

fn and_count(a: &[u64], b: &[u64]) -> u32 { a.iter().zip(b).map(|(x, y)| (x & y).count_ones()).sum() }

/// `clump_reports()` without `--clump-range` or `--keep-allele-order`.
pub fn clump_reports_opts(panel: &Panel, files: &[ClumpFile], out_name: &str, opts: &ClumpOptions, log: Vec<String>, run: Run) -> ClumpOutput {
    clump_reports_opts_by(panel, files, out_name, opts, log, false, run)
}

fn clump_reports_opts_by(panel: &Panel, files: &[ClumpFile], out_name: &str, opts: &ClumpOptions, mut log: Vec<String>, keep_allele_order: bool, run: Run) -> ClumpOutput {
    let ClumpParams { p1: p1_thresh, p2: p2_thresh, r2: r2_thresh, bp_radius } = opts.params;
    let done = |log: Vec<String>| ClumpOutput { status: 0, log, clumped: None, best: None, kept: Vec::new() };
    let annot_ct = opts.annotate.len();
    if annot_ct != 0 && !opts.verbose && !opts.best {
        return ClumpOutput::stop(log, Stop::new(5, "Error: --clump-annotate must be used with --clump-verbose or --clump-best.\n"));
    }
    if panel.founder_ct() == 0 {
        log.extend(wordwrap("Warning: Skipping --clump since there are no founders.  (--make-founders may\ncome in handy here.)\n"));
        return done(log);
    }
    let mut load_pthresh = 0.05;
    if opts.best {
        load_pthresh = 1.0;
    } else {
        if p2_thresh > load_pthresh { load_pthresh = p2_thresh; }
        if p1_thresh >= load_pthresh { load_pthresh = p1_thresh * (1.0 + SMALL_EPSILON); }
    }
    // 2. the table of names: they must be unique
    if let Some(d) = panel.first_duplicate() {
        return ClumpOutput::stop(log, Stop::new(3, &format!("Error: Duplicate ID '{}'.\n", String::from_utf8_lossy(panel.id(d)))));
    }
    // the names of the columns: (name, kind, place in its list); kind 0 is the variant name,
    // 1 the p-value, 2 an annotation
    let snp_default = [b"SNP".to_vec()];
    let p_default = [b"P".to_vec()];
    let snp_fields: &[Vec<u8>] = if opts.snp_fields.is_empty() { &snp_default } else { &opts.snp_fields };
    let p_fields: &[Vec<u8>] = if opts.p_fields.is_empty() { &p_default } else { &opts.p_fields };
    let mut dict: HashMap<&[u8], (u8, usize)> = HashMap::new();
    let mut twice = false;
    for (kind, list) in [(0u8, snp_fields), (1, p_fields), (2, &opts.annotate[..])] {
        for (k, name) in list.iter().enumerate() { twice |= dict.insert(name.as_slice(), (kind, k)).is_some(); }
    }
    if twice {
        return ClumpOutput::stop(log, Stop::new(5, "Error: Duplicate --clump-snp-field/--clump-field/--clump-annotate field name.\n"));
    }
    let file_ct = files.len();
    if opts.best {
        if file_ct == 2 {
            if !opts.index_first {
                return ClumpOutput::stop(log, Stop::new(5, "Error: --clump-best can no longer be used with two --clump files unless\n--clump-index-first is also specified.  (Contact the developers if this is\nproblematic.)\n"));
            }
        } else if file_ct > 2 {
            return ClumpOutput::stop(log, Stop::new(5, "Error: --clump-best can no longer be used with more than two --clump files.\n(Contact the developers if this is problematic.)\n"));
        }
    }
    // only draw proxies from this file
    let best_fidx_match: u32 = if opts.best { file_ct as u32 } else { 0xffffffff };

    // 3. the files, from the last to the first; a line goes to the head of its variant's list
    let mut touched: Vec<Touched> = Vec::new();
    let mut where_is: HashMap<usize, usize> = HashMap::new();
    // the top variants that the panel does not have: PLINK puts each at the head of a list
    let mut not_found: Vec<(Vec<u8>, f64)> = Vec::new();
    let mut index_eligible = !(opts.index_first && file_ct > 1);
    for file_idx in (1..=file_ct).rev() {
        let file = &files[file_idx - 1];
        let in_name = file.name;
        if file_idx == 1 && opts.index_first { index_eligible = true; }
        let input = match file.bytes {
            Ok(b) => b,
            Err(7) => { log.push("Error: File read failure.".into()); return ClumpOutput { status: 7, log, clumped: None, best: None, kept: Vec::new() }; }
            Err(_) => return ClumpOutput::stop(log, Stop::new(2, &format!("Error: Failed to open {in_name}.\n"))),
        };
        let mut lines = input.split(|&c| c == b'\n');
        if input.last() == Some(&b'\n') || input.is_empty() { lines.next_back(); }
        let mut line_idx = 0usize;
        // the header line is the first line that is not blank
        let header = loop {
            line_idx += 1;
            match lines.next() {
                None => return ClumpOutput::stop(log, Stop::new(3, &format!("Error: Empty {in_name}.\n"))),
                Some(line) => { let t = tokens(line); if !t.is_empty() { break t; } }
            }
        };
        // the place of the name of highest precedence seen so far, and its column
        let (mut snp_col, mut p_col): (Option<(usize, usize)>, Option<(usize, usize)>) = (None, None);
        let mut annot_col: Vec<Option<usize>> = vec![None; annot_ct];
        for (col, t) in header.iter().enumerate() {
            let Some(&(kind, place)) = dict.get(t) else { continue };
            let duplicate = || Stop::new(3, &format!("Error: Duplicate column header '{}' in {in_name}.\n", String::from_utf8_lossy(t)));
            if kind == 2 {
                if annot_col[place].is_some() { return ClumpOutput::stop(log, duplicate()); }
                annot_col[place] = Some(col);
            } else {
                let slot = if kind == 0 { &mut snp_col } else { &mut p_col };
                match *slot {
                    Some((seen, _)) if place == seen => return ClumpOutput::stop(log, duplicate()),
                    Some((seen, _)) if place > seen => {}
                    _ => *slot = Some((place, col)),
                }
            }
        }
        let Some((_, snp_col)) = snp_col else { return ClumpOutput::stop(log, Stop::new(3, &format!("Error: No variant ID field found in {in_name}.\n"))) };
        let Some((_, p_col)) = p_col else { return ClumpOutput::stop(log, Stop::new(3, &format!("Error: No p-value field found in {in_name}.\n"))) };
        let last_col = annot_col.iter().flatten().copied().fold(snp_col.max(p_col), usize::max);

        for line in lines {
            line_idx += 1;
            let t = tokens(line);
            if t.is_empty() { continue; }
            // a line without one of the fields is skipped, as PLINK 1.07 skipped it
            if t.len() <= last_col { continue; }
            let Some(pval) = scan_double(t[p_col]) else { continue };
            if pval < 0.0 {
                return ClumpOutput::stop(log, Stop::new(3, &format!("Error: Negative p-value on line {line_idx} of {in_name}.\n")));
            }
            let Some(marker) = panel.find(t[snp_col]) else {
                if pval <= p1_thresh && index_eligible { not_found.push((t[snp_col].to_vec(), pval)); }
                continue;
            };
            if pval > load_pthresh && pval >= 0.05 && pval > 1.0 {
                return ClumpOutput::stop(log, Stop::new(3, &format!("Error: p-value > 1 on line {line_idx} of {in_name}.\n")));
            }
            let k = *where_is.entry(marker).or_insert_with(|| {
                touched.push(Touched { marker, entries: Vec::new(), nsig: 0, index: false, clumped: false, reversed: false });
                touched.len() - 1
            });
            if pval > load_pthresh {
                if pval >= 0.05 { touched[k].nsig += 1; }
                continue;
            }
            let mut annot: Vec<u8> = Vec::new();
            for (n, col) in annot_col.iter().enumerate() {
                if n != 0 { annot.extend_from_slice(b", "); }
                if let Some(col) = col { annot.extend_from_slice(t[*col]); }
            }
            // pushed at the end here; the lists are turned round after the last file
            touched[k].entries.push(Entry { pval, fidx: file_idx as u32, annot });
            if pval <= p1_thresh && index_eligible { touched[k].index = true; }
        }
    }
    drop(where_is);
    // PLINK walks the variants of a window in the order of the panel. A variant that the files
    // name only with p between the loading threshold and 0.05 has neither an entry nor a
    // count, and PLINK passes over it.
    touched.retain(|t| !t.entries.is_empty() || t.nsig != 0);
    touched.sort_by_key(|t| t.marker);
    for t in touched.iter_mut() { t.entries.reverse(); }

    // 4. the index candidates by increasing p; equal p-values by position in the panel
    let mut order: Vec<(f64, usize)> = Vec::new();
    for (k, t) in touched.iter().enumerate() {
        if !t.index { continue; }
        let mut pval = t.entries[0].pval;
        if !opts.index_first {
            for e in &t.entries[1..] { if e.pval < pval { pval = e.pval; } }
        }
        if pval.is_nan() {
            return ClumpOutput::stop(Vec::new(), not_ported("a variant named on several lines of the --clump file, the last of them with a p-value that is not a number (PLINK reads past the end of its list there)"));
        }
        order.push((pval, k));
    }
    let index_ct = order.len();
    if index_ct == 0 {
        log.push("Warning: No significant --clump results.  Skipping.".into());
        return done(log);
    }
    order.sort_by(|a, b| {
        let cc = a.0 - b.0;
        if cc > 0.0 { std::cmp::Ordering::Greater } else if cc < 0.0 { std::cmp::Ordering::Less } else { touched[a.1].marker.cmp(&touched[b.1].marker) }
    });

    // the genotypes of every variant named (PLINK reads them from the file when a window needs
    // them), with the alleles exchanged where PLINK has exchanged them
    let words = panel.words();
    let per = 3 * words;
    let mut geno: Vec<u64> = vec![0; touched.len() * per];
    let read_failure = |mut log: Vec<String>| { log.push("Error: File read failure.".into()); ClumpOutput { status: 7, log, clumped: None, best: None, kept: Vec::new() } };
    if run.plain {
        let mut raw = vec![0u8; panel.bytes_per_variant()];
        for (k, t) in touched.iter().enumerate() {
            if panel.read_raw(t.marker, &mut raw).is_err() { return read_failure(log); }
            let g = panel.decode(&raw);
            let base = k * per;
            geno[base..base + words].copy_from_slice(&g.hom1);
            geno[base + words..base + 2 * words].copy_from_slice(&g.het);
            geno[base + 2 * words..base + 3 * words].copy_from_slice(&g.hom2);
        }
    } else {
        let markers: Vec<u32> = touched.iter().map(|t| t.marker as u32).collect();
        if panel.load_genos(&markers, false, &mut geno, run.threads).is_err() { return read_failure(log); }
    }
    if !keep_allele_order {
        for (k, t) in touched.iter_mut().enumerate() {
            // marker_reverse() of the panel: the frequency of the second allele among the founders
            let g = &mut geno[k * per..(k + 1) * per];
            let count = |s: &[u64]| s.iter().map(|w| w.count_ones()).sum::<u32>();
            let (ll, lh, hh) = (count(&g[..words]), count(&g[words..2 * words]), count(&g[2 * words..]));
            let uii = 2 * (ll + lh + hh);
            let freq = if uii == 0 { 0.5 } else { (2 * hh + lh) as f64 / uii as f64 };
            if freq < 0.5 {
                t.reversed = true;
                let (a, b) = g.split_at_mut(2 * words);
                a[..words].swap_with_slice(&mut b[..words]);
            }
        }
    }
    let class = |k: usize, c: usize| &geno[(k * 3 + c) * words..(k * 3 + c + 1) * words];
    // counts[3 i + j]: genotype i of the index variant with genotype j of the other one
    let table = |ivar: usize, k: usize| -> [u32; 9] {
        let mut counts = [0u32; 9];
        for i in 0..3 { for j in 0..3 { counts[3 * i + j] = and_count(class(ivar, i), class(k, j)); } }
        counts
    };
    // the alleles of a variant as PLINK holds them after it has exchanged them
    let allele = |t: &Touched, j: usize| -> &[u8] { if (j == 0) != t.reversed { panel.allele1(t.marker) } else { panel.allele2(t.marker) } };

    // 5. the clumps
    let maxsnp = panel.plink_maxsnp();
    let mut out: Vec<u8> = Vec::new();
    let mut header1: Vec<u8> = Vec::new();
    if opts.verbose { header1.push(b'\n'); }
    header1.extend_from_slice(b" CHR    F ");
    right(&mut header1, b"SNP", maxsnp);
    // PLINK keeps the misaligned header of the report that is not verbose
    header1.extend_from_slice(if opts.verbose { b"         BP          " } else { b"         BP        " });
    header1.extend_from_slice(b"P    TOTAL   NSIG    S05    S01   S001  S0001");
    let mut header2: Vec<u8> = Vec::new();
    if !opts.verbose {
        header1.extend_from_slice(b"    SP2\n");
        out.extend_from_slice(&header1);
    } else {
        header1.push(b'\n');
        header2.push(b'\n');
        spaces(&mut header2, 19 + maxsnp);
        header2.extend_from_slice(b"KB      RSQ  ALLELES    F            P ");
        if annot_ct != 0 { header2.extend_from_slice(b"       ANNOT"); }
        header2.extend_from_slice(b"\n  (INDEX) ");
    }
    let mut best_out: Option<Vec<u8>> = None;
    if opts.best {
        let mut b: Vec<u8> = Vec::new();
        right(&mut b, b"INDEX", maxsnp);
        b.push(b' ');
        right(&mut b, b"PSNP", maxsnp);
        b.extend_from_slice(b"    RSQ       KB        P  ALLELES        F\n");
        best_out = Some(b);
    }
    let pos = panel.positions();
    let mut final_clump_ct = 0u32;
    let mut kept: Vec<String> = Vec::new();
    let mut members: Vec<Member> = Vec::new();
    for &(pval, ivar) in &order {
        if !opts.best && touched[ivar].clumped { continue; }
        let ivar_marker = touched[ivar].marker;
        let cur_bp = pos[ivar_marker];
        let block = panel.block(ivar_marker);
        let clump_first = if cur_bp < bp_radius { block.start }
            else { block.start + greater_than(&pos[block.start..=ivar_marker], cur_bp - bp_radius) };
        // one less than the first variant beyond the window: the last one inside it
        let clump_last = ivar_marker + greater_than(&pos[ivar_marker..block.end], cur_bp.wrapping_add(bp_radius).wrapping_add(1)) - 1;
        let k_first = touched.partition_point(|t| t.marker < clump_first);
        let k_end = touched.partition_point(|t| t.marker <= clump_last);
        let mut histo = [0u64; 5];
        members.clear();
        let mut max_r2 = -1.0f64;
        // the best proxy so far: (variant, place in its list)
        let mut best_entry: Option<(usize, usize)> = None;
        let absorb = |k: usize, touched: &mut Vec<Touched>, histo: &mut [u64; 5], members: &mut Vec<Member>, max_r2: &mut f64, best_entry: &mut Option<(usize, usize)>| {
            if !opts.allow_overlap && touched[k].clumped { return; }
            let Some(cur_r2) = clump_r2(&table(ivar, k)) else { return };
            if cur_r2.abs() > r2_thresh {
                for (e, entry) in touched[k].entries.iter().enumerate() {
                    let dxx = entry.pval;
                    update_clump_histo(dxx, histo);
                    if dxx < p2_thresh {
                        members.push(Member { r2: cur_r2, k, fidx: entry.fidx });
                        if entry.fidx == best_fidx_match && cur_r2.abs() > *max_r2 {
                            // the signed value is kept and compared with the next absolute one
                            *max_r2 = cur_r2;
                            *best_entry = Some((k, e));
                        }
                    }
                }
                histo[0] += touched[k].nsig as u64;
                touched[k].clumped = true;
            }
        };
        // the variants before the index variant
        for k in k_first..ivar { absorb(k, &mut touched, &mut histo, &mut members, &mut max_r2, &mut best_entry); }
        // the other lines of the index variant itself
        let n_entries = touched[ivar].entries.len();
        let mut uii = false;
        let mut e = 0;
        if touched[ivar].entries[e].pval != pval {
            uii = true;
            loop {
                let (dxx, fidx) = (touched[ivar].entries[e].pval, touched[ivar].entries[e].fidx);
                update_clump_histo(dxx, &mut histo);
                if dxx < p2_thresh { members.push(Member { r2: 1.0, k: ivar, fidx }); }
                e += 1;
                if touched[ivar].entries[e].pval == pval { break; }
            }
        }
        let index_e = e;
        let index_fidx = touched[ivar].entries[e].fidx;
        if (!opts.best || opts.allow_overlap || !touched[ivar].clumped) && e + 1 < n_entries {
            uii = true;
            for e2 in e + 1..n_entries {
                let (dxx, fidx) = (touched[ivar].entries[e2].pval, touched[ivar].entries[e2].fidx);
                update_clump_histo(dxx, &mut histo);
                if dxx < p2_thresh {
                    members.push(Member { r2: 1.0, k: ivar, fidx });
                    // whatever its file
                    if opts.best { max_r2 = 1.0; best_entry = Some((ivar, e2)); }
                }
            }
        }
        if (uii || touched[ivar].nsig != 0) && (opts.allow_overlap || !touched[ivar].clumped) {
            histo[0] += touched[ivar].nsig as u64;
            touched[ivar].clumped = true;
        }
        // the variants after it
        for k in ivar + 1..k_end { absorb(k, &mut touched, &mut histo, &mut members, &mut max_r2, &mut best_entry); }

        if opts.replicate {
            if members.len() < 2 { continue; }
            if members.iter().all(|m| m.fidx == members[0].fidx) { continue; }
        }
        if let Some(b) = best_out.as_mut() {
            right(b, panel.id(ivar_marker), maxsnp);
            b.push(b' ');
            match best_entry {
                Some((bk, be)) => {
                    let bt = &touched[bk];
                    right(b, panel.id(bt.marker), maxsnp);
                    b.push(b' ');
                    if bk == ivar { b.extend_from_slice(b"     *"); } else { dtoa_g_wxp3(max_r2.abs(), 6, b); }
                    b.push(b' ');
                    dtoa_g_wxp3((pos[bt.marker].wrapping_sub(cur_bp) as i32) as f64 * 0.001, 8, b);
                    b.push(b' ');
                    dtoa_g_wxp3(bt.entries[be].pval, 8, b);
                    b.push(b' ');
                    let flip = if max_r2 > 0.0 { 0 } else { 1 };
                    let (cur_a1, cur_a2) = (allele(&touched[ivar], 0), allele(&touched[ivar], 1));
                    let (b2, b3) = (allele(bt, flip), allele(bt, 1 - flip));
                    spaces(b, pad_chain(3, &[cur_a1, cur_a2, b2, b3]));
                    b.extend_from_slice(cur_a1);
                    b.extend_from_slice(b2);
                    b.push(b'/');
                    b.extend_from_slice(cur_a2);
                    b.extend_from_slice(b3);
                    b.push(b' ');
                    right(b, best_fidx_match.to_string().as_bytes(), 8);
                    b.push(b' ');
                    if annot_ct != 0 { b.extend_from_slice(&bt.entries[be].annot); }
                    b.push(b'\n');
                }
                None => {
                    right(b, b"NA", maxsnp);
                    b.extend_from_slice(b"     NA       NA       NA       NA       NA \n");
                }
            }
        }
        let mut line: Vec<u8> = Vec::new();
        right(&mut line, panel.chrom(ivar_marker).to_string().as_bytes(), 4);
        line.push(b' ');
        right(&mut line, index_fidx.to_string().as_bytes(), 4);
        line.push(b' ');
        right(&mut line, panel.id(ivar_marker), maxsnp);
        line.push(b' ');
        right(&mut line, cur_bp.to_string().as_bytes(), 10);
        line.push(b' ');
        dtoa_g_wxp3(pval, 10, &mut line);
        line.push(b' ');
        right(&mut line, histo.iter().sum::<u64>().to_string().as_bytes(), 8);
        line.push(b' ');
        for h in histo { right(&mut line, h.to_string().as_bytes(), 6); line.push(b' '); }
        final_clump_ct += 1;
        kept.push(String::from_utf8_lossy(panel.id(ivar_marker)).into_owned());
        let (mut min_bp, mut max_bp) = (cur_bp, cur_bp);
        if let (Some(first), Some(last)) = (members.first(), members.last()) {
            if first.k < ivar { min_bp = pos[touched[first.k].marker]; }
            if last.k > ivar { max_bp = pos[touched[last.k].marker]; }
        }
        if !opts.verbose {
            if members.is_empty() {
                line.extend_from_slice(b"NONE\n");
            } else {
                for (n, m) in members.iter().enumerate() {
                    line.extend_from_slice(panel.id(touched[m.k].marker));
                    line.push(b'(');
                    line.extend_from_slice(m.fidx.to_string().as_bytes());
                    line.push(b')');
                    if n + 1 != members.len() { line.push(b','); }
                }
                line.push(b'\n');
            }
            out.extend_from_slice(&line);
        } else {
            out.extend_from_slice(&header1);
            line.push(b'\n');
            out.extend_from_slice(&line);
            if !members.is_empty() {
                out.extend_from_slice(&header2);
                right(&mut out, panel.id(ivar_marker), maxsnp);
                out.extend_from_slice(b"          0    1.000 ");
                let (cur_a1, cur_a2) = (allele(&touched[ivar], 0), allele(&touched[ivar], 1));
                if cur_a1.len() < 8 { spaces(&mut out, 8 - cur_a1.len()); }
                out.extend_from_slice(cur_a1);
                let allele_padding = if cur_a1.len() + cur_a2.len() < 5 { 5 - cur_a1.len() - cur_a2.len() } else { 0 };
                out.push(b' ');
                right(&mut out, index_fidx.to_string().as_bytes(), 4);
                out.push(b' ');
                dtoa_g_wxp3(pval, 12, &mut out);
                out.push(b' ');
                if annot_ct != 0 {
                    let annot = &touched[ivar].entries[index_e].annot;
                    spaces(&mut out, pad_chain(11, &[annot]));
                    out.extend_from_slice(annot);
                }
                out.extend_from_slice(b"\n\n");
                // the line of a variant in its list: found again for each variant, and from
                // there on for each of its members
                let mut last_k = usize::MAX;
                let mut at = 0;
                for m in &members {
                    spaces(&mut out, 10);
                    let t = &touched[m.k];
                    if last_k != m.k { at = 0; }
                    while t.entries[at].fidx != m.fidx { at += 1; }
                    right(&mut out, panel.id(t.marker), maxsnp);
                    out.push(b' ');
                    dtoa_g_wxp3((pos[t.marker] as i32).wrapping_sub(cur_bp as i32) as f64 * 0.001, 10, &mut out);
                    out.push(b' ');
                    // a correlation that is not above 0: the alleles in the other phase
                    let ujj = if m.r2 > 0.0 { 0 } else { 1 };
                    dtoa_g_wxp3(m.r2.abs(), 8, &mut out);
                    out.push(b' ');
                    let (b2, b3) = (allele(t, ujj), allele(t, 1 - ujj));
                    if allele_padding != 0 { spaces(&mut out, pad_chain(allele_padding as u32, &[b2, b3])); }
                    out.extend_from_slice(cur_a1);
                    out.extend_from_slice(b2);
                    out.push(b'/');
                    out.extend_from_slice(cur_a2);
                    out.extend_from_slice(b3);
                    out.push(b' ');
                    right(&mut out, m.fidx.to_string().as_bytes(), 4);
                    out.push(b' ');
                    dtoa_g_wxp3(t.entries[at].pval, 12, &mut out);
                    out.push(b' ');
                    if annot_ct != 0 {
                        let annot = &t.entries[at].annot;
                        spaces(&mut out, pad_chain(11, &[annot]));
                        out.extend_from_slice(annot);
                    }
                    out.push(b'\n');
                    last_k = m.k;
                }
                out.extend_from_slice(format!("\n          RANGE: chr{}:{min_bp}..{max_bp}\n           SPAN: {}kb\n", panel.chrom(ivar_marker), (max_bp - min_bp + 1) / 1000).as_bytes());
            }
            out.extend_from_slice(b"\n------------------------------------------------------------------\n\n");
        }
    }
    out.push(b'\n');
    if !not_found.is_empty() {
        // sorted by name, the smallest p of a name kept, then sorted by p. The list is read
        // from its head, so the last line read comes first; the C library's sort keeps the
        // order of equal elements.
        not_found.reverse();
        not_found.sort_by(|a, b| a.0.cmp(&b.0));
        let mut uniq: Vec<(Vec<u8>, f64)> = Vec::new();
        for (id, pval) in not_found {
            match uniq.last_mut() {
                Some(last) if last.0 == id => { if last.1 > pval { last.1 = pval; } }
                _ => uniq.push((id, pval)),
            }
        }
        uniq.sort_by(|a, b| { let cc = a.1 - b.1; if cc > 0.0 { std::cmp::Ordering::Greater } else if cc < 0.0 { std::cmp::Ordering::Less } else { std::cmp::Ordering::Equal } });
        if opts.verbose {
            for (id, _) in &uniq {
                out.extend_from_slice(id);
                out.extend_from_slice(b" not found in dataset\n");
            }
            log.push(format!("{} top variant ID{} missing; see the end of the .clumped file.", uniq.len(), if uniq.len() == 1 { "" } else { "s" }));
        } else {
            for (id, _) in &uniq {
                log.extend(wordwrap(&format!("Warning: '{}' is missing from the main dataset, and is a top variant.\n", String::from_utf8_lossy(id))));
            }
        }
    }
    out.push(b'\n');
    log.push(format!("--clump: {final_clump_ct} clump{} formed from {index_ct} top variant{}.", if final_clump_ct == 1 { "" } else { "s" }, if index_ct == 1 { "" } else { "s" }));
    log.extend(wordwrap(&format!("Results written to {out_name}.clumped .\n")));
    if opts.best { log.extend(wordwrap(&format!("--clump-best: Best proxies written to {out_name}.clumped.best .\n"))); }
    ClumpOutput { status: 0, log, clumped: Some(out), best: best_out, kept }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn names_of_files() {
        let f = |v: &[&str]| file_names(&v.iter().map(|s| s.to_string()).collect::<Vec<_>>());
        assert_eq!(f(&["a,b"]), ["a", "b"]);
        assert_eq!(f(&["a", "b"]), ["a", "b"]);
        assert_eq!(f(&[",a,,b,"]), ["a", "b"]);
        assert_eq!(f(&["a,", "b"]), ["a"]);
        assert_eq!(f(&[",,"]), [""]);
        assert_eq!(f(&["a", "b,", "c"]), ["a", "b"]);
    }
    #[test]
    fn padding() {
        assert_eq!(pad_chain(3, &[b"A", b"G", b"A", b"G"]), 3);
        assert_eq!(pad_chain(3, &[b"A", b"G"]), 3);
        assert_eq!(pad_chain(3, &[b"AT", b"G"]), 2);
        assert_eq!(pad_chain(3, &[b"ATGC", b"G"]), 0);
        assert_eq!(pad_chain(11, &[b""]), 11);
        assert_eq!(pad_chain(11, &[b"x"]), 11);
        assert_eq!(pad_chain(11, &[b"0123456789ab"]), 0);
        assert_eq!(pad_chain(11, &[b"0123456789a"]), 1);
    }
}
