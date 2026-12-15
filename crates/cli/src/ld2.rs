// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! The LD matrix of plink2 (2.0.0-b.1.4) as a command: `--r-unphased square bin4 ref-based`
//! with plink2's command line for one run, and `ld` for many regions of one panel.
//!
//! The matrix and the `--maf` filter are `fast_plink2`'s. Here: the fileset as plink2 loads
//! it (which lines it takes, where it stops and with which exit status), the variant filters
//! `--chr`, `--from-bp`, `--to-bp` and `--extract` in plink2's order, a plain path that
//! counts every pair of variants on its own (and gives the doubles of `bin`), and the files.
use fast_plink2::Genotypes;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::{Read, Seek, SeekFrom};
use std::process::ExitCode;

/// A stop: plink2's exit status with a message, or status 2 with a message that starts
/// with `plink_fast:` for what plink2 takes and this program does not.
#[derive(Clone, Debug)]
pub struct Stop { pub status: u8, pub msg: String }
fn stop<T>(status: u8, msg: String) -> Result<T, Stop> { Err(Stop { status, msg: format!("Error: {msg}") }) }
fn refuse<T>(msg: String) -> Result<T, Stop> { Err(Stop { status: 2, msg: format!("plink_fast: {msg}") }) }

/// Tokens of a line as plink2 cuts them: at every byte up to the space.
fn tokens(line: &[u8]) -> impl Iterator<Item = &[u8]> { line.split(|&b| b <= b' ').filter(|t| !t.is_empty()) }

/// Chromosome codes as keys: 0 to 26 for the numbers (23 to 26 also for X, Y, XY, MT), 27
/// and 28 for PAR1 and PAR2, 1000 and up for other names. 1 to 22 are the autosomes.
const CONTIG0: u32 = 1000;
fn strip_chr(t: &[u8]) -> &[u8] { if t.len() > 3 && t[..3].eq_ignore_ascii_case(b"chr") { &t[3..] } else { t } }
/// A chromosome code as plink2 reads it for humans; None for a number above 26.
fn chr_key(tok: &[u8], contigs: &mut HashMap<Vec<u8>, u32>) -> Option<u32> {
    let t = strip_chr(tok);
    if !t.is_empty() && t.iter().all(|b| b.is_ascii_digit()) {
        let v = t.iter().fold(0u64, |a, &b| (a * 10 + (b - b'0') as u64).min(1 << 40));
        return if v <= 26 { Some(v as u32) } else { None };
    }
    let up = t.to_ascii_uppercase();
    Some(match up.as_slice() {
        b"X" => 23, b"Y" => 24, b"XY" => 25, b"MT" | b"M" => 26, b"PAR1" => 27, b"PAR2" => 28,
        _ => { let n = contigs.len() as u32; *contigs.entry(t.to_vec()).or_insert(CONTIG0 + n) }
    })
}
fn is_autosome(key: u32) -> bool { (1..=22).contains(&key) }

/// A base-pair coordinate of a .bim file as plink2 reads it: an optional sign and the
/// digits that follow (what comes after them is not looked at); None where plink2 stops.
fn bim_bp(tok: &[u8]) -> Option<i64> {
    let (neg, d) = match tok.first() { Some(b'-') => (true, &tok[1..]), Some(b'+') => (false, &tok[1..]), _ => (false, tok) };
    let n = d.iter().take_while(|b| b.is_ascii_digit()).count();
    if n == 0 { return None; }
    let v = d[..n].iter().fold(0i64, |a, &b| (a * 10 + (b - b'0') as i64).min(1 << 40));
    if v > 2147483646 { return None; }
    Some(if neg { -v } else { v })
}

struct Var { chr: u32, pos: i32, id: (u32, u32) }
/// A run of consecutive variants of one chromosome (plink2 stops on a chromosome in two runs).
struct Block {
    chr: u32, lo: usize, hi: usize, sorted: bool, negative: bool,
    // plink2 validates these fields only for chromosomes included by --chr.
    field_error: Option<Stop>,
}

/// A PLINK 1 binary fileset as plink2 loads it for an LD run.
pub struct Fileset {
    pub prefix: String,
    n_file: usize,
    founders: Vec<usize>,
    bim: Vec<u8>,
    vars: Vec<Var>,
    blocks: Vec<Block>,
    multiallelic: bool,
}

impl Fileset {
    /// The sample file and the variant file. plink2 reads them in this order and stops at
    /// the first thing wrong; the genotype file is looked at later (`check_bed`).
    pub fn open(prefix: &str) -> Result<Fileset, Stop> {
        // ---- .fam
        let path = format!("{prefix}.fam");
        let fam = std::fs::read(&path).map_err(|e| Stop { status: 3, msg: format!("Error: Failed to open {path} : {}.", os_text(&e)) })?;
        let (mut founders, mut n_file) = (Vec::new(), 0usize);
        let mut seen: HashSet<(&[u8], &[u8])> = HashSet::new();
        let lines: Vec<&[u8]> = fam.split(|&b| b == b'\n').collect();
        let last = lines.iter().rposition(|l| tokens(l).next().is_some()).map_or(0, |k| k + 1);
        for (k, line) in lines[..last].iter().enumerate() {
            let t: Vec<&[u8]> = tokens(line).collect();
            if t.is_empty() { return stop(6, format!("Unexpected interior empty line in {path}.")); }
            if t[0][0] == b'#' {
                if n_file > 0 { return stop(6, format!("Line {} of {path} starts with a '#'.", k + 1)); }
                if t[0].starts_with(b"#FID") || t[0].starts_with(b"#IID") { return refuse(format!("{path} has a header line (#FID or #IID): the .psam layout is not read here.")); }
                continue;
            }
            if t.len() < 6 { return stop(6, format!("Line {} of {path} has fewer tokens than expected.", k + 1)); }
            if t[1] == b"0" { return stop(6, format!("Invalid IID '0' on line {} of {path}.", k + 1)); }
            if !seen.insert((t[0], t[1])) { return stop(6, format!("Duplicate sample ID \"{} {}\".", String::from_utf8_lossy(t[0]), String::from_utf8_lossy(t[1]))); }
            if t[2] == b"0" && t[3] == b"0" { founders.push(n_file); }
            n_file += 1;
        }
        if n_file == 0 { return stop(6, format!("No samples in {path}.")); }
        drop(seen);
        // ---- .bim
        let path = format!("{prefix}.bim");
        let bim = std::fs::read(&path).map_err(|e| Stop { status: 3, msg: format!("Error: Failed to open {path} : {}.", os_text(&e)) })?;
        if bim.len() >= u32::MAX as usize { return refuse(format!("{path} is larger than 4 GB.")); }
        let mut vars: Vec<Var> = Vec::new();
        let mut blocks: Vec<Block> = Vec::new();
        let mut multiallelic = false;
        let mut contigs: HashMap<Vec<u8>, u32> = HashMap::new();
        let mut done: HashSet<u32> = HashSet::new();
        let end = bim.iter().rposition(|&b| b > b' ').map_or(0, |k| k + 1);
        let (mut at, mut line_no, mut last_pos) = (0usize, 0usize, 0i32);
        while at < end {
            let stop_at = bim[at..end].iter().position(|&b| b == b'\n').map_or(end, |k| at + k);
            let line = &bim[at..stop_at];
            let base = at;
            at = stop_at + 1; line_no += 1;
            let mut t = tokens(line);
            let Some(c) = t.next() else { return stop(6, format!("Unexpected interior empty line in {path}.")) };
            if c[0] == b'#' {
                if !vars.is_empty() { return stop(6, format!("Line {line_no} of {path} starts with a '#'.")); }
                if c.starts_with(b"#CHROM") { return refuse(format!("{path} has a #CHROM header line: the .pvar layout is not read here.")); }
                continue;
            }
            let (id, cm, pos, a1, a2) = (t.next(), t.next(), t.next(), t.next(), t.next());
            let (Some(id), Some(cm), Some(pos), Some(a1), Some(a2)) = (id, cm, pos, a1, a2) else {
                if vars.is_empty() && a1.is_some() { return refuse(format!("the first line of {path} has five fields: plink2 then reads the file without the centimorgan column, which is not done here.")); }
                return stop(6, format!("Line {line_no} of {path} has fewer tokens than expected."));
            };
            let Some(chr) = chr_key(c, &mut contigs) else { return stop(6, format!("Invalid chromosome code '{}' on line {line_no} of {path}.", String::from_utf8_lossy(c))) };
            let Some(bp) = bim_bp(pos) else { return stop(6, format!("Invalid bp coordinate on line {line_no} of {path}.")) };
            let k = vars.len();
            if blocks.last().is_none_or(|b| b.chr != chr) {
                if !done.insert(chr) { return stop(6, format!("{path} has a split chromosome. Use --make-pgen + --sort-vars (without other simultaneous commands) to remedy this.")); }
                blocks.push(Block { chr, lo: k, hi: k, sorted: true, negative: false, field_error: None });
                last_pos = 0;
            }
            let b = blocks.last_mut().unwrap();
            b.hi = k + 1;
            // variants with a negative coordinate are left out by plink2 before anything else
            if bp < 0 { b.negative = true; } else { if (bp as i32) < last_pos { b.sorted = false; } last_pos = bp as i32; }
            // Commas in ALT make the whole file multiallelic, even on excluded
            // chromosomes. Detailed checks precede this file-wide check.
            let multi = a1.contains(&b',');
            multiallelic |= multi;
            if bp >= 0 && b.field_error.is_none() {
                let error = |status, what| Stop { status, msg: format!("Error: {what} on line {line_no} of {path}.") };
                // At the overflow boundary plink2's decimal conversion also rejects
                // the two largest finite magnitudes (both signs). See cm_overflow.
                if cm != b"0" && !std::str::from_utf8(cm).ok().and_then(|s| s.parse::<f64>().ok())
                    .is_some_and(|x| x.abs() < f64::MAX.next_down()) {
                    b.field_error = Some(error(6, "Invalid centimorgan position"));
                } else if a2.len() > 1 && a2.contains(&b',') {
                    b.field_error = Some(error(6, "Invalid REF allele"));
                } else if multi && a1.split(|&c| c == b',').chain([a2]).any(|a| a == b"0" || a == b".") {
                    b.field_error = Some(error(7, "Missing allele code in multiallelic variant"));
                }
            }
            let off = id.as_ptr() as usize - line.as_ptr() as usize + base;
            vars.push(Var { chr, pos: bp as i32, id: (off as u32, id.len() as u32) });
        }
        if vars.is_empty() { return stop(6, format!("Line 1 of {path} has fewer tokens than expected.")); }
        if vars.len() >= u32::MAX as usize { return refuse(format!("{path} has more variants than are taken here.")); }
        Ok(Fileset { prefix: prefix.to_string(), n_file, founders, bim, vars, blocks, multiallelic })
    }

    pub fn n_samples(&self) -> usize { self.n_file }
    pub fn n_founders(&self) -> usize { self.founders.len() }
    pub fn n_variants(&self) -> usize { self.vars.len() }
    fn id(&self, v: usize) -> &[u8] { let (o, l) = self.vars[v].id; &self.bim[o as usize..(o + l) as usize] }
    fn bytes_per_variant(&self) -> usize { self.n_file.div_ceil(4) }

    /// The genotype file: plink2 opens it after the variant file and checks its size.
    fn check_bed(&self) -> Result<std::fs::File, Stop> {
        let path = format!("{}.bed", self.prefix);
        let mut f = std::fs::File::open(&path).map_err(|e| Stop { status: 3, msg: format!("Error: Failed to open {path} : {}.", os_text(&e)) })?;
        let size = f.metadata().map_err(|e| Stop { status: 4, msg: format!("Error: {path} read failure: {}.", os_text(&e)) })?.len();
        let want = 3 + self.vars.len() as u64 * self.bytes_per_variant() as u64;
        let mut magic = [0u8; 3];
        if size < 3 || f.read_exact(&mut magic).is_err() { return stop(6, format!("{path} is too small to be a PLINK 1 .bed file.")); }
        if magic[..2] != [0x6c, 0x1b] || magic[2] > 1 { return refuse(format!("{path} does not start with the three bytes of a PLINK 1 .bed file; plink2 reads such a file as a .pgen file, which is not done here.")); }
        if magic[2] == 0 { return refuse(format!("{path} is a sample-major .bed file, which is not read here (plink --make-bed writes the variant-major layout).")); }
        if size != want { return stop(6, format!("Unexpected PLINK 1 .bed file size (expected {want} bytes).")); }
        Ok(f)
    }

    /// The rows of the given variants (ascending), every sample of the file.
    fn read_rows(&self, f: &mut std::fs::File, rows: &[usize]) -> Result<Vec<u8>, Stop> {
        let bpv = self.bytes_per_variant();
        let mut out = vec![0u8; rows.len() * bpv];
        let io = |e: std::io::Error| Stop { status: 4, msg: format!("Error: {}.bed read failure: {}.", self.prefix, os_text(&e)) };
        let mut k = 0;
        while k < rows.len() {
            // a run of consecutive rows is read in one piece
            let mut j = k + 1;
            while j < rows.len() && rows[j] == rows[j - 1] + 1 { j += 1; }
            f.seek(SeekFrom::Start(3 + rows[k] as u64 * bpv as u64)).map_err(io)?;
            f.read_exact(&mut out[k * bpv..j * bpv]).map_err(io)?;
            k = j;
        }
        Ok(out)
    }
}

fn os_text(e: &std::io::Error) -> String {
    match e.kind() { std::io::ErrorKind::NotFound => "No such file or directory".into(), std::io::ErrorKind::PermissionDenied => "Permission denied".into(), _ => e.to_string() }
}

/// The variant filters of one run.
#[derive(Clone, Default)]
pub struct Filter {
    /// `--chr`: the autosomes named, None without the option
    pub chrs: Option<Vec<u32>>,
    pub from_bp: Option<u64>,
    pub to_bp: Option<u64>,
    /// `--extract`: the names of all its files
    pub extract: Option<std::sync::Arc<Result<HashSet<Vec<u8>>, Stop>>>,
    pub maf: Option<f64>,
}

/// Decode every frame before splitting into IDs. A name can span two frames.
fn zstd_list(path: &str, mut input: &[u8]) -> Result<Vec<u8>, Stop> {
    use ruzstd::decoding::{errors::{FrameDecoderError, ReadFrameHeaderError}, StreamingDecoder};
    let error = |why: String| Stop { status: 14, msg: format!("Error: {path} decompression failure: {why}.") };
    let mut bytes = Vec::new();
    while !input.is_empty() {
        let mut frame = match StreamingDecoder::new(&mut input) {
            Ok(frame) => frame,
            Err(FrameDecoderError::ReadFrameHeaderError(ReadFrameHeaderError::SkipFrame { length, .. })) => {
                input = input.get(length as usize..).ok_or_else(|| error("truncated skippable frame".into()))?;
                continue;
            }
            Err(e) => return Err(error(e.to_string())),
        };
        let n = frame.read_to_end(&mut bytes).map_err(|e| error(e.to_string()))?;
        let size = frame.decoder.content_size();
        if size != 0 && size != n as u64 { return Err(error("wrong frame size".into())); }
        if let Some(expected) = frame.decoder.get_checksum_from_data() {
            if frame.decoder.get_calculated_checksum() != Some(expected) { return Err(error("checksum mismatch".into())); }
        }
    }
    Ok(bytes)
}

/// The names of `--extract` files as plink2 reads them: every run of bytes above the space.
pub fn read_extract(files: &[String]) -> Result<HashSet<Vec<u8>>, Stop> {
    let mut set = HashSet::new();
    for f in files {
        let bytes = std::fs::read(f).map_err(|e| Stop { status: 4, msg: format!("Error: {f} read failure: {}.", os_text(&e)) })?;
        // plink2 detects compression by the first bytes, independently for each list.
        let bytes = match bytes.as_slice() {
            [0x28, 0xb5, 0x2f, 0xfd, ..] | [0x50..=0x5f, 0x2a, 0x4d, 0x18, ..] => zstd_list(f, &bytes)?,
            [0x1f, 0x8b, ..] => return refuse(format!("--extract: {f} is gzip-compressed. Decompress it first.")),
            _ => bytes,
        };
        for t in tokens(&bytes) { set.insert(t.to_vec()); }
    }
    Ok(set)
}

/// What a run found, for its log and for the table of `ld`.
#[derive(Default, Clone)]
pub struct Counts { pub by_chr: Option<(usize, usize)>, pub negative: usize, pub window: usize, pub after_extract: Option<usize>, pub maf_removed: Option<usize>, pub kept: usize }

/// The variants of a run and their genotypes among the founders.
pub struct Selection { pub ids: Vec<u8>, pub n: usize, raw: Vec<u8>, n_file: usize, founders: Vec<usize>, geno: Genotypes, keep: Vec<usize> }

impl Fileset {
    /// plink2's steps from the loaded files to the variants of the matrix, in its order, with
    /// its stops: `--chr` (and negative coordinates), `--from-bp`/`--to-bp`, the genotype
    /// file, `--extract`, `--maf`, "no variants remaining", then what `--r-unphased` asks
    /// for (two founders, a sorted variant file).
    pub fn select(&self, f: &Filter, counts: &mut Counts) -> Result<Selection, Stop> {
        let bim = format!("{}.bim", self.prefix);
        let blocks: Vec<&Block> = match &f.chrs {
            None => self.blocks.iter().collect(),
            Some(c) => {
                let b: Vec<&Block> = self.blocks.iter().filter(|b| c.contains(&b.chr)).collect();
                let left: usize = b.iter().map(|b| b.hi - b.lo).sum();
                counts.by_chr = Some((self.vars.len() - left, left));
                b
            }
        };
        if let Some(e) = blocks.iter().find_map(|b| b.field_error.as_ref()) { return Err(e.clone()); }
        if self.multiallelic { return stop(6, format!("{bim} contains multiallelic variant(s), despite having no #CHROM header line.")); }
        if blocks.is_empty() { return stop(7, format!("All {} variants in {bim} excluded by --chr.", self.vars.len())); }
        let sorted = blocks.iter().all(|b| b.sorted);
        let window = f.from_bp.is_some() || f.to_bp.is_some();
        if window && !sorted { return stop(7, "--from-bp and --to-bp require a sorted .pvar/.bim.  Retry this command after using --make-pgen/--make-bed + --sort-vars to sort your data.".into()); }
        let (from, to) = (f.from_bp.unwrap_or(0).min(i32::MAX as u64) as i32, f.to_bp.unwrap_or(u64::MAX).min(i32::MAX as u64) as i32);
        let mut cand: Vec<usize> = Vec::new();
        for b in &blocks {
            if window && !b.negative {
                let v = &self.vars[b.lo..b.hi];
                cand.extend(b.lo + v.partition_point(|x| x.pos < from)..b.lo + v.partition_point(|x| x.pos <= to));
            } else {
                for k in b.lo..b.hi {
                    let p = self.vars[k].pos;
                    if p < 0 { counts.negative += 1; } else if !window || (p >= from && p <= to) { cand.push(k); }
                }
            }
        }
        // If no nonnegative position survives --chr, plink2 stops before
        // opening the .bed. A later empty bp window instead gives status 13.
        if counts.negative == counts.by_chr.map_or(self.vars.len(), |(_, left)| left) {
            let why = if f.chrs.is_some() { "--chr and/or negative bp coordinates" } else { "negative bp coordinates" };
            return stop(7, format!("All {} variants in {bim} excluded by {why}.", self.vars.len()));
        }
        counts.window = cand.len();
        let mut bed = self.check_bed()?;
        if let Some(x) = &f.extract {
            let set = match x.as_ref() { Ok(s) => s, Err(e) => return Err(e.clone()) };
            cand.retain(|&k| set.contains(self.id(k)));
            counts.after_extract = Some(cand.len());
        }
        let none = || stop(13, "No variants remaining after main filters.".into());
        if cand.is_empty() { return none(); }
        // plink2 has its own rules for the frequencies and the LD of chromosomes other than
        // the autosomes, which are not followed here
        if let Some(&k) = cand.iter().find(|&&k| !is_autosome(self.vars[k].chr)) {
            let c = self.vars[k].chr;
            let name = match c { 0 => "0".to_string(), 23 => "X".into(), 24 => "Y".into(), 25 => "XY".into(), 26 => "MT".into(), 27 => "PAR1".into(), 28 => "PAR2".into(), _ => "with a name of its own".into() };
            return refuse(format!("variant '{}' is on chromosome {name}: only the autosomes 1 to 22 are available here (leave the others out with --chr or --extract).", String::from_utf8_lossy(self.id(k))));
        }
        if self.founders.is_empty() {
            // no frequency can be counted; plink2 stops below, or above when --maf leaves nothing
            if f.maf.is_some_and(|m| m > 0.5) { return none(); }
            return stop(7, "--r-unphased requires at least two founders. (--make-founders may come in handy here.)".into());
        }
        let raw = self.read_rows(&mut bed, &cand)?;
        let geno = if self.founders.len() == self.n_file { Genotypes::new(raw.clone(), cand.len(), self.n_file) } else { Genotypes::founders(&raw, cand.len(), self.n_file, &self.founders) };
        let keep: Vec<usize> = match f.maf {
            Some(m) => (0..cand.len()).filter(|&i| geno.passes_maf_v2(i, m)).collect(),
            None => (0..cand.len()).collect(),
        };
        if f.maf.is_some() { counts.maf_removed = Some(cand.len() - keep.len()); }
        counts.kept = keep.len();
        if keep.is_empty() { return none(); }
        if self.founders.len() < 2 { return stop(7, "--r-unphased requires at least two founders. (--make-founders may come in handy here.)".into()); }
        if !sorted { return stop(7, "--r[2]-[un]phased runs require a sorted .pvar/.bim.  Retry this command after using --make-pgen/--make-bed + --sort-vars to sort your data.".into()); }
        let mut ids = Vec::new();
        for &i in &keep { ids.extend_from_slice(self.id(cand[i])); ids.push(b'\n'); }
        Ok(Selection { ids, n: keep.len(), raw, n_file: self.n_file, founders: self.founders.clone(), geno, keep })
    }
}

/// The three bit planes of one variant over the founders: heterozygous, homozygous for the
/// first allele, missing.
struct Planes { w: usize, het: Vec<u64>, hom: Vec<u64>, mis: Vec<u64> }

impl Selection {
    /// The matrix as `fast_plink2` gives it (plink2's `bin4`), on rayon's current pool.
    pub fn matrix_f32(&self) -> Vec<f32> { self.geno.ld_matrix(&self.keep) }

    fn planes(&self) -> Planes {
        let bpv = self.n_file.div_ceil(4);
        let w = self.founders.len().div_ceil(64);
        let p = self.keep.len();
        let (mut het, mut hom, mut mis) = (vec![0u64; p * w], vec![0u64; p * w], vec![0u64; p * w]);
        for (i, &v) in self.keep.iter().enumerate() {
            let row = &self.raw[v * bpv..(v + 1) * bpv];
            for (k, &s) in self.founders.iter().enumerate() {
                let bit = 1u64 << (k % 64);
                match (row[s / 4] >> (2 * (s % 4))) & 3 { 0 => hom[i * w + k / 64] |= bit, 1 => mis[i * w + k / 64] |= bit, 2 => het[i * w + k / 64] |= bit, _ => {} }
            }
        }
        Planes { w, het, hom, mis }
    }

    /// The plain path: every pair of variants counted on its own over the founders that have
    /// a call at both, then plink2's r as a double. The rows are computed side by side when
    /// the pool has more than one thread; a pair does not depend on any other.
    pub fn matrix_f64(&self) -> Vec<f64> {
        let pl = self.planes();
        let (p, w, n_all) = (self.keep.len(), pl.w, self.founders.len() as i64);
        let nan = f64::from_bits(0xfff8_0000_0000_0000);   // 0.0 / 0.0 on x86-64, as plink2 writes it
        let cnt = |x: &[u64], y: &[u64]| -> i64 { x.iter().zip(y).map(|(a, b)| (a & b).count_ones() as i64).sum() };
        let not = |x: &[u64], y: &[u64]| -> i64 { x.iter().zip(y).map(|(a, b)| (a & !b).count_ones() as i64).sum() };
        let mut out = vec![0f64; p * p];
        out.par_chunks_mut(p).enumerate().for_each(|(a, row)| {
            let (ha, oa, ma) = (&pl.het[a * w..(a + 1) * w], &pl.hom[a * w..(a + 1) * w], &pl.mis[a * w..(a + 1) * w]);
            for (b, cell) in row.iter_mut().enumerate().skip(a) {
                let (hb, ob, mb) = (&pl.het[b * w..(b + 1) * w], &pl.hom[b * w..(b + 1) * w], &pl.mis[b * w..(b + 1) * w]);
                // founders with a call at both; sums and sums of squares of each over them
                let n = n_all - cnt(ma, ma) - cnt(mb, mb) + cnt(ma, mb);
                let (h1, o1, h2, o2) = (not(ha, mb), not(oa, mb), not(hb, ma), not(ob, ma));
                let (sa, qa, sb, qb) = (h1 + 2 * o1, h1 + 4 * o1, h2 + 2 * o2, h2 + 4 * o2);
                let dot = cnt(ha, hb) + 2 * cnt(ha, ob) + 2 * cnt(oa, hb) + 4 * cnt(oa, ob);
                let cov = n * dot - sa * sb;
                let va = n * qa - sa * sa;
                let vb = n * qb - sb * sb;
                *cell = if a == b { if va == 0 { nan } else { 1.0 } } else {
                    // plink2: r2 = cov * cov / (var_a * var_b), r = +-sqrt(r2)
                    let cov_d = cov as f64;
                    let prod = (va as f64) * (vb as f64);
                    let root = (cov_d * cov_d / prod).sqrt();
                    if prod == 0.0 { nan } else if cov_d < 0.0 { -root } else { root }
                };
            }
        });
        // the other half: plink2's matrix is symmetric, bit for bit
        for a in 1..p { for b in 0..a { out[a * p + b] = out[b * p + a]; } }
        out
    }
}

#[derive(Clone, Copy, PartialEq)]
pub enum Shape { Square, Square0, Triangle }

/// The bytes of the matrix file: `bin4` (floats) or `bin` (doubles), in plink2's shapes.
/// On the plain path the floats are the doubles of the pair-by-pair count rounded, as plink2
/// rounds them; otherwise they are `fast_plink2`'s.
pub fn matrix_bytes(sel: &Selection, shape: Shape, doubles: bool, plain: bool) -> Vec<u8> {
    let p = sel.n;
    let cells: Vec<[u8; 8]>;
    let width = if doubles { 8 } else { 4 };
    if doubles || plain {
        let m = sel.matrix_f64();
        cells = m.iter().map(|&x| {
            if doubles { x.to_le_bytes() } else {
                let f: u32 = if x.is_nan() { 0xffc0_0000 } else { (x as f32).to_bits() };
                let mut c = [0u8; 8]; c[..4].copy_from_slice(&f.to_le_bytes()); c
            }
        }).collect();
    } else {
        let m = sel.matrix_f32();
        cells = m.iter().map(|&x| { let mut c = [0u8; 8]; c[..4].copy_from_slice(&x.to_bits().to_le_bytes()); c }).collect();
    }
    let mut out = Vec::with_capacity(p * p * width);
    for i in 0..p {
        let hi = if shape == Shape::Triangle { i + 1 } else { p };
        for j in 0..hi {
            if shape == Shape::Square0 && j > i { out.extend_from_slice(&[0u8; 8][..width]); } else { out.extend_from_slice(&cells[i * p + j][..width]); }
        }
    }
    out
}

fn pool(threads: usize) -> Result<rayon::ThreadPool, String> {
    rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| format!("plink_fast: no thread pool: {e}"))
}

fn write(path: &str, bytes: &[u8]) -> Result<(), Stop> {
    if let Some(dir) = std::path::Path::new(path).parent() { if !dir.as_os_str().is_empty() { let _ = std::fs::create_dir_all(dir); } }
    std::fs::write(path, bytes).map_err(|e| Stop { status: 5, msg: format!("Error: Failed to write {path} : {}.", os_text(&e)) })
}

fn is_flag(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() >= 2 && b[0] == b'-' && (b[1] == b'-' || b[1].is_ascii_alphabetic())
}

/// The log lines of the filters, after plink2's wording (not its bytes: plink2's log wraps
/// its lines and holds the machine, the clock and a random seed).
fn count_lines(fs: &Fileset, c: &Counts, log: &mut Vec<String>) {
    let bim = format!("{}.bim", fs.prefix);
    match (c.by_chr, c.negative) {
        (Some((ex, left)), 0) => log.push(format!("{} variants in {bim}; {ex} excluded by --chr, {left} remaining.", fs.n_variants())),
        (Some((ex, left)), neg) => log.push(format!("{} variants in {bim}; {ex} excluded by --chr, {neg} excluded by negative bp coordinates, {} remaining.", fs.n_variants(), left - neg)),
        (None, 0) => log.push(format!("{} variants loaded from {bim}.", fs.n_variants())),
        (None, neg) => log.push(format!("{} variants in {bim}; {neg} excluded by negative bp coordinates, {} remaining.", fs.n_variants(), fs.n_variants() - neg)),
    }
    if let Some(n) = c.after_extract { log.push(format!("--extract: {n} variant{} remaining.", if n == 1 { "" } else { "s" })); }
    if let Some(n) = c.maf_removed { log.push(format!("{n} variant{} removed due to allele frequency threshold(s) (--maf/--max-maf/--mac/--max-mac).", if n == 1 { "" } else { "s" })); }
}

const BANNER: &str = "the LD matrix of plink2 v2.0.0-b.1.4 (--r-unphased)";

/// `--maf` as this program takes it: a plain decimal number, at least 0.
fn parse_maf(v: &[String]) -> Result<Result<f64, Stop>, String> {
    match v {
        [] => Ok(Ok(0.01)),
        [x] => {
            let plain = !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit() || matches!(b, b'.' | b'e' | b'E' | b'-' | b'+'));
            match x.parse::<f64>() {
                // plink2 reads a number below the smallest normal double (2.2e-308) as 0
                Ok(m) if plain && m.is_finite() => Ok(if m < 0.0 { stop(8, format!("--maf argument '{x}' too small (must be >= 0).")) } else if m < f64::MIN_POSITIVE { Ok(0.0) } else { Ok(m) }),
                _ if x.contains(':') => Err("plink_fast: of --maf only a number is available here (no ':' mode).".into()),
                _ => Ok(stop(8, format!("Invalid --maf argument '{x}'."))),
            }
        }
        // plink2's three modes say which allele's frequency is meant; only its default is here
        [_, mode] if matches!(mode.as_str(), "nref" | "alt1" | "minor") => Err(format!("plink_fast: of --maf only a number is available here (not the mode '{mode}').")),
        _ => Ok(stop(8, format!("Invalid --maf mode '{}'.", v[1]))),
    }
}

/// `--chr` as plink2 reads it, the autosomes only: codes and ranges, separated by commas or
/// given as several arguments.
fn parse_chr(v: &[String]) -> Result<Result<Vec<u32>, Stop>, String> {
    if v.is_empty() { return Ok(stop(8, "Missing --chr argument.".into())); }
    let mut set = Vec::new();
    let one = |t: &str| -> Result<u32, String> {
        let mut none = HashMap::new();
        match chr_key(t.as_bytes(), &mut none) { Some(k) if is_autosome(k) => Ok(k), _ => Err(format!("plink_fast: --chr {t}: only the autosomes 1 to 22 are available here.")) }
    };
    for part in v.iter().flat_map(|a| a.split(',')).filter(|p| !p.is_empty()) {
        match part.split_once('-') {
            None => set.push(one(part)?),
            Some((a, b)) => {
                let (ka, kb) = (one(a)?, one(b)?);
                if kb <= ka { return Ok(stop(8, format!("--chr chromosome code '{b}' is not greater than '{part}'."))); }
                set.extend(ka..=kb);
            }
        }
    }
    if set.is_empty() { return Ok(stop(8, "Missing --chr argument.".into())); }
    Ok(Ok(set))
}

/// `--from-bp` or `--to-bp`: a whole number. plink2 reads a decimal number here; one that is
/// not whole is not taken.
fn parse_bp(name: &str, v: &[String]) -> Result<Result<u64, Stop>, String> {
    match v {
        [] => Ok(stop(8, format!("Missing --{name} argument."))),
        [x] => {
            let d = x.strip_prefix('+').unwrap_or(x);
            if !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()) { return Ok(Ok(d.parse::<u64>().unwrap_or(u64::MAX))); }
            if x.parse::<f64>().is_ok_and(|f| f.is_finite()) { return Err(format!("plink_fast: --{name} {x}: only a whole number, 0 or more, is available here.")); }
            Ok(stop(8, format!("Invalid --from-bp/-kb/-mb argument '{x}'.")))
        }
        _ => Ok(stop(8, format!("--{name} only accepts 1 argument."))),
    }
}

fn threads_of(v: Option<&Vec<String>>) -> Result<usize, Stop> {
    let all = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    match v.map(|v| v.as_slice()) {
        None => Ok(all),
        Some([]) => stop(8, "Missing --threads argument.".into()),
        Some([t]) => match t.parse::<usize>() { Ok(n) if n >= 1 => Ok(n), _ => stop(8, format!("Invalid --threads argument '{t}'.")) },
        Some(_) => stop(8, "--threads only accepts 1 argument.".into()),
    }
}

/// Is this plink2's command line (one of its LD flags is there)?
pub fn is_plink2_line(argv: &[String]) -> bool {
    argv.iter().any(|a| { let n = a.trim_start_matches('-'); a.starts_with('-') && matches!(n, "r-unphased" | "r2-unphased" | "r-phased" | "r2-phased") })
}

/// `plink2 --bfile P [--maf M] [--extract F...] [--chr C [--from-bp A] [--to-bp B]]
/// --r-unphased square bin4 ref-based --out O`.
pub fn plink2_line(argv: &[String]) -> Result<ExitCode, String> {
    const KNOWN: [&str; 11] = ["bfile", "chr", "extract", "force-intersect", "from-bp", "maf", "out", "plain", "r-unphased", "threads", "to-bp"];
    let early = |s: Stop| -> Result<ExitCode, String> { if s.status == 2 { Err(s.msg) } else { eprintln!("{}", s.msg); Ok(ExitCode::from(s.status)) } };
    if !is_flag(&argv[0]) { return early(Stop { status: 8, msg: "Error: First argument must be a flag.".into() }); }
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    let mut i = 0;
    while i < argv.len() {
        let name = argv[i].strip_prefix("--").unwrap_or_else(|| &argv[i][1..]).to_string();
        if !KNOWN.contains(&name.as_str()) { return Err(match name.as_str() {
            "r2-unphased" | "r-phased" | "r2-phased" => format!("plink_fast: of plink2's LD reports only --r-unphased is available here, not --{name}."),
            _ => format!("plink_fast: the option --{name} is not available here with --r-unphased (plink_fast --help lists what is)."),
        }); }
        let mut vals = Vec::new();
        i += 1;
        while i < argv.len() && !is_flag(&argv[i]) { vals.push(argv[i].clone()); i += 1; }
        if map.insert(name.clone(), vals).is_some() { return early(Stop { status: 8, msg: format!("Error: Duplicate --{name} flag.") }); }
    }
    macro_rules! take { ($e:expr) => { match $e { Ok(v) => v, Err(s) => return early(s) } }; }
    let out = match map.get("out").map(|v| v.as_slice()) {
        None => "plink2".to_string(),
        Some([o]) => o.clone(),
        Some([]) => return early(Stop { status: 8, msg: "Error: Missing --out argument.".into() }),
        Some(_) => return early(Stop { status: 8, msg: "Error: --out only accepts 1 argument.".into() }),
    };
    let bfile = match map.get("bfile").map(|v| v.as_slice()) {
        None => return early(Stop { status: 8, msg: "Error: No input dataset.".into() }),
        Some([]) => return early(Stop { status: 8, msg: "Error: Missing --bfile argument.".into() }),
        Some([b]) => b.clone(),
        Some([_, m]) if m == "vzs" => return Err("plink_fast: a compressed variant file (--bfile ... vzs) is not read here.".into()),
        Some(_) => return early(Stop { status: 8, msg: "Error: Invalid --bfile argument sequence.".into() }),
    };
    let mut f = Filter::default();
    if let Some(v) = map.get("chr") { f.chrs = Some(take!(parse_chr(v)?)); }
    if let Some(v) = map.get("from-bp") { f.from_bp = Some(take!(parse_bp("from-bp", v)?)); }
    if let Some(v) = map.get("to-bp") { f.to_bp = Some(take!(parse_bp("to-bp", v)?)); }
    if let Some(v) = map.get("maf") { f.maf = Some(take!(parse_maf(v)?)); }
    if map.get("plain").is_some_and(|v| !v.is_empty()) { return Err("plink_fast: --plain takes no parameter.".into()); }
    let plain = map.contains_key("plain");
    let threads = take!(threads_of(map.get("threads")));
    // the modifiers of --r-unphased
    let (mut shape, mut enc, mut ref_based) = (None, None, false);
    for m in map.get("r-unphased").map_or(&[][..], |v| v.as_slice()) {
        match m.as_str() {
            "square" | "square0" | "triangle" => {
                if shape.is_some() { return early(Stop { status: 8, msg: "Error: Multiple --r-unphased shape modifiers.".into() }); }
                shape = Some(match m.as_str() { "square" => Shape::Square, "square0" => Shape::Square0, _ => Shape::Triangle });
            }
            "bin" | "bin4" | "zs" => {
                if enc.is_some() { return early(Stop { status: 8, msg: "Error: Multiple --r-unphased encoding modifiers.".into() }); }
                enc = Some(m.as_str());
            }
            "ref-based" => ref_based = true,
            "yes-really" | "allow-ambiguous-allele" => {}
            "inter-chr" => return Err("plink_fast: of --r-unphased only the matrix is available here, not the table (inter-chr).".into()),
            x if x.starts_with("cols=") => return Err("plink_fast: of --r-unphased only the matrix is available here, not the table (cols=).".into()),
            x => return early(Stop { status: 8, msg: format!("Error: Invalid --r-unphased argument '{x}'.") }),
        }
    }
    let doubles = match enc {
        Some("bin4") => false,
        Some("bin") => true,
        Some(_) => return Err("plink_fast: of --r-unphased only the binary matrices (bin4, bin) are available here, not the compressed text (zs).".into()),
        None if shape.is_some() => return Err("plink_fast: of --r-unphased only the binary matrices (bin4, bin) are available here, not the text matrix.".into()),
        None => return Err("plink_fast: of --r-unphased only the matrix is available here (--r-unphased square bin4 ref-based), not the table of pairs.".into()),
    };
    if !ref_based { return Err("plink_fast: --r-unphased is available with ref-based only (the sign of a correlation then follows the alleles of the .bim file, not which is rarer).".into()); }
    let shape = shape.unwrap_or(Shape::Square);
    // plink2's checks of the command line that need two options
    if (f.from_bp.is_some() || f.to_bp.is_some()) && f.chrs.as_ref().is_none_or(|c| c.iter().collect::<HashSet<_>>().len() != 1) {
        return early(Stop { status: 8, msg: "Error: --from-bp/-kb/-mb and --to-bp/-kb/-mb must be used with --chr, and only one chromosome.".into() });
    }
    if let (Some(a), Some(b)) = (f.from_bp, f.to_bp) { if b < a { return early(Stop { status: 8, msg: "Error: --to-bp/-kb/-mb argument is smaller than --from-bp/-kb/-mb argument.".into() }); } }
    if let Some(files) = map.get("extract") {
        if files.is_empty() { return early(Stop { status: 8, msg: "Error: Missing --extract argument.".into() }); }
        if files.len() > 1 && matches!(files[0].as_str(), "bed0" | "bed1" | "range" | "intersect") { return Err(format!("plink_fast: of --extract only lists of variant names are available here (not '{}').", files[0])); }
        if let Some(x) = files.iter().find(|x| !std::path::Path::new(x.as_str()).exists()) { return early(Stop { status: 3, msg: format!("Error: --extract: {x} does not exist.") }); }
    }
    if map.contains_key("extract") && (f.from_bp.is_some() || f.to_bp.is_some()) && !map.contains_key("force-intersect") {
        return early(Stop { status: 8, msg: "Error: Multiple variant inclusion filters specified (--extract, --from-bp/--to-bp). Add --force-intersect if you really want the intersection of these sets.".into() });
    }
    if map.get("force-intersect").is_some_and(|v| !v.is_empty()) { return early(Stop { status: 8, msg: "Error: --force-intersect doesn't accept arguments.".into() }); }
    let extract_files = map.get("extract").cloned();
    // from here on there is a log
    let mut log: Vec<String> = vec![format!("plink_fast {}: {BANNER}", env!("CARGO_PKG_VERSION"))];
    let pool = pool(if plain { 1 } else { threads })?;
    let result = pool.install(|| -> Result<(), Stop> {
        let fs = Fileset::open(&bfile)?;
        log.push(format!("{} sample{} ({} founder{}) loaded from {}.fam.", fs.n_samples(), if fs.n_samples() == 1 { "" } else { "s" }, fs.n_founders(), if fs.n_founders() == 1 { "" } else { "s" }, fs.prefix));
        // plink2 reads the lists of --extract after it has opened the genotype file
        if let Some(files) = &extract_files { f.extract = Some(std::sync::Arc::new(read_extract(files))); }
        let mut counts = Counts::default();
        let sel = fs.select(&f, &mut counts);
        if sel.as_ref().map_or_else(|s| s.status == 13, |_| true) { count_lines(&fs, &counts, &mut log); }
        let sel = sel?;
        log.push(format!("{} variant{} remaining after main filters.", sel.n, if sel.n == 1 { "" } else { "s" }));
        let name = format!("{out}.unphased.vcor1.bin");
        write(&format!("{name}.vars"), &sel.ids)?;
        log.push(format!("--r-unphased: Variant IDs written to {name}.vars ."));
        write(&name, &matrix_bytes(&sel, shape, doubles, plain))?;
        log.push(format!("--r-unphased: Matrix written to {name} ."));
        Ok(())
    });
    let status = match result { Ok(()) => 0, Err(s) => { log.push(s.msg); s.status } };
    for l in &log { eprintln!("{l}"); }
    let mut text = log.join("\n"); text.push('\n');
    if let Err(s) = write(&format!("{out}.log"), text.as_bytes()) { eprintln!("{}", s.msg); return Ok(ExitCode::from(5)); }
    Ok(ExitCode::from(status))
}

/// One region of the table of `ld`.
struct Region { id: String, chr_text: String, chr: Option<u32>, start: u64, end: u64 }

fn read_regions(path: &str) -> Result<Vec<Region>, String> {
    let text = String::from_utf8(std::fs::read(path).map_err(|e| format!("plink_fast: {path}: {e}"))?).map_err(|_| format!("plink_fast: {path} is not UTF-8 text"))?;
    let mut lines = text.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l));
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |name: &str| header.iter().position(|h| *h == name).ok_or(format!("plink_fast: {path} has no column '{name}' (needed: region_id, chr, start, end; tab-separated)"));
    let (ci, cc, cs, ce) = (col("region_id")?, col("chr")?, col("start")?, col("end")?);
    let mut out: Vec<Region> = Vec::new();
    let mut seen = HashSet::new();
    for (n, line) in lines.enumerate() {
        if line.is_empty() { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        let at = format!("plink_fast: {path}, line {}", n + 2);
        if f.len() != header.len() { return Err(format!("{at}: {} fields, the header has {}", f.len(), header.len())); }
        let id = f[ci];
        if id.is_empty() || id.starts_with('.') || id.bytes().any(|b| b <= b' ' || b == b'/' || b == b'\\' || b == b':') { return Err(format!("{at}: the region_id '{id}' cannot be part of a file name")); }
        if !seen.insert(id.to_string()) { return Err(format!("{at}: the region_id '{id}' is there twice")); }
        let num = |what: &str, s: &str| s.parse::<u64>().map_err(|_| format!("{at}: {what} '{s}' is not a whole number, 0 or more"));
        let (start, end) = (num("start", f[cs])?, num("end", f[ce])?);
        if end < start { return Err(format!("{at}: end {end} is smaller than start {start}")); }
        let mut none = HashMap::new();
        let chr = chr_key(f[cc].as_bytes(), &mut none).filter(|&k| is_autosome(k));
        out.push(Region { id: id.to_string(), chr_text: f[cc].to_string(), chr, start, end });
    }
    Ok(out)
}

struct Done { status: u8, window: usize, kept: usize, seconds: f64, message: String }

/// `plink_fast ld`: for every region of a table the files plink2 writes for
/// `--chr C --from-bp START --to-bp END [--maf M] --r-unphased square bin4 ref-based`,
/// the panel read once.
pub fn ld_many(argv: &[String]) -> Result<ExitCode, String> {
    const KNOWN: [&str; 7] = ["bfile", "regions", "out", "maf", "extract", "threads", "plain"];
    let mut map: HashMap<String, Vec<String>> = HashMap::new();
    let mut i = 0;
    while i < argv.len() {
        let Some(name) = argv[i].strip_prefix("--") else { return Err(format!("plink_fast: unexpected argument '{}'.", argv[i])) };
        if !KNOWN.contains(&name) { return Err(format!("plink_fast: the option --{name} is not available here (plink_fast --help lists what is).")); }
        let mut vals = Vec::new();
        i += 1;
        while i < argv.len() && !is_flag(&argv[i]) { vals.push(argv[i].clone()); i += 1; }
        if map.insert(name.to_string(), vals).is_some() { return Err(format!("plink_fast: --{name} is given twice.")); }
    }
    let one = |k: &str, what: &str| -> Result<&str, String> {
        match map.get(k).map(|v| v.as_slice()) { Some([x]) => Ok(x.as_str()), _ => Err(format!("plink_fast: --{k} is needed, with one value ({what}).")) }
    };
    let bfile = one("bfile", "a PLINK 1 binary fileset; {chr} in it for one fileset per chromosome")?;
    let table = one("regions", "a table with the columns region_id, chr, start, end")?;
    let out = one("out", "the prefix of what is written")?;
    fn own<T>(r: Result<T, Stop>) -> Result<T, String> { r.map_err(|s| format!("plink_fast: {}", s.msg.trim_start_matches("Error: ").trim_start_matches("plink_fast: "))) }
    let maf = match map.get("maf") { None => None, Some(v) => Some(own(parse_maf(v)?)?) };
    if map.get("plain").is_some_and(|v| !v.is_empty()) { return Err("plink_fast: --plain takes no parameter.".into()); }
    let plain = map.contains_key("plain");
    let threads = own(threads_of(map.get("threads")))?;
    let extract = match map.get("extract") {
        None => None,
        Some(files) if files.is_empty() => return Err("plink_fast: --extract needs a file.".into()),
        Some(files) => Some(std::sync::Arc::new(Ok(own(read_extract(files))?))),
    };
    let regions = read_regions(table)?;
    let pool = pool(if plain { 1 } else { threads })?;
    let per_chr = bfile.contains("{chr}");
    let dir = format!("{out}.ld");
    std::fs::create_dir_all(&dir).map_err(|e| format!("plink_fast: {dir}: {e}"))?;
    let done: Vec<Done> = pool.install(|| {
        // the panel, or the panels of the chromosomes that the regions name, read once
        let mut sets: HashMap<u32, Result<Fileset, Stop>> = HashMap::new();
        if per_chr {
            let mut chrs: Vec<u32> = regions.iter().filter_map(|r| r.chr).collect();
            chrs.sort_unstable(); chrs.dedup();
            let loaded: Vec<(u32, Result<Fileset, Stop>)> = chrs.par_iter().map(|&c| (c, Fileset::open(&bfile.replace("{chr}", &c.to_string())))).collect();
            sets.extend(loaded);
        } else {
            sets.insert(0, Fileset::open(bfile));
        }
        let run = |r: &Region| -> Done {
            let t0 = std::time::Instant::now();
            let mut counts = Counts::default();
            let res = (|| -> Result<(), Stop> {
                let Some(chr) = r.chr else { return refuse(format!("chromosome '{}': only the autosomes 1 to 22 are available here.", r.chr_text)) };
                let fs = match &sets[&if per_chr { chr } else { 0 }] { Ok(fs) => fs, Err(s) => return Err(s.clone()) };
                let f = Filter { chrs: Some(vec![chr]), from_bp: Some(r.start), to_bp: Some(r.end), extract: extract.clone(), maf };
                let sel = fs.select(&f, &mut counts)?;
                let name = format!("{dir}/{}.unphased.vcor1.bin", r.id);
                write(&format!("{name}.vars"), &sel.ids)?;
                write(&name, &matrix_bytes(&sel, Shape::Square, false, plain))
            })();
            let (status, message) = match res { Ok(()) => (0, String::new()), Err(s) => (s.status, s.msg) };
            Done { status, window: counts.after_extract.unwrap_or(counts.window), kept: counts.kept, seconds: t0.elapsed().as_secs_f64(), message }
        };
        // large regions one after the other (each on all threads), the others side by side:
        // a matrix of p variants needs about 8 bytes x p^2 while it is made
        const LARGE: u64 = 4000;
        let size = |r: &Region| -> u64 {
            let Some(chr) = r.chr else { return 0 };
            let Some(Ok(fs)) = sets.get(&if per_chr { chr } else { 0 }) else { return 0 };
            fs.blocks.iter().filter(|b| b.chr == chr).map(|b| {
                let v = &fs.vars[b.lo..b.hi];
                if b.sorted && !b.negative { (v.partition_point(|x| (x.pos as u64) <= r.end) - v.partition_point(|x| (x.pos as u64) < r.start)) as u64 } else { v.len() as u64 }
            }).sum()
        };
        let large: Vec<bool> = regions.iter().map(|r| size(r) > LARGE).collect();
        let mut done: Vec<Option<Done>> = regions.par_iter().zip(&large).map(|(r, &l)| if l { None } else { Some(run(r)) }).collect();
        for (k, r) in regions.iter().enumerate() { if done[k].is_none() { done[k] = Some(run(r)); } }
        done.into_iter().map(|d| d.unwrap()).collect()
    });
    let mut table_out = String::from("region_id\tchr\tstart\tend\tstatus\tn_window\tn_variants\tseconds\tmessage\n");
    let mut stopped = 0;
    for (r, d) in regions.iter().zip(&done) {
        if d.status != 0 { stopped += 1; }
        table_out.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\n", r.id, r.chr_text, r.start, r.end, d.status, d.window, d.kept, d.seconds, d.message));
    }
    write(&format!("{out}.regions.tsv"), table_out.as_bytes()).map_err(|s| format!("plink_fast: {}", s.msg))?;
    eprintln!("plink_fast ld: {} regions, {} with a matrix; plink2 stops on {stopped}. Written: {out}.regions.tsv and the matrices in {dir}/", regions.len(), regions.len() - stopped);
    Ok(if stopped == 0 { ExitCode::SUCCESS } else { ExitCode::from(1) })
}
