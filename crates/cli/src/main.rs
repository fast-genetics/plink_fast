// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! The program: PLINK 1.9's command line for `--clump` and `--r square`, and `clump`, one
//! clumping per trait of a table with the panel read once.
use fast_plink_ld::clump::{founders_line, load_log, pass_line, plink_clump_fast, plink_clump_ordered, ClumpResult};
use fast_plink_ld::clump_opts::{file_names, parse_flags, plink_clump_opts, plink_clump_opts_v2, ClumpFile, ClumpOptions};
use fast_plink_ld::prune::{self, PruneParams};
use fast_plink_ld::{par, plink_r_square_with_v2, Panel, Run, Stop};
use std::collections::HashMap;
use std::process::ExitCode;

mod ld2;
mod ldtab;

const HELP: &str = "\
plink_fast: LD work on a reference panel as PLINK 1.9 (v1.90b7.2) does it

One run, PLINK's command line (the same files, byte for byte):
  plink_fast --bfile PANEL --clump FILE [--clump-p1 0.0001] [--clump-r2 0.5] [--clump-kb 250] --out PREFIX
      writes PREFIX.clumped and PREFIX.log
      FILE may be several files (a.txt,b.txt or a.txt b.txt): one clumping of all their lines
      --clump-p2 0.01                 the threshold of the SP2 column
      --keep-allele-order             use the .bim allele order for clumping and reports
      --clump-field P [NAME ...]      the names of the p-value column, the first found wins
      --clump-snp-field SNP [NAME ...]  the same for the column of variant names
      --clump-index-first             index variants from the first file only
      --clump-replicate               only clumps with members from two files
      --clump-allow-overlap           a variant may be in several clumps
      --clump-verbose                 the long report, one block per clump
      --clump-best                    also PREFIX.clumped.best, the best proxy of each index variant
      --clump-annotate A,B            columns copied into the verbose report and the .best file
      (--clump-range and --clump-range-border are not available)
  plink_fast --bfile PANEL --extract FILE --r square --keep-allele-order --out PREFIX
      writes PREFIX.ld and PREFIX.log
  plink_fast --bfile PANEL --indep-pairwise WINDOW['kb'] STEP R2 [--extract FILE] [--keep-allele-order] --out PREFIX
  plink_fast --bfile PANEL --indep-pairphase WINDOW['kb'] STEP R2 [--extract FILE] [--keep-allele-order] --out PREFIX
      writes PREFIX.prune.in, PREFIX.prune.out and PREFIX.log
  plink_fast --bfile PANEL [--extract FILE] [--keep-allele-order] --r|--r2 square|square0|triangle [spaces|bin|bin4] --out PREFIX
      the LD matrix: PREFIX.ld, or PREFIX.ld.bin with bin and bin4
  plink_fast --bfile PANEL [--extract FILE] [--keep-allele-order] --r|--r2 [inter-chr] [with-freqs] [in-phase]
             [d|dprime|dprime-signed] [yes-really] [--ld-window N] [--ld-window-kb X] [--ld-window-cm X]
             [--ld-window-r2 X] [--ld-snp ID | --ld-snps ID... | --ld-snp-list FILE] --out PREFIX
      the LD table: PREFIX.ld (the modifiers follow --r or --r2 directly; 'gz' is not available)
  plink_fast --bfile PANEL [--extract FILE] [--keep-allele-order] --ld ID1 ID2 [hwe-midp] --out PREFIX
      the haplotype frequencies of two variants, in PREFIX.log

Many traits in one run, the panel read once:
  plink_fast clump --bfile PANEL --in TABLE --out PREFIX [--clump-p1 X] [--clump-p2 X] [--clump-r2 X] [--clump-kb X]
      TABLE: tab-separated with a header; one clumping per value of the column id.
      --id-col id  --snp-col rsid  --p-col pval     the column names, each required once
      --plink-files DIR     also DIR/<id>.clumped, PLINK's own file for every trait
      writes PREFIX.clumped.tsv (id and the columns of PLINK's .clumped file) and
      PREFIX.traits.tsv (id, rows, PLINK's exit status, clumps, message)

The LD matrix of plink2 (v2.0.0-b.1.4), plink2's command line (the same files, byte for byte):
  plink_fast --bfile PANEL [--maf M] [--extract FILE...] [--chr C [--from-bp A] [--to-bp B]]
             --r-unphased square bin4 ref-based --out PREFIX
      writes PREFIX.unphased.vcor1.bin (floats, by rows), PREFIX.unphased.vcor1.bin.vars
      (the names of its variants) and PREFIX.log (a log of this program, not plink2's)
      also: square0 or triangle for square; bin (doubles) for bin4; --extract together
      with --from-bp or --to-bp needs --force-intersect, as in plink2

The same matrix for many regions, the panel read once:
  plink_fast ld --bfile PANEL --regions TABLE --out PREFIX [--maf M] [--extract FILE...]
      TABLE: tab-separated with a header and the columns region_id, chr, start, end
      (positions from 1, both ends in the region). {chr} in PANEL: one fileset per chromosome.
      writes PREFIX.ld/<region_id>.unphased.vcor1.bin and .vars, what plink2 writes with
      --chr CHR --from-bp START --to-bp END, and PREFIX.regions.tsv (region, plink2's exit
      status, variants in the window, variants of the matrix, seconds, message)

Everywhere:
  --threads N    threads (default: all; nothing that is written depends on N)
  --plain        one thread and PLINK's own steps, none of the shortcuts (the same files)

  plink_fast selftest | version | --help

PREFIX.log holds PLINK's log after its list of options, without the lines that depend on
the machine or the clock and those of steps that are not made here (the .nosex file, allele
frequencies and genotyping rate over all genotypes, the reading of phenotypes).
Exit status: PLINK's (0 done, 2 to 12 as PLINK stops); 2 for an option that is not available;
clump: 0, or 1 when PLINK stops on some trait (see PREFIX.traits.tsv).
With --r-unphased: plink2's (0 done, 3 a file that is not there, 6 a malformed file, 7 input
that does not fit, 8 a bad command line, 13 no variant left). ld: 0, or 1 when plink2 stops
on some region (see PREFIX.regions.tsv).
An option of PLINK that is not listed here stops the program: nothing is ignored.
";

struct Args { map: HashMap<String, Vec<String>> }
impl Args {
    /// PLINK's rule: a token starting with "--" (or a single "-" followed by a letter) is a
    /// flag, what follows up to the next flag are its parameters.
    fn parse(argv: &[String], known: &[(&str, usize, usize)]) -> Result<Args, String> {
        let mut map: HashMap<String, Vec<String>> = HashMap::new();
        let mut i = 0;
        while i < argv.len() {
            let a = &argv[i];
            let Some(name) = a.strip_prefix("--") else { return Err(format!("Error: Unexpected argument '{a}'.")) };
            let Some(&(_, lo, hi)) = known.iter().find(|k| k.0 == name) else {
                return Err(format!("plink_fast: the option --{name} is not available here (plink_fast --help lists what is)."));
            };
            if map.contains_key(name) { return Err(format!("Error: Duplicate --{name} flag.")); }
            let mut vals = Vec::new();
            i += 1;
            while i < argv.len() && !is_flag(&argv[i]) { vals.push(argv[i].clone()); i += 1; }
            if vals.len() < lo || vals.len() > hi {
                return Err(format!("Error: --{name} requires {} parameter{}.", if lo == hi { lo.to_string() } else { format!("{lo} to {hi}") }, if hi == 1 { "" } else { "s" }));
            }
            map.insert(name.to_string(), vals);
        }
        Ok(Args { map })
    }
    fn has(&self, k: &str) -> bool { self.map.contains_key(k) }
    fn one(&self, k: &str) -> Option<&str> { self.map.get(k).and_then(|v| v.first()).map(|s| s.as_str()) }
    fn or<'a>(&'a self, k: &str, d: &'a str) -> &'a str { self.one(k).unwrap_or(d) }
    fn run(&self) -> Result<Run, String> {
        let all = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
        let threads = match self.one("threads") {
            None => all,
            Some(t) => match t.parse::<usize>() { Ok(n) if n >= 1 => n, _ => return Err(format!("Error: Invalid --threads parameter '{t}'.")) },
        };
        Ok(Run::new(threads, self.has("plain")))
    }
}
fn is_flag(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() >= 2 && b[0] == b'-' && (b[1] == b'-' || b[1].is_ascii_alphabetic())
}

fn write(path: &str, bytes: &[u8]) -> Result<(), String> {
    if let Some(dir) = std::path::Path::new(path).parent() { if !dir.as_os_str().is_empty() { std::fs::create_dir_all(dir).map_err(|e| format!("Error: Failed to create {}: {e}", dir.display()))?; } }
    std::fs::write(path, bytes).map_err(|e| format!("Error: Failed to write {path}: {e}"))
}
fn log_bytes(lines: &[String]) -> Vec<u8> { let mut s = lines.join("\n"); if !s.is_empty() { s.push('\n'); } s.into_bytes() }
fn status_code(status: i32) -> ExitCode { if status == -1 { ExitCode::from(2) } else { ExitCode::from(status.clamp(0, 255) as u8) } }

/// The log on standard error and in PREFIX.log, and PLINK's exit status.
fn finish(out: &str, log: &[String], status: i32) -> Result<ExitCode, String> {
    for l in log { eprintln!("{l}"); }
    write(&format!("{out}.log"), &log_bytes(log))?;
    Ok(status_code(status))
}

const COMMON: [(&str, usize, usize); 4] = [("bfile", 1, 1), ("out", 1, 1), ("threads", 1, 1), ("plain", 0, 0)];
const CLUMP_OPTS: [(&str, usize, usize); 4] = [("clump-p1", 1, 1), ("clump-r2", 1, 1), ("clump-kb", 1, 1), ("clump-p2", 1, 1)];

const MORE: &str = "For more information, try \"plink --help <flag name>\" or \"plink --help | more\".";

/// A stop of PLINK's command-line reader, with PLINK's status 5: before PLINK opens its log
/// (`out` None: an option given twice, a wrong `--out`) or after.
fn usage_stop(out: Option<&str>, lines: &[String]) -> Result<ExitCode, String> {
    for l in lines { eprintln!("{l}"); }
    if let Some(out) = out { write(&format!("{out}.log"), &log_bytes(lines))?; }
    Ok(ExitCode::from(5))
}

/// PLINK's command line: every token that starts with "-" and a letter or a second "-" is a
/// flag, what follows up to the next flag are its parameters. PLINK looks for a flag given
/// twice first, then reads `--out`, opens its log, and reads the flags in alphabetical order.
fn plink_flags(argv: &[String]) -> Result<Result<HashMap<String, Vec<String>>, ExitCode>, String> {
    const KNOWN: [&str; 33] = ["bfile", "clump", "clump-kb", "clump-p1", "clump-r2", "extract", "indep-pairphase", "indep-pairwise", "keep-allele-order", "ld", "ld-snp", "ld-snp-list", "ld-snps", "ld-window", "ld-window-cm", "ld-window-kb", "ld-window-r2", "out", "plain", "r", "r2", "threads",
        "clump-allow-overlap", "clump-annotate", "clump-best", "clump-field", "clump-index-first", "clump-p2", "clump-range", "clump-range-border", "clump-replicate", "clump-snp-field", "clump-verbose"];
    if !is_flag(&argv[0]) { return usage_stop(None, &["Error: First parameter must be a flag.".into(), MORE.into()]).map(Err); }
    let mut flags: Vec<(String, Vec<String>)> = Vec::new();
    let mut i = 0;
    while i < argv.len() {
        let name = argv[i].strip_prefix("--").unwrap_or_else(|| &argv[i][1..]).to_string();
        if name == "indep" { return Err("plink_fast: --indep (pruning by the variance inflation factor) is not available here; --indep-pairwise and --indep-pairphase are.".into()); }
        if !KNOWN.contains(&name.as_str()) { return Err(format!("plink_fast: the option --{name} is not available here (plink_fast --help lists what is).")); }
        let mut vals = Vec::new();
        i += 1;
        while i < argv.len() && !is_flag(&argv[i]) { vals.push(argv[i].clone()); i += 1; }
        flags.push((name, vals));
    }
    let mut names: Vec<&str> = flags.iter().map(|f| f.0.as_str()).collect();
    names.sort_unstable();
    if let Some(w) = names.windows(2).find(|w| w[0] == w[1]) { return usage_stop(None, &[format!("Error: Duplicate --{} flag.", w[0])]).map(Err); }
    let map: HashMap<String, Vec<String>> = flags.into_iter().collect();
    match map.get("out").map(|v| v.len()) {
        Some(0) => return usage_stop(None, &["Error: Missing --out parameter.".into(), MORE.into()]).map(Err),
        Some(n) if n > 1 => return usage_stop(None, &["Error: --out only accepts 1 parameter.".into(), MORE.into()]).map(Err),
        _ => {}
    }
    Ok(Ok(map))
}

/// `plink --bfile P --clump F ... --out O`, `plink --bfile P --extract F --r square --out O` and
/// `plink --bfile P --indep-pairwise W S T --out O`.
fn plink_line(argv: &[String]) -> Result<ExitCode, String> {
    let map = match plink_flags(argv)? { Ok(m) => m, Err(code) => return Ok(code) };
    let a = Args { map };
    let out = a.or("out", "plink");
    let stop5 = |msg: String| usage_stop(Some(out), &[msg, MORE.into()]);
    let count = |k: &str| a.map.get(k).map(|v| v.len());
    // the flags in PLINK's order, the alphabetical one
    if count("bfile") > Some(1) { return stop5("Error: --bfile accepts at most 1 parameter.".into()); }
    // the --clump... flags, with PLINK's messages in its order
    let clump_opts = match parse_flags(&a.map) { Ok(o) => o, Err(stop) => return finish(out, &stop.log, stop.status) };
    if count("extract") == Some(0) { return stop5("Error: Missing --extract parameter.".into()); }
    if count("extract") > Some(2) { return stop5("Error: --extract accepts at most 2 parameters.".into()); }
    // two parameters are PLINK's '--extract range FILE' ('range' first or second), which is
    // not ported and refused further down; any other pair is PLINK's own error
    if count("extract") == Some(2) && !a.map["extract"].iter().any(|v| v == "range") { return stop5("Error: Invalid --extract parameter sequence.".into()); }
    // --indep-pairphase, then --indep-pairwise; what PLINK logs while it reads them stays in
    // front of a later stop
    let mut prune: Option<(PruneParams, Vec<String>)> = None;
    for flag in ["indep-pairphase", "indep-pairwise"] {
        let Some(vals) = a.map.get(flag) else { continue };
        if prune.is_some() { return usage_stop(Some(out), &["Error: Conflicting --indep... commands.".to_string()]); }
        match prune::parse_params(flag, vals) {
            Ok(p) => prune = Some(p),
            Err(stop) if stop.status == -1 => return Err(stop.log.join("\n")),
            Err(stop) => return finish(out, &stop.log, stop.status),
        }
    }
    let said: Vec<String> = prune.as_ref().map(|p| p.1.clone()).unwrap_or_default();
    let stop5 = |msg: String| usage_stop(Some(out), &said.iter().cloned().chain([msg, MORE.into()]).collect::<Vec<_>>());
    if count("keep-allele-order") > Some(0) { return stop5("Error: --keep-allele-order doesn't accept parameters.".into()); }
    // --ld, --r, --r2 and what goes with them (ldtab.rs); the one line released before them
    // keeps its own path
    let released_r = a.map.get("r").is_some_and(|v| v == &["square"]) && a.has("keep-allele-order") && a.has("extract")
        && !["ld", "ld-snp", "ld-snp-list", "ld-snps", "ld-window", "ld-window-cm", "ld-window-kb", "ld-window-r2", "r2"].iter().any(|k| a.has(k));
    let mut ld_cli = ldtab::LdCli::default();
    let ld_stop = |e: ldtab::Exit| match e { ldtab::Exit::Usage(lines) => usage_stop(Some(out), &lines), ldtab::Exit::Refuse(m) => Err(m) };
    if !released_r { if let Err(e) = ld_cli.stage_l(&a.map) { return ld_stop(e); } }
    if count("plain") > Some(0) { return Err("plink_fast: --plain takes no parameter.".into()); }
    if !released_r { if let Err(e) = ld_cli.stage_r(&a.map) { return ld_stop(e); } }
    let all = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    let threads = match a.map.get("threads").map(|v| v.as_slice()) {
        None => all,
        Some([]) => return stop5("Error: Missing --threads parameter.".into()),
        Some([t]) => match t.parse::<usize>() { Ok(n) if n >= 1 => n, _ => return stop5(format!("Error: Invalid --threads parameter '{t}'.")) },
        Some(_) => return stop5("Error: --threads only accepts 1 parameter.".into()),
    };
    let run = Run::new(threads, a.has("plain"));
    if !released_r { if let Err(e) = ld_cli.post() { return ld_stop(e); } }
    if !a.has("bfile") { return stop5("Error: No input dataset.".into()); }
    // what PLINK takes and this program does not
    if count("extract") > Some(1) { return Err("plink_fast: '--extract range FILE' is not available here; of --extract only '--extract FILE' is.".into()); }
    if prune.is_some() && (a.has("clump") || a.has("r") || a.has("r2") || a.has("ld")) { return Err("plink_fast: --indep-pairwise or --indep-pairphase together with --clump, --r, --r2 or --ld is not available here; make two runs.".into()); }
    if !released_r && ld_cli.wanted() {
        if a.has("clump") { return Err("plink_fast: --clump together with --r, --r2 or --ld in one run is not available here; make two runs.".into()); }
        let bfile = a.or("bfile", "plink");
        let job = ld_cli.job(bfile, a.one("extract"), a.has("keep-allele-order"))?;
        let panel = Panel::open_with(bfile, run);
        let r = fast_plink_ld::ldrep::plink_ld_v2(panel.as_ref(), &job, out, run);
        if r.status == -1 { return Err(r.log.last().cloned().unwrap_or_default()); }
        for l in &r.log { eprintln!("{l}"); }
        write(&format!("{out}.log"), &log_bytes(&r.log))?;
        if let Some((ext, bytes)) = &r.file { write(&format!("{out}.{ext}"), bytes)?; }
        return Ok(status_code(r.status));
    }
    let bfile = a.or("bfile", "plink");
    let panel = Panel::open_with(bfile, run);
    // a file that cannot be read: PLINK reads its command line, loads the fileset, and only
    // then opens the file; a directory opens, and the first read of it fails
    let unreadable = |file: &str, before: &dyn Fn(&Panel) -> Vec<String>| -> Stop {
        match panel.as_ref() {
            Err(stop) => stop.clone(),
            Ok(p) => {
                let mut log = before(p);
                if std::path::Path::new(file).is_dir() { log.push("Error: File read failure.".into()); Stop { status: 7, log } }
                else { log.push(format!("Error: Failed to open {file}.")); Stop { status: 2, log } }
            }
        }
    };
    if let Some((params, warnings)) = &prune {
        let ids = match a.one("extract") {
            None => None,
            Some(file) => match std::fs::read(file) {
                Ok(ids) => Some(ids),
                Err(_) => {
                    let stop = unreadable(file, &|p| load_log(p));
                    // a fileset this program refuses says so alone
                    let log: Vec<String> = if stop.status == -1 { stop.log } else { warnings.iter().cloned().chain(stop.log).collect() };
                    return finish(out, &log, stop.status);
                }
            },
        };
        let r = prune::plink_indep(panel.as_ref(), ids.as_deref(), a.has("keep-allele-order"), params, warnings, out, run);
        for l in &r.log { eprintln!("{l}"); }
        write(&format!("{out}.log"), &log_bytes(&r.log))?;
        if let Some(f) = &r.prune_in { write(&format!("{out}.prune.in"), f)?; }
        if let Some(f) = &r.prune_out { write(&format!("{out}.prune.out"), f)?; }
        return Ok(status_code(r.status));
    }
    match (a.one("clump"), released_r) {
        (Some(file), false) => {
            if a.has("extract") { return Err("plink_fast: --extract together with --clump is not available here.".into()); }
            // several files or an option beyond the first three: the routines of clump_opts
            let plain_clump = a.map["clump"].len() == 1 && !file.contains(',') && a.map.keys().all(|k| !k.starts_with("clump-") || matches!(k.as_str(), "clump-kb" | "clump-p1" | "clump-r2"));
            let keep_allele_order = a.has("keep-allele-order");
            if !plain_clump || keep_allele_order {
                let (opts, notes) = clump_opts.ok_or("plink_fast: --clump without its options")?;
                return clump_with_options(&a.map["clump"], &opts, &notes, panel.as_ref(), out, keep_allele_order, run);
            }
            let (kb, p1, r2) = (a.or("clump-kb", "250"), a.or("clump-p1", "0.0001"), a.or("clump-r2", "0.5"));
            let Ok(input) = std::fs::read(file) else {
                let stop = unreadable(file, &|p| { let mut log = load_log(p); log.extend(founders_line(p)); log.extend(pass_line(p.len(), p)); log });
                return finish(out, &stop.log, stop.status);
            };
            let r = fast_plink_ld::plink_clump_with(panel.as_ref(), &input, file, out, kb, p1, r2, run, None);
            for l in &r.log { eprintln!("{l}"); }
            write(&format!("{out}.log"), &log_bytes(&r.log))?;
            if let Some(c) = &r.clumped { write(&format!("{out}.clumped"), c)?; }
            Ok(status_code(r.status))
        }
        (None, true) => {
            if !a.has("keep-allele-order") { return Err("plink_fast: --r square is available with --keep-allele-order only (the sign of a correlation then follows the alleles of the .bim file, not which is rarer).".into()); }
            let file = a.one("extract").ok_or("plink_fast: --r square is available with --extract only (the variants of the matrix).")?;
            let Ok(ids) = std::fs::read(file) else {
                let stop = unreadable(file, &|p| load_log(p));
                return finish(out, &stop.log, stop.status);
            };
            let (r, _) = plink_r_square_with_v2(panel.as_ref(), &ids, out, run);
            for l in &r.log { eprintln!("{l}"); }
            write(&format!("{out}.log"), &log_bytes(&r.log))?;
            if let Some(m) = &r.ld { write(&format!("{out}.ld"), m)?; }
            Ok(status_code(r.status))
        }
        (Some(_), true) => Err("plink_fast: --clump and --r in one run are not available here; make two runs.".into()),
        // PLINK ends here before it loads the fileset
        (None, false) if a.has("extract") => finish(out, &["Warning: No output requested.  (Did you forget --make-bed?)  Exiting.".to_string()], 10),
        (None, false) => finish(out, &["Warning: No output requested.  Exiting.".to_string()], 10),
    }
}

/// `plink --clump` with several files or with an option beyond `--clump-p1`, `--clump-r2` and
/// `--clump-kb`.
fn clump_with_options(params: &[String], opts: &ClumpOptions, notes: &[String], panel: Result<&Panel, &Stop>, out: &str, keep_allele_order: bool, run: Run) -> Result<ExitCode, String> {
    let names = file_names(params);
    // PLINK opens a directory and fails at its first read
    let read: Vec<Result<Vec<u8>, i32>> = names.iter().map(|n| std::fs::read(n).map_err(|_| if std::path::Path::new(n).is_dir() { 7 } else { 2 })).collect();
    if let Some(k) = read.iter().position(|r| r.as_ref().is_ok_and(|b| b.starts_with(&[0x1f, 0x8b]))) {
        return Err(format!("plink_fast: {} is compressed with gzip, which is not read here; decompress it first.", names[k]));
    }
    let files: Vec<ClumpFile> = names.iter().zip(&read).map(|(n, r)| ClumpFile { name: n, bytes: r.as_ref().map(|b| b.as_slice()).map_err(|e| *e) }).collect();
    let r = plink_clump_opts_v2(panel, &files, out, opts, notes, keep_allele_order, run);
    for l in &r.log { eprintln!("{l}"); }
    write(&format!("{out}.log"), &log_bytes(&r.log))?;
    if let Some(c) = &r.clumped { write(&format!("{out}.clumped"), c)?; }
    if let Some(c) = &r.best { write(&format!("{out}.clumped.best"), c)?; }
    Ok(status_code(r.status))
}

/// One trait of the table: its rows as the file PLINK would be given.
struct Trait { id: String, rows: usize, input: Vec<u8> }

fn read_table(path: &str, id_col: &str, snp_col: &str, p_col: &str) -> Result<Vec<Trait>, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("plink_fast: {path}: {e}"))?;
    let text = String::from_utf8(bytes).map_err(|_| format!("plink_fast: {path} is not UTF-8 text"))?;
    let mut lines = text.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l));
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |name: &str| {
        let mut matches = header.iter().enumerate().filter(|(_, h)| **h == name);
        let (index, _) = matches.next().ok_or_else(|| format!("plink_fast: {path} has no column '{name}'"))?;
        if matches.next().is_some() { return Err(format!("plink_fast: {path} has a duplicate column header '{name}'")); }
        Ok(index)
    };
    let (ci, cs, cp) = (col(id_col)?, col(snp_col)?, col(p_col)?);
    let mut order: Vec<Trait> = Vec::new();
    let mut at: HashMap<String, usize> = HashMap::new();
    for (n, line) in lines.enumerate() {
        if line.is_empty() { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() != header.len() { return Err(format!("plink_fast: {path}, line {}: {} fields, the header has {}", n + 2, f.len(), header.len())); }
        for (what, v) in [("variant name", f[cs]), ("p-value", f[cp])] {
            // an empty field is written as it is: PLINK then sees a line with one field less
            if v.bytes().any(|b| b <= b' ') { return Err(format!("plink_fast: {path}, line {}: a {what} with a space in it", n + 2)); }
        }
        let k = *at.entry(f[ci].to_string()).or_insert_with(|| { order.push(Trait { id: f[ci].to_string(), rows: 0, input: b"SNP P\n".to_vec() }); order.len() - 1 });
        let t = &mut order[k];
        t.rows += 1;
        t.input.extend_from_slice(f[cs].as_bytes()); t.input.push(b' ');
        t.input.extend_from_slice(f[cp].as_bytes()); t.input.push(b'\n');
    }
    Ok(order)
}

/// The fields of one line of a `.clumped` file.
fn clumped_rows(file: &[u8]) -> Vec<Vec<&str>> {
    std::str::from_utf8(file).unwrap_or("").lines().skip(1).map(|l| l.split_ascii_whitespace().collect::<Vec<_>>()).filter(|f| !f.is_empty()).collect()
}

fn clump_many(argv: &[String]) -> Result<ExitCode, String> {
    let mut known: Vec<(&str, usize, usize)> = COMMON.to_vec();
    known.extend(CLUMP_OPTS);
    known.extend([("in", 1, 1), ("id-col", 1, 1), ("snp-col", 1, 1), ("p-col", 1, 1), ("plink-files", 1, 1)]);
    let a = Args::parse(argv, &known)?;
    let bfile = a.one("bfile").ok_or("plink_fast: --bfile is needed (a PLINK 1 binary fileset).")?;
    let table = a.one("in").ok_or("plink_fast: --in is needed (the table of variants, p-values and trait ids).")?;
    let out = a.one("out").ok_or("plink_fast: --out is needed.")?;
    let run = a.run()?;
    let (kb, p1, r2) = (a.or("clump-kb", "250"), a.or("clump-p1", "0.0001"), a.or("clump-r2", "0.5"));
    let traits = read_table(table, a.or("id-col", "id"), a.or("snp-col", "rsid"), a.or("p-col", "pval"))?;
    let panel = Panel::open_with(bfile, run);
    let pref: Result<&Panel, &Stop> = panel.as_ref();
    // the traits side by side, each on one thread; the order of what is written is the table's
    // --clump-p2: PLINK's reading of the four parameters, then the routine that has p2
    let with_p2 = a.one("clump-p2").map(|p2| {
        let flags: HashMap<String, Vec<String>> = [("clump", "x"), ("clump-kb", kb), ("clump-p1", p1), ("clump-p2", p2), ("clump-r2", r2)].iter().map(|(k, v)| (k.to_string(), vec![v.to_string()])).collect();
        parse_flags(&flags).map(|o| o.expect("--clump is among the flags").0)
    });
    let results: Vec<ClumpResult> = par::map(traits.len(), run.threads, &|j| {
        let t = &traits[j];
        let name = format!("{}.txt", t.id);
        match &with_p2 {
            Some(Err(stop)) => return ClumpResult { status: stop.status, log: stop.log.clone(), clumped: None, kept: Vec::new() },
            Some(Ok(opts)) => {
                let r = plink_clump_opts(pref, &[ClumpFile { name: &name, bytes: Ok(&t.input) }], &t.id, opts, &[], Run::new(1, run.plain));
                return ClumpResult { status: r.status, log: r.log, clumped: r.clumped, kept: r.kept };
            }
            None => {}
        }
        if run.plain { plink_clump_ordered(pref, &t.input, &name, &t.id, kb, p1, r2, None) }
        else { plink_clump_fast(pref, &t.input, &name, &t.id, kb, p1, r2, 1, None, true, None) }
    });
    let mut rows = String::from("id\tCHR\tF\tSNP\tBP\tP\tTOTAL\tNSIG\tS05\tS01\tS001\tS0001\tSP2\n");
    let mut summary = String::from("id\trows\tstatus\tclumps\tmessage\n");
    let mut stopped = 0usize;
    for (t, r) in traits.iter().zip(&results) {
        let mut clumps = 0;
        if let Some(file) = &r.clumped {
            for f in clumped_rows(file) { clumps += 1; rows.push_str(&t.id); for x in f { rows.push('\t'); rows.push_str(x); } rows.push('\n'); }
            if let Some(dir) = a.one("plink-files") { write(&format!("{dir}/{}.clumped", t.id), file)?; }
        }
        if r.status != 0 { stopped += 1; }
        let message: Vec<&str> = r.log.iter().filter(|l| l.starts_with("Warning") || l.starts_with("Error") || l.starts_with("plink_fast")).map(|l| l.as_str()).collect();
        summary.push_str(&format!("{}\t{}\t{}\t{}\t{}\n", t.id, t.rows, r.status, clumps, message.join(" ")));
    }
    write(&format!("{out}.clumped.tsv"), rows.as_bytes())?;
    write(&format!("{out}.traits.tsv"), summary.as_bytes())?;
    eprintln!("plink_fast clump: {} traits, {} clumps; PLINK stops on {stopped}. Written: {out}.clumped.tsv, {out}.traits.tsv", traits.len(), rows.lines().count() - 1);
    Ok(if stopped == 0 { ExitCode::SUCCESS } else { ExitCode::from(1) })
}

/// Cases of the answer keys (tests/key, from PLINK 1.9 v1.90b7.2; tests/key2, from plink2
/// 2.0.0-b.1.4) compiled into the program.
macro_rules! key { ($f:literal) => { ($f, include_bytes!(concat!("../../../tests/key/", $f)) as &[u8]) }; }
macro_rules! key2 { ($f:literal) => { (concat!("key2/", $f), include_bytes!(concat!("../../../tests/key2/", $f)) as &[u8]) }; }
const SELF_FILES: [(&str, &[u8]); 19] = [
    key!("panel/panel.bed"), key!("panel/panel.bim"), key!("panel/panel.fam"),
    key!("inputs/all.txt"), key!("inputs/ties.txt"), key!("inputs/x_block.txt"), key!("inputs/x_some_absent.txt"),
    key!("inputs/co_a.txt"), key!("inputs/co_b.txt"), key!("inputs/ldt_x_a.txt"),
    key!("panel/ldt_a.bed"), key!("panel/ldt_a.bim"), key!("panel/ldt_a.fam"),
    key!("prune/a.bed"), key!("prune/a.bim"), key!("prune/a.fam"),
    key2!("panels/a.bed"), key2!("panels/a.bim"), key2!("panels/a.fam"),
];
macro_rules! want { ($n:literal, $e:literal) => { ($e, include_bytes!(concat!("../../../tests/key/expected/", $n, ".", $e)) as &[u8]) }; }
macro_rules! want2 { ($n:literal, $e:literal) => { ($e, include_bytes!(concat!("../../../tests/key2/expected/", $n, ".", $e)) as &[u8]) }; }
/// name, the command line the original was given, its exit status, the files it wrote
/// (extension, bytes; the log among them where it is the original's)
type SelfCase = (&'static str, &'static str, i32, &'static [(&'static str, &'static [u8])]);
const SELF_CASES: [SelfCase; 13] = [
    ("clump_all_default", "--bfile panel/panel --clump inputs/all.txt", 0, &[want!("clump_all_default", "clumped"), want!("clump_all_default", "log")]),
    ("clump_all_r01", "--bfile panel/panel --clump inputs/all.txt --clump-p1 1 --clump-r2 0.1 --clump-kb 10000", 0, &[want!("clump_all_r01", "clumped"), want!("clump_all_r01", "log")]),
    ("clump_ties", "--bfile panel/panel --clump inputs/ties.txt --clump-p1 1 --clump-r2 0.1 --clump-kb 10000", 0, &[want!("clump_ties", "clumped"), want!("clump_ties", "log")]),
    ("clump_missing_file", "--bfile panel/panel --clump inputs/absent.txt", 2, &[want!("clump_missing_file", "log")]),
    ("ld_block", "--bfile panel/panel --extract inputs/x_block.txt --r square --keep-allele-order", 0, &[want!("ld_block", "ld"), want!("ld_block", "log")]),
    ("ld_some_absent", "--bfile panel/panel --extract inputs/x_some_absent.txt --r square --keep-allele-order", 0, &[want!("ld_some_absent", "ld"), want!("ld_some_absent", "log")]),
    // the parts added in 0.4.0: several --clump files, pruning, the LD reports, plink2's matrix
    ("co_two_comma", "--bfile panel/panel --clump inputs/co_a.txt,inputs/co_b.txt --clump-p1 1e-5 --clump-r2 0.2", 0, &[want!("co_two_comma", "clumped"), want!("co_two_comma", "log")]),
    ("prune_a_r02", "--bfile prune/a --indep-pairwise 50 5 0.2", 0, &[want!("prune_a_r02", "prune.in"), want!("prune_a_r02", "prune.out"), want!("prune_a_r02", "log")]),
    ("prune_a_phase_r02", "--bfile prune/a --indep-pairphase 50 5 0.2", 0, &[want!("prune_a_phase_r02", "prune.in"), want!("prune_a_phase_r02", "prune.out"), want!("prune_a_phase_r02", "log")]),
    ("ldt_m_r2_tri", "--bfile panel/ldt_a --extract inputs/ldt_x_a.txt --r2 triangle", 0, &[want!("ldt_m_r2_tri", "ld"), want!("ldt_m_r2_tri", "log")]),
    ("ldt_t_dprime", "--bfile panel/ldt_a --r2 dprime", 0, &[want!("ldt_t_dprime", "ld"), want!("ldt_t_dprime", "log")]),
    ("ldt_l_00", "--bfile panel/ldt_a --ld v1_1 v1_2", 0, &[want!("ldt_l_00", "log")]),
    // plink2's own log is not reproduced: the matrix and the list of its variants are compared
    ("a_maf0", "--bfile key2/panels/a --chr 1 --maf 0 --r-unphased square bin4 ref-based", 0, &[want2!("a_maf0", "unphased.vcor1.bin"), want2!("a_maf0", "unphased.vcor1.bin.vars")]),
];

/// `selftest`: the compiled-in cases, run by this program as PLINK was run, on the plain path,
/// on one thread and on four; exit status, result files and log must be the original's, byte
/// for byte.
fn selftest() -> Result<ExitCode, String> {
    let exe = std::env::current_exe().map_err(|e| format!("selftest: {e}"))?;
    let dir = std::env::temp_dir().join(format!("plink_fast_selftest_{}", std::process::id()));
    let io = |e: std::io::Error| format!("selftest: {}: {e}", dir.display());
    for sub in ["panel", "inputs", "prune", "key2/panels", "out"] { std::fs::create_dir_all(dir.join(sub)).map_err(io)?; }
    for (name, bytes) in SELF_FILES { std::fs::write(dir.join(name), bytes).map_err(io)?; }
    let mut wrong: Vec<String> = Vec::new();
    let (mut runs, mut files) = (0, 0);
    for mode in [&["--plain"][..], &["--threads", "1"], &["--threads", "4"]] {
        for (name, args, status, results) in SELF_CASES {
            for (ext, _) in results { let _ = std::fs::remove_file(dir.join(format!("out/{name}.{ext}"))); }
            let _ = std::fs::remove_file(dir.join(format!("out/{name}.log")));
            let out = std::process::Command::new(&exe).current_dir(&dir).args(args.split(' '))
                .args(mode).args(["--out", &format!("out/{name}")]).output().map_err(io)?;
            runs += 1;
            let label = format!("{name} {}", mode.join(" "));
            if out.status.code() != Some(status) { wrong.push(format!("{label}: exit status {:?}, the original's {status}", out.status.code())); }
            let mut check = |ext: &str, want: &[u8]| {
                files += 1;
                match std::fs::read(dir.join(format!("out/{name}.{ext}"))) {
                    Ok(got) if got == want => {}
                    Ok(got) => {
                        let at = got.iter().zip(want).position(|(a, b)| a != b).unwrap_or(got.len().min(want.len()));
                        let line = want[..at].iter().filter(|&&b| b == b'\n').count() + 1;
                        wrong.push(format!("{label}: {name}.{ext} differs from the original's at byte {at}, line {line}"));
                    }
                    Err(_) => wrong.push(format!("{label}: {name}.{ext} was not written")),
                }
            };
            for (ext, want) in results { check(ext, want); }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    if wrong.is_empty() {
        println!("plink_fast {} selftest: {runs} runs, {files} files, every byte as PLINK v1.90b7.2 and plink2 v2.0.0-b.1.4 wrote it: ok", env!("CARGO_PKG_VERSION"));
        Ok(ExitCode::SUCCESS)
    } else {
        println!("selftest FAILED:");
        for w in &wrong { println!("  {w}"); }
        Ok(ExitCode::from(1))
    }
}

fn main() -> ExitCode {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let r = match argv.first().map(|s| s.as_str()) {
        None | Some("--help") | Some("help") | Some("-h") => { print!("{HELP}"); return ExitCode::SUCCESS; }
        Some("version") | Some("--version") => { println!("plink_fast {} (PLINK v1.90b7.2)", env!("CARGO_PKG_VERSION")); return ExitCode::SUCCESS; }
        Some("selftest") => selftest(),
        Some("clump") => clump_many(&argv[1..]),
        Some("ld") => ld2::ld_many(&argv[1..]),
        _ if ld2::is_plink2_line(&argv) => ld2::plink2_line(&argv),
        _ => plink_line(&argv),
    };
    match r { Ok(code) => code, Err(msg) => { eprintln!("{msg}"); ExitCode::from(2) } }
}
