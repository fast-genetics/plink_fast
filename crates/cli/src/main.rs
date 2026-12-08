// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! The program: PLINK 1.9's command line for `--clump` and `--r square`, and `clump`, one
//! clumping per trait of a table with the panel read once.
use fast_plink_ld::clump::{founders_line, load_log, parse_params, pass_line, plink_clump_fast, plink_clump_ordered, ClumpResult};
use fast_plink_ld::{par, plink_r_square_with, Panel, Run, Stop};
use std::collections::HashMap;
use std::process::ExitCode;

const HELP: &str = "\
plink_fast: LD work on a reference panel as PLINK 1.9 (v1.90b7.2) does it

One run, PLINK's command line (the same files, byte for byte):
  plink_fast --bfile PANEL --clump FILE [--clump-p1 0.0001] [--clump-r2 0.5] [--clump-kb 250] --out PREFIX
      writes PREFIX.clumped and PREFIX.log
  plink_fast --bfile PANEL --extract FILE --r square --keep-allele-order --out PREFIX
      writes PREFIX.ld and PREFIX.log

Many traits in one run, the panel read once:
  plink_fast clump --bfile PANEL --in TABLE --out PREFIX [--clump-p1 X] [--clump-r2 X] [--clump-kb X]
      TABLE: tab-separated with a header; one clumping per value of the column id.
      --id-col id  --snp-col rsid  --p-col pval     the names of its columns
      --plink-files DIR     also DIR/<id>.clumped, PLINK's own file for every trait
      writes PREFIX.clumped.tsv (id and the columns of PLINK's .clumped file) and
      PREFIX.traits.tsv (id, rows, PLINK's exit status, clumps, message)

Everywhere:
  --threads N    threads (default: all; nothing that is written depends on N)
  --plain        one thread and PLINK's own steps, none of the shortcuts (the same files)

  plink_fast selftest | version | --help

PREFIX.log holds the lines of PLINK's log that do not depend on the machine or the clock.
Exit status: PLINK's (0 done, 2 to 5 as PLINK stops); 2 for an option that is not available;
clump: 0, or 1 when PLINK stops on some trait (see PREFIX.traits.tsv).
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
const CLUMP_OPTS: [(&str, usize, usize); 3] = [("clump-p1", 1, 1), ("clump-r2", 1, 1), ("clump-kb", 1, 1)];

/// `plink --bfile P --clump F ... --out O` and `plink --bfile P --extract F --r square --out O`.
fn plink_line(argv: &[String]) -> Result<ExitCode, String> {
    let mut known: Vec<(&str, usize, usize)> = COMMON.to_vec();
    known.extend(CLUMP_OPTS);
    known.extend([("clump", 1, 1), ("extract", 1, 1), ("r", 0, 1), ("keep-allele-order", 0, 0)]);
    let a = Args::parse(argv, &known)?;
    let bfile = a.one("bfile").ok_or("plink_fast: --bfile is needed (a PLINK 1 binary fileset).")?;
    let out = a.or("out", "plink");
    let run = a.run()?;
    let panel = Panel::open_with(bfile, run);
    match (a.one("clump"), a.has("r")) {
        (Some(file), false) => {
            if a.has("extract") { return Err("plink_fast: --extract together with --clump is not available here.".into()); }
            let (kb, p1, r2) = (a.or("clump-kb", "250"), a.or("clump-p1", "0.0001"), a.or("clump-r2", "0.5"));
            let Ok(input) = std::fs::read(file) else {
                // PLINK reads its command line, loads the fileset, and only then opens the file
                let stop = match (parse_params(kb, p1, r2), panel.as_ref()) {
                    (Err(stop), _) => stop,
                    (_, Err(stop)) => stop.clone(),
                    (_, Ok(p)) => {
                        let mut log = load_log(p);
                        log.extend(founders_line(p)); log.extend(pass_line(p.len(), p));
                        log.push(format!("Error: Failed to open {file}."));
                        Stop { status: 2, log }
                    }
                };
                return finish(out, &stop.log, stop.status);
            };
            let r = fast_plink_ld::plink_clump_with(panel.as_ref(), &input, file, out, kb, p1, r2, run, None);
            for l in &r.log { eprintln!("{l}"); }
            write(&format!("{out}.log"), &log_bytes(&r.log))?;
            if let Some(c) = &r.clumped { write(&format!("{out}.clumped"), c)?; }
            Ok(status_code(r.status))
        }
        (None, true) => {
            if a.one("r") != Some("square") { return Err("plink_fast: of --r only '--r square' is available here.".into()); }
            if CLUMP_OPTS.iter().any(|o| a.has(o.0)) { return Err("plink_fast: a --clump option without --clump.".into()); }
            if !a.has("keep-allele-order") { return Err("plink_fast: --r square is available with --keep-allele-order only (the sign of a correlation then follows the alleles of the .bim file, not which is rarer).".into()); }
            let file = a.one("extract").ok_or("plink_fast: --r square is available with --extract only (the variants of the matrix).")?;
            let Ok(ids) = std::fs::read(file) else {
                let stop = match panel.as_ref() {
                    Err(stop) => stop.clone(),
                    Ok(p) => { let mut log = load_log(p); log.push(format!("Error: Failed to open {file}.")); Stop { status: 2, log } }
                };
                return finish(out, &stop.log, stop.status);
            };
            let (r, _) = plink_r_square_with(panel.as_ref(), &ids, out, run);
            for l in &r.log { eprintln!("{l}"); }
            write(&format!("{out}.log"), &log_bytes(&r.log))?;
            if let Some(m) = &r.ld { write(&format!("{out}.ld"), m)?; }
            Ok(status_code(r.status))
        }
        (Some(_), true) => Err("plink_fast: --clump and --r in one run are not available here; make two runs.".into()),
        (None, false) => Err("plink_fast: nothing to do: give --clump FILE or --extract FILE --r square (plink_fast --help).".into()),
    }
}

/// One trait of the table: its rows as the file PLINK would be given.
struct Trait { id: String, rows: usize, input: Vec<u8> }

fn read_table(path: &str, id_col: &str, snp_col: &str, p_col: &str) -> Result<Vec<Trait>, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("plink_fast: {path}: {e}"))?;
    let text = String::from_utf8(bytes).map_err(|_| format!("plink_fast: {path} is not UTF-8 text"))?;
    let mut lines = text.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l));
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let col = |name: &str| header.iter().position(|h| *h == name).ok_or(format!("plink_fast: {path} has no column '{name}'"));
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
    let results: Vec<ClumpResult> = par::map(traits.len(), run.threads, &|j| {
        let t = &traits[j];
        let name = format!("{}.txt", t.id);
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

/// Cases of the answer key (tests/key, from PLINK 1.9 v1.90b7.2) compiled into the program.
macro_rules! key { ($f:literal) => { ($f, include_bytes!(concat!("../../../tests/key/", $f)) as &[u8]) }; }
const SELF_FILES: [(&str, &[u8]); 7] = [
    key!("panel/panel.bed"), key!("panel/panel.bim"), key!("panel/panel.fam"),
    key!("inputs/all.txt"), key!("inputs/ties.txt"), key!("inputs/x_block.txt"), key!("inputs/x_some_absent.txt"),
];
macro_rules! want { ($n:literal, $e:literal) => { include_bytes!(concat!("../../../tests/key/expected/", $n, ".", $e)) as &[u8] }; }
/// name, the options PLINK was given, its exit status, its result file (extension, bytes), its log
const SELF_CASES: [(&str, &str, i32, Option<(&str, &[u8])>, &[u8]); 6] = [
    ("clump_all_default", "--clump inputs/all.txt", 0, Some(("clumped", want!("clump_all_default", "clumped"))), want!("clump_all_default", "log")),
    ("clump_all_r01", "--clump inputs/all.txt --clump-p1 1 --clump-r2 0.1 --clump-kb 10000", 0, Some(("clumped", want!("clump_all_r01", "clumped"))), want!("clump_all_r01", "log")),
    ("clump_ties", "--clump inputs/ties.txt --clump-p1 1 --clump-r2 0.1 --clump-kb 10000", 0, Some(("clumped", want!("clump_ties", "clumped"))), want!("clump_ties", "log")),
    ("clump_missing_file", "--clump inputs/absent.txt", 2, None, want!("clump_missing_file", "log")),
    ("ld_block", "--extract inputs/x_block.txt --r square --keep-allele-order", 0, Some(("ld", want!("ld_block", "ld"))), want!("ld_block", "log")),
    ("ld_some_absent", "--extract inputs/x_some_absent.txt --r square --keep-allele-order", 0, Some(("ld", want!("ld_some_absent", "ld"))), want!("ld_some_absent", "log")),
];

/// `selftest`: the compiled-in cases, run by this program as PLINK was run, on the plain path,
/// on one thread and on four; exit status, result file and log must be PLINK's, byte for byte.
fn selftest() -> Result<ExitCode, String> {
    let exe = std::env::current_exe().map_err(|e| format!("selftest: {e}"))?;
    let dir = std::env::temp_dir().join(format!("plink_fast_selftest_{}", std::process::id()));
    let io = |e: std::io::Error| format!("selftest: {}: {e}", dir.display());
    for sub in ["panel", "inputs", "out"] { std::fs::create_dir_all(dir.join(sub)).map_err(io)?; }
    for (name, bytes) in SELF_FILES { std::fs::write(dir.join(name), bytes).map_err(io)?; }
    let mut wrong: Vec<String> = Vec::new();
    let (mut runs, mut files) = (0, 0);
    for mode in [&["--plain"][..], &["--threads", "1"], &["--threads", "4"]] {
        for (name, args, status, result, log) in SELF_CASES {
            for ext in ["clumped", "ld", "log"] { let _ = std::fs::remove_file(dir.join(format!("out/{name}.{ext}"))); }
            let out = std::process::Command::new(&exe).current_dir(&dir).args(["--bfile", "panel/panel"]).args(args.split(' '))
                .args(mode).args(["--out", &format!("out/{name}")]).output().map_err(io)?;
            runs += 1;
            let label = format!("{name} {}", mode.join(" "));
            if out.status.code() != Some(status) { wrong.push(format!("{label}: exit status {:?}, PLINK's {status}", out.status.code())); }
            let mut check = |ext: &str, want: &[u8]| {
                files += 1;
                match std::fs::read(dir.join(format!("out/{name}.{ext}"))) {
                    Ok(got) if got == want => {}
                    Ok(got) => {
                        let at = got.iter().zip(want).position(|(a, b)| a != b).unwrap_or(got.len().min(want.len()));
                        let line = want[..at].iter().filter(|&&b| b == b'\n').count() + 1;
                        wrong.push(format!("{label}: {name}.{ext} differs from PLINK's at line {line}"));
                    }
                    Err(_) => wrong.push(format!("{label}: {name}.{ext} was not written")),
                }
            };
            if let Some((ext, want)) = result { check(ext, want); }
            check("log", log);
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    if wrong.is_empty() {
        println!("plink_fast {} selftest: {runs} runs, {files} files, every byte as PLINK v1.90b7.2 wrote it: ok", env!("CARGO_PKG_VERSION"));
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
        _ => plink_line(&argv),
    };
    match r { Ok(code) => code, Err(msg) => { eprintln!("{msg}"); ExitCode::from(2) } }
}
