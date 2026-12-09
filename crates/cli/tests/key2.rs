// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! The answer key of the plink2 LD command (tests/key2, made by
//! validation/plink2/make_cmd_key.sh with plink2 2.0.0-b.1.4): for every case of cases.tsv
//! and cases_regions.tsv the program is run as plink2 was, on the plain path, on one thread
//! and on four. Its exit status must be plink2's, and every byte of the matrix and of the
//! list of its variants. A case marked `refused` is one the program does not take, whatever
//! plink2 does with it: it must stop with status 2, say why, and write no matrix. The log is the program's
//! own and is not compared.
use std::path::{Path, PathBuf};
use std::process::Command;

fn key() -> PathBuf { PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/key2") }

fn link(from: &Path, to: &Path) {
    #[cfg(unix)]
    std::os::unix::fs::symlink(from, to).unwrap();
    #[cfg(not(unix))]
    { std::fs::create_dir_all(to).unwrap(); for e in std::fs::read_dir(from).unwrap() { let e = e.unwrap(); std::fs::copy(e.path(), to.join(e.file_name())).unwrap(); } }
}

/// A directory to run in, with the key's filesets and lists under the names plink2 saw.
fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("plink_fast_key2_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("out")).unwrap();
    for d in ["inputs", "panels"] { link(&key().join(d), &dir.join(d)); }
    dir
}

fn cases() -> Vec<(String, String, String)> {
    let mut out = Vec::new();
    for list in ["cases.tsv", "cases_regions.tsv"] {
        for line in std::fs::read_to_string(key().join(list)).unwrap().lines().skip(1).filter(|l| !l.is_empty()) {
            let f: Vec<&str> = line.splitn(3, '\t').collect();
            out.push((f[0].to_string(), f[1].to_string(), f[2].to_string()));
        }
    }
    out
}

const MODES: [(&str, &[&str]); 3] = [("plain", &["--plain"]), ("threads1", &["--threads", "1"]), ("threads4", &["--threads", "4"])];

/// The files of a run or of the key for one name, without the log, the status and the
/// messages: extension and bytes.
fn files(dir: &Path, name: &str) -> Vec<(String, Vec<u8>)> {
    let mut v: Vec<(String, Vec<u8>)> = std::fs::read_dir(dir).unwrap().filter_map(|e| {
        let e = e.unwrap();
        let f = e.file_name().to_string_lossy().into_owned();
        let ext = f.strip_prefix(&format!("{name}."))?.to_string();
        if matches!(ext.as_str(), "log" | "status" | "stderr") { return None; }
        Some((ext, std::fs::read(e.path()).unwrap()))
    }).collect();
    v.sort();
    v
}

fn first_difference(a: &[u8], b: &[u8]) -> String {
    match a.iter().zip(b).position(|(x, y)| x != y) { Some(k) => format!("first at byte {k}"), None => format!("{} bytes, plink2's has {}", a.len(), b.len()) }
}

#[test]
fn answer_key2() {
    let key = key();
    let cases = cases();
    let mut wrong = Vec::new();
    let mut n = 0;
    for (mode, extra) in MODES {
        let dir = work(mode);
        for (name, port, args) in &cases {
            n += 1;
            let mut args: Vec<&str> = args.split(' ').collect();
            // a case with --threads of its own keeps it (its values are part of the case)
            if args.contains(&"--threads") { if mode == "plain" { args.push("--plain"); } } else { args.extend(extra); }
            let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&dir).args(&args).args(["--out", &format!("out/{name}")]).output().unwrap();
            let status = out.status.code().unwrap_or(-1);
            let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
            let mine = files(&dir.join("out"), name);
            if port == "refused" {
                if status != 2 || !stderr.lines().any(|l| l.starts_with("plink_fast:")) || !mine.is_empty() {
                    wrong.push(format!("{mode} {name}: to be refused with status 2 and a message; status {status}, {} files, said: {stderr}", mine.len()));
                }
                continue;
            }
            let want: i32 = std::fs::read_to_string(key.join("expected").join(format!("{name}.status"))).unwrap().trim().parse().unwrap();
            if status != want { wrong.push(format!("{mode} {name}: exit status {status}, plink2's {want}: {stderr}")); }
            if want != 0 && !stderr.lines().any(|l| l.starts_with("Error: ")) { wrong.push(format!("{mode} {name}: a stop without a message: {stderr}")); }
            let theirs = files(&key.join("expected"), name);
            let exts = |v: &[(String, Vec<u8>)]| v.iter().map(|x| x.0.clone()).collect::<Vec<_>>();
            if exts(&mine) != exts(&theirs) { wrong.push(format!("{mode} {name}: wrote {:?}, plink2 wrote {:?}", exts(&mine), exts(&theirs))); continue; }
            for ((ext, a), (_, b)) in mine.iter().zip(&theirs) {
                if a != b { wrong.push(format!("{mode} {name}.{ext} differs from plink2's: {}", first_difference(a, b))); }
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
    assert!(wrong.is_empty(), "{} of {} runs differ from plink2:\n{}", wrong.len(), n, wrong.join("\n"));
}

/// The rows of PREFIX.regions.tsv: region_id -> (status, n_window, n_variants).
fn summary(path: &Path) -> Vec<(String, i32, usize, usize)> {
    let text = std::fs::read_to_string(path).unwrap();
    assert_eq!(text.lines().next().unwrap(), "region_id\tchr\tstart\tend\tstatus\tn_window\tn_variants\tseconds\tmessage");
    text.lines().skip(1).map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[0].to_string(), f[4].parse().unwrap(), f[5].parse().unwrap(), f[6].parse().unwrap()) }).collect()
}

/// `plink_fast ld`: every region of a table gets the files plink2 writes for it in a run of
/// its own (the cases reg_, regmaf_ and regx_ of the key), with plink2's exit status in the
/// table, whatever the number of threads, and from one fileset or one per chromosome.
#[test]
fn many_regions_are_single_runs() {
    let key = key();
    let ports: std::collections::HashMap<String, String> = cases().into_iter().map(|c| (c.0, c.1)).collect();
    let mut wrong = Vec::new();
    let mut n = 0;
    for (mode, extra) in MODES {
        let dir = work(&format!("regions_{mode}"));
        // (name of the run, the cases of the key it must equal, the table, the panel, options, are all regions in the key?)
        let runs: [(&str, &str, &str, &str, &[&str]); 7] = [
            ("plain", "reg_", "regions_shuffled.tsv", "panels/a", &[]),
            ("maf", "regmaf_", "regions_shuffled.tsv", "panels/a", &["--maf", "0.01"]),
            ("extract", "regx_", "regions_extra_cols.tsv", "panels/a", &["--extract", "inputs/x_spread.txt"]),
            ("ok", "reg_", "regions_ok.tsv", "panels/a", &[]),
            ("perchr", "reg_", "regions_shuffled.tsv", "panels/a_chr{chr}", &[]),
            ("perchr_maf", "regmaf_", "regions.tsv", "panels/a_chr{chr}", &["--maf", "0.01"]),
            ("cols", "reg_", "regions_extra_cols.tsv", "panels/a", &[]),
        ];
        for (run, prefix, table, panel, opts) in runs {
            let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&dir).args(["ld", "--bfile", panel, "--regions", &format!("inputs/{table}"), "--out", &format!("out/{run}")])
                .args(opts).args(extra).output().unwrap();
            let rows = summary(&dir.join(format!("out/{run}.regions.tsv")));
            let ids: Vec<String> = std::fs::read_to_string(key.join("inputs").join(table)).unwrap().lines().skip(1).map(|l| l.split('\t').next().unwrap().to_string()).collect();
            assert_eq!(rows.iter().map(|r| r.0.clone()).collect::<Vec<_>>(), ids, "{mode} {run}: the regions of the table, in its order");
            let mut any_stop = false;
            for (id, status, _n_window, n_variants) in &rows {
                n += 1;
                let case = format!("{prefix}{id}");
                let mut want: i32 = std::fs::read_to_string(key.join("expected").join(format!("{case}.status"))).unwrap().trim().parse().unwrap();
                if ports[&case] == "refused" { want = 2; }
                // with a fileset per chromosome, a chromosome without a fileset is a file plink2 cannot open
                if panel.contains("{chr}") && id == "r_unknown" { want = 3; }
                if *status != want { wrong.push(format!("{mode} {run} {id}: status {status}, plink2's {want}")); }
                any_stop |= want != 0;
                let mine = files(&dir.join(format!("out/{run}.ld")), id);
                let theirs = if want == 0 { files(&key.join("expected"), &case) } else { Vec::new() };
                if mine != theirs { wrong.push(format!("{mode} {run} {id}: the files differ from plink2's for the region alone ({} files, plink2 {})", mine.len(), theirs.len())); }
                if want == 0 {
                    let names = theirs.iter().find(|f| f.0.ends_with(".vars")).map_or(0, |f| f.1.iter().filter(|&&b| b == b'\n').count());
                    if *n_variants != names { wrong.push(format!("{mode} {run} {id}: n_variants {n_variants}, the matrix has {names}")); }
                }
            }
            if out.status.code() != Some(if any_stop { 1 } else { 0 }) { wrong.push(format!("{mode} {run}: exit status {:?}", out.status.code())); }
        }
        // tables that are refused
        for table in ["regions_bad_end.tsv", "regions_bad_number.tsv", "regions_dup_id.tsv", "regions_no_col.tsv", "regions_bad_id.tsv", "absent.tsv"] {
            let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&dir).args(["ld", "--bfile", "panels/a", "--regions", &format!("inputs/{table}"), "--out", "out/bad"]).args(extra).output().unwrap();
            if out.status.code() != Some(2) || !String::from_utf8_lossy(&out.stderr).starts_with("plink_fast:") { wrong.push(format!("{mode} {table}: to be refused with status 2: {:?} {}", out.status.code(), String::from_utf8_lossy(&out.stderr))); }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
    assert!(wrong.is_empty(), "{} of {} regions differ:\n{}", wrong.len(), n, wrong.join("\n"));
}
