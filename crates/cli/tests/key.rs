// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! The answer key of the program (tests/key, made by validation/key/make_key.sh with PLINK
//! 1.9 v1.90b7.2): for every case of cases.tsv the program is run as PLINK was, on the plain
//! path, on one thread and on four, and its exit status, every file it writes and its
//! log must be PLINK's, byte for byte.
use std::path::PathBuf;
use std::process::Command;

fn key() -> PathBuf { PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/key") }

#[test]
fn answer_key() {
    let key = key();
    let cases = std::fs::read_to_string(key.join("cases.tsv")).unwrap();
    let work = std::env::temp_dir().join(format!("plink_fast_key_{}", std::process::id()));
    let mut wrong = Vec::new();
    let mut n = 0;
    for (mode, extra) in [("plain", vec!["--plain"]), ("threads1", vec!["--threads", "1"]), ("threads4", vec!["--threads", "4"])] {
        // PLINK was run with --out out/<name>: the same relative name, in a directory of this mode
        let dir = work.join(mode);
        std::fs::create_dir_all(dir.join("out")).unwrap();
        for line in cases.lines().skip(1).filter(|l| !l.is_empty()) {
            let (name, args) = line.split_once('\t').unwrap();
            n += 1;
            // a line that starts with "!" is the whole command line; the others are options
            // after --bfile panel/panel. A case with --threads of its own keeps it.
            let mut args: Vec<&str> = match args.strip_prefix("! ") { Some(whole) => whole.split(' ').collect(), None => ["--bfile", "panel/panel"].into_iter().chain(args.split(' ')).collect() };
            if args.contains(&"--threads") { if mode == "plain" { args.push("--plain"); } } else { args.extend(&extra); }
            // run in a directory that holds the key's inputs under the names PLINK saw
            for d in ["inputs", "panel", "prune"] { let l = dir.join(d); if !l.exists() { link(&key.join(d), &l); } }
            let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&dir)
                .args(&args).args(["--out", &format!("out/{name}")]).output().unwrap();
            let status = out.status.code().unwrap_or(-1);
            let want: i32 = std::fs::read_to_string(key.join("expected").join(format!("{name}.status"))).unwrap().trim().parse().unwrap();
            if status != want { wrong.push(format!("{mode} {name}: exit status {status}, PLINK's {want}: {}", String::from_utf8_lossy(&out.stderr))); }
            // every file PLINK wrote for the case, and every file this run wrote
            let mut exts: Vec<String> = Vec::new();
            for d in [key.join("expected"), dir.join("out")] {
                for e in std::fs::read_dir(&d).unwrap() {
                    let f = e.unwrap().file_name().to_string_lossy().into_owned();
                    if let Some(ext) = f.strip_prefix(&format!("{name}.")) { if ext != "status" && !exts.iter().any(|x| x == ext) { exts.push(ext.to_string()); } }
                }
            }
            if !exts.iter().any(|x| x == "stderr") { exts.push("stderr".to_string()); }
            exts.sort();
            for ext in exts.iter().map(|x| x.as_str()) {
                // where PLINK stops before it opens its log, the key holds its standard error
                let mine = if ext == "stderr" { key.join("expected").join(format!("{name}.stderr")).exists().then(|| out.stderr.clone()) } else { std::fs::read(dir.join("out").join(format!("{name}.{ext}"))).ok() };
                let theirs = std::fs::read(key.join("expected").join(format!("{name}.{ext}"))).ok();
                if mine != theirs {
                    wrong.push(format!("{mode} {name}.{ext}: {}", match (&mine, &theirs) {
                        (None, Some(_)) => "not written".to_string(),
                        (Some(_), None) => "written, PLINK writes none".to_string(),
                        (Some(a), Some(b)) => format!("differs:\n--- ours\n{}--- PLINK's\n{}", String::from_utf8_lossy(&a[..a.len().min(600)]), String::from_utf8_lossy(&b[..b.len().min(600)])),
                        _ => String::new(),
                    }));
                }
            }
        }
    }
    let _ = std::fs::remove_dir_all(&work);
    assert!(wrong.is_empty(), "{} of {} runs differ from PLINK:\n{}", wrong.len(), n, wrong.join("\n"));
}

/// `plink_fast clump`: two traits of one table give, each, the file PLINK writes for it alone,
/// whatever the number of threads.
#[test]
fn many_traits_are_single_runs() {
    let key = key();
    let work = std::env::temp_dir().join(format!("plink_fast_many_{}", std::process::id()));
    std::fs::create_dir_all(&work).unwrap();
    let mut table = String::from("id\trsid\tpval\n");
    for (id, file) in [("subset", "subset.txt"), ("shuffled", "shuffled.txt"), ("absent", "none_in_panel.txt")] {
        for line in std::fs::read_to_string(key.join("inputs").join(file)).unwrap().lines().skip(1) {
            let (snp, p) = line.split_once(' ').unwrap();
            table.push_str(&format!("{id}\t{snp}\t{p}\n"));
        }
    }
    std::fs::write(work.join("table.tsv"), table).unwrap();
    let mut tables = Vec::new();
    for extra in [vec!["--plain"], vec!["--threads", "1"], vec!["--threads", "4"]] {
        let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&work)
            .args(["clump", "--bfile", key.join("panel/panel").to_str().unwrap(), "--in", "table.tsv", "--clump-p1", "1", "--clump-r2", "0.1", "--clump-kb", "10000", "--plink-files", "files", "--out", "run"])
            .args(&extra).output().unwrap();
        assert_eq!(out.status.code(), Some(0), "{}", String::from_utf8_lossy(&out.stderr));
        for name in ["subset", "shuffled"] {
            let mine = std::fs::read(work.join("files").join(format!("{name}.clumped"))).unwrap();
            let theirs = std::fs::read(key.join("expected").join(format!("clump_{name}.clumped"))).unwrap();
            assert!(mine == theirs, "{name}.clumped is not PLINK's ({extra:?})");
        }
        assert!(!work.join("files/absent.clumped").exists());
        tables.push((std::fs::read(work.join("run.clumped.tsv")).unwrap(), std::fs::read_to_string(work.join("run.traits.tsv")).unwrap()));
    }
    assert!(tables[0] == tables[1] && tables[1] == tables[2], "the tables depend on the path or the threads");
    let traits: Vec<&str> = tables[0].1.lines().collect();
    assert_eq!(traits.len(), 4);
    assert!(traits[3].starts_with("absent\t5\t0\t0\t"), "{}", traits[3]);
    let _ = std::fs::remove_dir_all(&work);
}

#[cfg(unix)]
fn link(from: &std::path::Path, to: &std::path::Path) { std::os::unix::fs::symlink(from, to).unwrap(); }
#[cfg(not(unix))]
fn link(from: &std::path::Path, to: &std::path::Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap() { let e = e.unwrap(); std::fs::copy(e.path(), to.join(e.file_name())).unwrap(); }
}
