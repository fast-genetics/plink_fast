// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! `--clump` with its options (`fast_plink_ld::clump_opts`), beyond the answer key: the new
//! routine against the released one where both apply, what is refused, and `--clump-p2` in
//! `plink_fast clump`.
use fast_plink_ld::clump::parse_params;
use fast_plink_ld::clump_opts::{plink_clump_opts, ClumpFile, ClumpOptions};
use fast_plink_ld::{plink_clump, Panel, Run};
use std::path::PathBuf;
use std::process::Command;

fn key() -> PathBuf { PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/key") }

/// One file and no option: `plink_clump_opts` gives the status, the log and the file of
/// `plink_clump`, on every input of the key, both filesets, the plain path and four threads.
#[test]
fn one_file_without_options_is_plink_clump() {
    let key = key();
    let mut inputs: Vec<PathBuf> = std::fs::read_dir(key.join("inputs")).unwrap().map(|e| e.unwrap().path()).filter(|p| p.is_file()).collect();
    inputs.sort();
    let mut n = 0;
    for fileset in ["panel", "co_mix"] {
        let prefix = key.join("panel").join(fileset);
        for run in [Run::PLAIN, Run::new(4, false)] {
            let panel = Panel::open_with(prefix.to_str().unwrap(), run);
            for input in &inputs {
                let bytes = std::fs::read(input).unwrap();
                // PLINK reads a file compressed with gzip; neither routine is given one by the program
                if bytes.starts_with(&[0x1f, 0x8b]) { continue; }
                let name = format!("inputs/{}", input.file_name().unwrap().to_string_lossy());
                for (kb, p1, r2) in [("250", "0.0001", "0.5"), ("10000", "1", "0.1"), ("30", "0.05", "0.001"), ("1", "1e-8", "0")] {
                    let old = plink_clump(panel.as_ref(), &bytes, &name, "out/x", kb, p1, r2);
                    let opts = ClumpOptions::new(parse_params(kb, p1, r2).unwrap());
                    let new = plink_clump_opts(panel.as_ref(), &[ClumpFile { name: &name, bytes: Ok(&bytes) }], "out/x", &opts, &[], run);
                    assert_eq!(old.status, new.status, "{fileset} {name} {kb} {p1} {r2}");
                    assert_eq!(old.log, new.log, "{fileset} {name} {kb} {p1} {r2}");
                    assert!(old.clumped == new.clumped, "{fileset} {name} {kb} {p1} {r2}: the .clumped files differ");
                    assert!(new.best.is_none());
                    n += 1;
                }
            }
        }
    }
    assert!(n > 500, "{n} comparisons");
}

/// What is not ported stops with status 2 and a line that starts with "plink_fast:", and
/// writes no result.
#[test]
fn what_is_not_ported_is_refused() {
    let key = key();
    let work = std::env::temp_dir().join(format!("plink_fast_refused_{}", std::process::id()));
    std::fs::create_dir_all(&work).unwrap();
    // the two bytes gzip starts a file with
    std::fs::write(work.join("z.txt.gz"), [0x1f, 0x8b, 8, 0, 0, 0, 0, 0]).unwrap();
    std::fs::write(work.join("ranges.txt"), "1 1 100000 G1\n").unwrap();
    let panel = key.join("panel/panel");
    let all = key.join("inputs/all.txt");
    let (panel, all) = (panel.to_str().unwrap(), all.to_str().unwrap());
    let both = format!("{all},z.txt.gz");
    for args in [
        vec!["--bfile", panel, "--clump", all, "--clump-range", "ranges.txt"],
        vec!["--bfile", panel, "--clump", all, "--clump-range", "ranges.txt", "--clump-range-border", "20"],
        vec!["--bfile", panel, "--clump", all, "--clump-verbose", "--clump-range", "ranges.txt"],
        vec!["--bfile", panel, "--clump", &both],
        vec!["--bfile", panel, "--clump", "z.txt.gz", "--clump-p2", "0.5"],
    ] {
        for extra in [vec!["--plain"], vec!["--threads", "4"]] {
            let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&work).args(&args).args(&extra).args(["--out", "r"]).output().unwrap();
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(2), "{args:?}: {err}");
            assert!(err.starts_with("plink_fast:"), "{args:?}: {err}");
            assert!(!work.join("r.clumped").exists(), "{args:?}");
        }
    }
    let _ = std::fs::remove_dir_all(&work);
}

/// `plink_fast clump --clump-p2`: each trait's file is the one PLINK writes for it alone with
/// that `--clump-p2`, whatever the path and the number of threads.
#[test]
fn many_traits_with_p2() {
    let key = key();
    let work = std::env::temp_dir().join(format!("plink_fast_many_p2_{}", std::process::id()));
    std::fs::create_dir_all(&work).unwrap();
    let mut table = String::from("id\trsid\tpval\n");
    for (id, file) in [("all", "all.txt"), ("subset", "subset.txt")] {
        for line in std::fs::read_to_string(key.join("inputs").join(file)).unwrap().lines().skip(1) {
            let (snp, p) = line.split_once(' ').unwrap();
            table.push_str(&format!("{id}\t{snp}\t{p}\n"));
        }
    }
    std::fs::write(work.join("table.tsv"), table).unwrap();
    let mut tables = Vec::new();
    for extra in [vec!["--plain"], vec!["--threads", "1"], vec!["--threads", "4"]] {
        let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&work)
            .args(["clump", "--bfile", key.join("panel/panel").to_str().unwrap(), "--in", "table.tsv", "--clump-p1", "0.001", "--clump-p2", "0.001", "--clump-r2", "0.1", "--plink-files", "files", "--out", "run"])
            .args(&extra).output().unwrap();
        assert_eq!(out.status.code(), Some(0), "{}", String::from_utf8_lossy(&out.stderr));
        let mine = std::fs::read(work.join("files/all.clumped")).unwrap();
        let theirs = std::fs::read(key.join("expected/co_p2_eq_p1.clumped")).unwrap();
        assert!(mine == theirs, "all.clumped is not PLINK's ({extra:?})");
        tables.push((std::fs::read(work.join("run.clumped.tsv")).unwrap(), std::fs::read_to_string(work.join("run.traits.tsv")).unwrap()));
    }
    assert!(tables[0] == tables[1] && tables[1] == tables[2], "the tables depend on the path or the threads");
    // a --clump-p2 below --clump-p1 is PLINK's error for every trait, as an invalid --clump-p1 is
    let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&work)
        .args(["clump", "--bfile", key.join("panel/panel").to_str().unwrap(), "--in", "table.tsv", "--clump-p1", "0.5", "--clump-p2", "0.2", "--out", "bad"]).output().unwrap();
    assert_eq!(out.status.code(), Some(1), "{}", String::from_utf8_lossy(&out.stderr));
    let traits = std::fs::read_to_string(work.join("bad.traits.tsv")).unwrap();
    assert_eq!(traits.matches("Error: Invalid --clump-p2 parameter '0.2'.").count(), 2, "{traits}");
    let _ = std::fs::remove_dir_all(&work);
}
