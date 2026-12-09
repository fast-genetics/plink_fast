// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! `--indep-pairwise` and `--indep-pairphase` beyond the answer key: what the program refuses,
//! and the counts of the fast path without the population-count instruction.
use std::path::{Path, PathBuf};
use std::process::Command;

fn key() -> PathBuf { PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/key") }

#[cfg(unix)]
fn link(from: &Path, to: &Path) { std::os::unix::fs::symlink(from, to).unwrap(); }
#[cfg(not(unix))]
fn link(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for e in std::fs::read_dir(from).unwrap() { let e = e.unwrap(); std::fs::copy(e.path(), to.join(e.file_name())).unwrap(); }
}

/// A directory that holds the key's inputs under the names PLINK saw, and `out`.
fn work(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("plink_fast_prune_{name}_{}", std::process::id()));
    std::fs::create_dir_all(dir.join("out")).unwrap();
    for d in ["inputs", "panel", "prune"] { let l = dir.join(d); if !l.exists() { link(&key().join(d), &l); } }
    dir
}

/// What PLINK has and this program has not stops it with status 2 and a line that starts
/// with "plink_fast:", and no list of variants is written.
#[test]
fn what_is_refused() {
    let dir = work("refused");
    let cases: [(&str, &str, &str); 8] = [
        ("sexchr", "--bfile prune/sexchr --indep-pairwise 50 5 0.2", "plink_fast: not ported: a panel with variants on chromosome 23"),
        ("sexchr_phase", "--bfile prune/sexchr --indep-pairphase 50 5 0.2", "plink_fast: not ported: a panel with variants on chromosome 23"),
        ("vif", "--bfile prune/a --indep 50 5 2", "plink_fast: --indep (pruning by the variance inflation factor) is not available here"),
        // PLINK writes past the end of its buffers here: it stops with a segmentation fault
        // or writes lists that follow from what lay behind them
        ("step_over_window", "--bfile prune/a --indep-pairwise 20 25 0.2", "plink_fast: not ported: a step size above the window size"),
        ("step_over_window_phase", "--bfile prune/a --indep-pairphase 2 40 0.2", "plink_fast: not ported: a step size above the window size"),
        ("with_r", "--bfile prune/a --indep-pairwise 50 5 0.2 --r square", "plink_fast: --indep-pairwise or --indep-pairphase together with --clump, --r, --r2 or --ld"),
        ("with_clump", "--bfile prune/a --indep-pairphase 50 5 0.2 --clump inputs/all.txt", "plink_fast: --indep-pairwise or --indep-pairphase together with --clump, --r, --r2 or --ld"),
        ("with_maf", "--bfile prune/a --indep-pairwise 50 5 0.2 --maf 0.05", "plink_fast: the option --maf is not available here"),
    ];
    for mode in [&["--plain"][..], &["--threads", "1"], &["--threads", "4"]] {
        for (name, args, message) in cases {
            let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&dir).args(args.split(' ')).args(mode).args(["--out", &format!("out/{name}")]).output().unwrap();
            let said = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(2), "{name} {mode:?}: {said}");
            assert!(said.lines().last().is_some_and(|l| l.starts_with(message)), "{name} {mode:?}: {said}");
            for ext in ["prune.in", "prune.out"] { assert!(!dir.join(format!("out/{name}.{ext}")).exists(), "{name}.{ext} {mode:?}"); }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The pruning cases of the answer key once more on the fast path with
/// PLINK_FAST_PLAIN_COUNTS=1, the counts every processor can make: PLINK's bytes again.
#[test]
fn the_counts_without_the_instruction() {
    let key = key();
    let dir = work("counts");
    let cases = std::fs::read_to_string(key.join("cases.tsv")).unwrap();
    let mut n = 0;
    for line in cases.lines().skip(1).filter(|l| l.starts_with("prune_")) {
        let (name, args) = line.split_once('\t').unwrap();
        let mut args: Vec<&str> = match args.strip_prefix("! ") { Some(whole) => whole.split(' ').collect(), None => ["--bfile", "panel/panel"].into_iter().chain(args.split(' ')).collect() };
        if !args.contains(&"--threads") { args.extend(["--threads", "2"]); }
        let out = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&dir).env("PLINK_FAST_PLAIN_COUNTS", "1")
            .args(&args).args(["--out", &format!("out/{name}")]).output().unwrap();
        let want: i32 = std::fs::read_to_string(key.join("expected").join(format!("{name}.status"))).unwrap().trim().parse().unwrap();
        assert_eq!(out.status.code(), Some(want), "{name}");
        for ext in ["prune.in", "prune.out", "log"] {
            let mine = std::fs::read(dir.join(format!("out/{name}.{ext}"))).ok();
            let theirs = std::fs::read(key.join("expected").join(format!("{name}.{ext}"))).ok();
            assert!(mine == theirs, "{name}.{ext} is not PLINK's");
            n += theirs.is_some() as usize;
        }
    }
    assert!(n > 400, "{n} files compared");
    let _ = std::fs::remove_dir_all(&dir);
}
