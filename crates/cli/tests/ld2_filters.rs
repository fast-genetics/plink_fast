// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! Check filters in the many-region command against the single PLINK 2 runs in tests/key2.
use std::fs;
use std::path::Path;
use std::process::Command;

#[test]
fn region_filters_match_single_runs() {
    let key = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/key2");
    let dir = std::env::temp_dir().join(format!("plink_fast_regions_filters_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let cases: [(&str, &str, &str, &[&str]); 3] = [
        ("rare", "rare_maf_1000", "0\t6\t5", &["--maf", "0.0005"]),
        ("a", "x_mixed_concat", "0\t31\t31", &["--extract", "inputs/x_one.txt", "inputs/x_concat.zst"]),
        ("bad_bim_cm", "bad_bim_cm_filtered", "0\t39\t39", &[]),
    ];
    for (panel, case, counts, args) in cases {
        let regions = dir.join("regions.tsv");
        let rows = if panel == "bad_bim_cm" { "bad\t3\t1\t100000\nr\t4\t1\t100000" } else { "r\t1\t1\t100000" };
        fs::write(&regions, format!("region_id\tchr\tstart\tend\n{rows}\n")).unwrap();
        let run = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&key)
            .args(["ld", "--threads", "2", "--bfile", &format!("panels/{panel}"), "--regions"])
            .arg(&regions).args(args).arg("--out").arg(dir.join(case)).output().unwrap();
        let bad_cm = panel == "bad_bim_cm";
        assert_eq!(run.status.code(), Some(i32::from(bad_cm)), "{case}: {}", String::from_utf8_lossy(&run.stderr));
        let summary = fs::read_to_string(dir.join(format!("{case}.regions.tsv"))).unwrap();
        if bad_cm { assert!(summary.contains("bad\t3\t1\t100000\t6\t0\t0\t"), "{summary}"); }
        assert!(summary.lines().last().unwrap().contains(&format!("\t{counts}\t")), "{summary}");
        for ext in ["unphased.vcor1.bin", "unphased.vcor1.bin.vars"] {
            let got = fs::read(dir.join(format!("{case}.ld/r.{ext}"))).unwrap();
            let want = fs::read(key.join(format!("expected/{case}.{ext}"))).unwrap();
            assert_eq!(got, want, "{case}.{ext}");
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

/// Exit statuses from plink2 2.0.0-b.1.4, including a chromosome with only
/// negative positions in a panel where another chromosome has a valid variant.
#[test]
fn negative_coordinates_precede_bed_and_window_filters() {
    let dir = std::env::temp_dir().join(format!("plink_fast_negative_bp_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("p.fam"), "f a 0 0 1 -9\nf b 0 0 2 -9\n").unwrap();
    let check = |args: &[&str], status| {
        let run = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&dir)
            .args(["--bfile", "p", "--r-unphased", "square", "bin4", "ref-based", "--threads", "1"])
            .args(args).output().unwrap();
        assert_eq!(run.status.code(), Some(status), "{args:?}: {}", String::from_utf8_lossy(&run.stderr));
        assert!(!dir.join("plink2.unphased.vcor1.bin").exists());
    };
    fs::write(dir.join("p.bim"), "1 x 0 -1 A C\n2 y 0 -2 G T\n").unwrap();
    check(&[], 7); // .bed is absent
    fs::write(dir.join("p.bim"), "1 x NA -1 A C\n2 y 0 10 G T\n").unwrap();
    fs::write(dir.join("p.bed"), [0x6c, 0x1b, 1, 12, 12]).unwrap();
    check(&["--chr", "1", "--from-bp", "20"], 7);
    check(&["--chr", "2", "--from-bp", "20"], 13);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn cm_overflow() {
    let dir = std::env::temp_dir().join(format!("plink_fast_cm_overflow_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("p.fam"), "f a 0 0 1 -9\nf b 0 0 2 -9\n").unwrap();
    fs::write(dir.join("p.bed"), [0x6c, 0x1b, 1, 12, 12]).unwrap();
    // Decimal inputs immediately around the observed plink2 overflow boundary.
    for (cm, status) in [("1.7976931348623154e308", 0), ("1.7976931348623155e308", 6),
                         ("-1.7976931348623157e308", 6), ("1e999", 6)] {
        fs::write(dir.join("p.bim"), format!("1 x {cm} 1 A C\n1 y 0 2 G T\n")).unwrap();
        let run = Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&dir)
            .args(["--bfile", "p", "--r-unphased", "square", "bin4", "ref-based", "--threads", "1"])
            .output().unwrap();
        assert_eq!(run.status.code(), Some(status), "{cm}: {}", String::from_utf8_lossy(&run.stderr));
    }
    fs::remove_dir_all(dir).unwrap();
}
