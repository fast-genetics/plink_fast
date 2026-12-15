// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
use fast_plink_ld::clump::parse_params;
use fast_plink_ld::clump_opts::{plink_clump_opts, plink_clump_opts_v2, ClumpFile, ClumpOptions};
use fast_plink_ld::{Panel, Run};
use std::fs;
use std::path::PathBuf;
use std::process::Command;

fn key() -> PathBuf { PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/key") }

/// PLINK v1.90b7.2 changes clump membership at r2 = 0.5 on the six-person panel,
/// and changes both the reported alleles and the best proxy on the ten-person panel.
#[test]
fn allele_order_in_clumps_and_best_proxies() {
    let key = key();
    for (panel, case, r2, best) in [("order6", "clump_order", "0.5", false), ("order10", "clump_proxy", ".2", true)] {
        let name = format!("inputs/{panel}.txt");
        let input = fs::read(key.join(&name)).unwrap();
        let files = [ClumpFile { name: &name, bytes: Ok(&input) }];
        let mut opts = ClumpOptions::new(parse_params("250", "0.0001", r2).unwrap());
        opts.best = best;
        opts.verbose = best;
        let prefix = key.join("panel").join(panel);
        for run in [Run::PLAIN, Run::new(4, false)] {
            let panel = Panel::open_with(prefix.to_str().unwrap(), run).unwrap();
            for keep in [false, true] {
                let label = if keep { format!("{case}_keep") } else { case.to_string() };
                let out = format!("out/{label}");
                let result = plink_clump_opts_v2(Ok(&panel), &files, &out, &opts, &[], keep, run);
                if !keep {
                    assert_eq!(result, plink_clump_opts(Ok(&panel), &files, &out, &opts, &[], run));
                }
                let expected = |ext: &str| fs::read(key.join(format!("expected/{label}.{ext}"))).unwrap();
                assert_eq!(result.status, 0, "{label}");
                assert_eq!(result.clumped, Some(expected("clumped")), "{label}");
                assert_eq!(result.best, best.then(|| expected("clumped.best")), "{label}");
                assert_eq!(format!("{}\n", result.log.join("\n")).as_bytes(), expected("log"), "{label}");
            }
        }
    }
}

/// Only the three columns the caller selects must occur exactly once.
#[test]
fn batch_rejects_duplicate_selected_headers() {
    let work = std::env::temp_dir().join(format!("plink_fast_headers_{}", std::process::id()));
    fs::create_dir_all(&work).unwrap();
    let custom = ["--id-col", "trait", "--snp-col", "SNP", "--p-col", "P"];
    for (columns, flags) in [(["id", "rsid", "pval"], &[][..]), (["trait", "SNP", "P"], &custom[..])] {
        let header = columns.join("\t");
        let run = |table: &str, prefix: &str| {
            fs::write(work.join("traits.tsv"), table).unwrap();
            Command::new(env!("CARGO_BIN_EXE_plink_fast")).current_dir(&work)
                .args(["clump", "--bfile"]).arg(key().join("panel/panel"))
                .args(["--in", "traits.tsv", "--out", prefix]).args(flags).output().unwrap()
        };
        for name in columns {
            let out = run(&format!("{header}\t{name}\nT\trs10001\t1e-9\t0.9\n"), "bad");
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(2), "{name}: {err}");
            assert!(err.contains(&format!("duplicate column header '{name}'")), "{err}");
            assert!(!work.join("bad.clumped.tsv").exists());
            assert!(!work.join("bad.traits.tsv").exists());
        }
        let out = run(&format!("{header}\textra\textra\nT\trs10001\t1e-9\ta\tb\n"), "ok");
        assert_eq!(out.status.code(), Some(0), "{}", String::from_utf8_lossy(&out.stderr));
    }
    let _ = fs::remove_dir_all(work);
}
