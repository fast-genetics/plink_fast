// SPDX-License-Identifier: GPL-3.0-only
// Part of plink_fast (https://github.com/fast-genetics/plink_fast). See LICENSE.
//! The released LD report and the one that detects a missing centimorgan column.
use fast_plink_ld::ldrep::{plink_ld, plink_ld_v2, Dx, Job, Report, Subset};
use fast_plink_ld::phase::SMALL_EPSILON;
use fast_plink_ld::{Panel, Run};
use std::path::Path;

fn job(name: &str) -> Job {
    let prefix = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/key/panel").join(name);
    Job {
        bfile: prefix.to_str().unwrap().into(), extract: None, keep_allele_order: false, ld: None,
        report: Some(Report {
            r2: true, matrix: None, inter_chr: false, in_phase: false, with_freqs: false,
            dx: Dx::No, yes_really: false, subset: Subset::All,
            window_size: 10, window_bp: 1_000_000, window_r2: 0.0,
            window_cm: Some(0.1 * (1.0 + SMALL_EPSILON)),
        }),
    }
}

#[test]
fn five_columns_keep_the_pairs_and_the_released_routine_keeps_its_header_only() {
    let expected = include_bytes!("../../../tests/key/expected/ldt_t_cm_five.ld");
    let header = expected.split_inclusive(|&b| b == b'\n').next().unwrap();
    for run in [Run::PLAIN, Run::new(1, false), Run::new(4, false)] {
        let mut job = job("ldt_five");
        let panel = Panel::open_with(&job.bfile, run).unwrap();
        let out = "out/ldt_t_cm_five";
        let old = plink_ld(Ok(&panel), &job, out, run);
        let new = plink_ld_v2(Ok(&panel), &job, out, run);
        assert_eq!(old.status, 0);
        assert_eq!(old.file, Some(("ld", header.to_vec())));
        assert_eq!(new.file, Some(("ld", expected.to_vec())));
        job.report.as_mut().unwrap().window_cm = None;
        assert_eq!(new, plink_ld(Ok(&panel), &job, out, run));
        assert_eq!(new, plink_ld_v2(Ok(&panel), &job, out, run));
    }
}

#[test]
fn six_column_reports_match_the_released_routine() {
    // Compare the status, log and every output byte on fresh subsets and windows.
    use std::hash::{BuildHasher, RandomState};
    let random = RandomState::new();
    for run in [Run::PLAIN, Run::new(4, false)] {
        for name in ["ldt_a", "ldt_cmuns", "ldt_cmbad", "ldt_neg"] {
            let mut job = job(name);
            let panel = Panel::open_with(&job.bfile, run).unwrap();
            for i in 0..8 {
                let mut ids = Vec::new();
                for k in 0..panel.len() {
                    if random.hash_one((i, k)) % 2 == 0 {
                        ids.extend_from_slice(panel.id(k));
                        ids.push(b'\n');
                    }
                }
                job.extract = Some(("ids".into(), Ok(ids)));
                job.report.as_mut().unwrap().window_cm = Some((1 + random.hash_one(i) % 100) as f64 / 100.0);
                let old = plink_ld(Ok(&panel), &job, "out", run);
                let new = plink_ld_v2(Ok(&panel), &job, "out", run);
                assert_eq!(new, old, "{name}: {job:?}");
            }
        }
    }
}
