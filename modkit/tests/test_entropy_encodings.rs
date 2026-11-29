use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use itertools::Itertools;
use rust_htslib::bam::{self, header::HeaderRecord};
use tempfile::{tempdir, TempDir};

fn fixture() -> TempDir {
    fixture_with_ambiguous_ml([100, 0])
}

fn fixture_with_ambiguous_ml(ambiguous: [u8; 2]) -> TempDir {
    let dir = tempdir().unwrap();
    let sequence = "AAAAACGCGCGCGCGAAAAA";
    fs::write(dir.path().join("ref.fa"), format!(">test\n{sequence}\n"))
        .unwrap();
    fs::write(dir.path().join("regions.bed"), "test\t0\t20\tsites\n").unwrap();
    let mut header = bam::Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "test")
            .push_tag(b"LN", sequence.len()),
    );
    let view = bam::HeaderView::from_header(&header);
    // Five CpGs produce two overlapping four-CpG windows. A star uses the
    // supplied m/h probability bytes.
    let patterns = [
        "CCCCm", "mCCCm", "mCCCm", "hCCCh", "hCCCh", "hCCCh", "*CCCm", "*****",
    ];
    // In the m-only control each CpG retains its original m byte.
    for (name, codes) in [("reads.bam", "mh"), ("m-only.bam", "m")] {
        let bam_path = dir.path().join(name);
        let mut writer =
            bam::Writer::from_path(&bam_path, &header, bam::Format::Bam)
                .unwrap();
        for (i, pattern) in patterns.iter().enumerate() {
            let mut bytes = Vec::new();
            for state in pattern.bytes() {
                let pair = match state {
                    b'C' => [0, 0],
                    b'm' => [250, 0],
                    b'h' => [0, 250],
                    b'*' => ambiguous,
                    _ => unreachable!(),
                };
                bytes.extend_from_slice(&pair[..codes.len()]);
            }
            let bytes = bytes.iter().join(",");
            let sam = format!(
                "r{i}\t0\ttest\t1\t60\t20M\t*\t0\t0\t{sequence}\t*\tMM:Z:\
                 C+{codes}?,0,0,0,0,0;\tML:B:C,{bytes}"
            );
            writer
                .write(&bam::Record::from_sam(&view, sam.as_bytes()).unwrap())
                .unwrap();
        }
        drop(writer);
        bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();
    }
    dir
}

fn entropy(dir: &Path, args: &[&str]) -> Output {
    run_entropy(dir, "reads.bam", &["--filter-threshold", "0.8"], args)
}

fn run_entropy(
    dir: &Path,
    bam: &str,
    filtering: &[&str],
    args: &[&str],
) -> Output {
    Command::new(env!("CARGO_BIN_EXE_modkit"))
        .current_dir(dir)
        .args([
            "entropy",
            "--in-bam",
            bam,
            "--ref",
            "ref.fa",
            "--cpg",
            "--threads",
            "1",
            "--header",
            "--suppress-progress",
        ])
        .args(filtering)
        .args(args)
        .output()
        .unwrap()
}

fn success(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn convert_h_to_m(dir: &Path) {
    success(
        Command::new(env!("CARGO_BIN_EXE_modkit"))
            .current_dir(dir)
            .args([
                "adjust-mods",
                "reads.bam",
                "converted.bam",
                "--convert",
                "h",
                "m",
                "--ff",
                "--threads",
                "1",
                "--suppress-progress",
            ])
            .output()
            .unwrap(),
    );
    bam::index::build(
        dir.join("converted.bam"),
        None,
        bam::index::Type::Bai,
        1,
    )
    .unwrap();
}

fn expected_entropy(weights: &[f64]) -> f64 {
    let total: f64 = weights.iter().sum();
    weights
        .iter()
        .map(|weight| {
            let p = weight / total;
            -p * p.log2()
        })
        .sum::<f64>()
        / 4.0
}

fn close(observed: &str, expected: f64) {
    assert!(
        (observed.parse::<f64>().unwrap() - expected).abs() < 1e-6,
        "{observed} vs {expected}"
    );
}

fn assert_same_windows(observed: &str, expected: &str) {
    let mut observed = observed.lines();
    let mut expected = expected.lines();
    assert_eq!(observed.next(), expected.next());
    for (got, want) in observed.zip_eq(expected) {
        let got = got.split('\t').collect_vec();
        let want = want.split('\t').collect_vec();
        assert_eq!(&got[..3], &want[..3]);
        assert_eq!(&got[4..], &want[4..]);
        close(got[3], want[3].parse().unwrap());
    }
}

#[test]
fn unresolved_positions_are_wildcards_in_each_mode() {
    let fixture = fixture();
    let dir = fixture.path();
    success(entropy(dir, &["--entropy-mode", "all", "-o", "all"]));
    let default = success(entropy(dir, &[]));

    // One wildcard at the first CpG splits equally across the observed
    // states in that encoding. The entirely filtered read is discarded.
    for (mode, first, second) in [
        (
            "standard",
            expected_entropy(&[4.0, 7.0, 10.0]),
            expected_entropy(&[4.0, 3.0]),
        ),
        ("5mc", expected_entropy(&[4.5, 2.5]), expected_entropy(&[4.0, 3.0])),
        ("combined", expected_entropy(&[1.5, 5.5]), 0.0),
    ] {
        let single = success(entropy(dir, &["--entropy-mode", mode]));
        let all = fs::read_to_string(
            dir.join(format!("all/{mode}_windows.bedgraph")),
        )
        .unwrap();
        let default_standard = (mode == "standard").then_some(&default);
        for data in [&single, &all].into_iter().chain(default_standard) {
            let mut rows = data.lines();
            assert_eq!(
                rows.next().unwrap(),
                "#chrom\tstart\tend\tentropy\tstrand\tnum_reads"
            );
            for (start, end, expected) in
                [("5", "13", first), ("7", "15", second)]
            {
                let row = rows.next().unwrap().split('\t').collect_vec();
                assert_eq!(&row[..3], &["test", start, end]);
                assert_eq!(&row[4..], &["+", "7"]);
                close(row[3], expected);
            }
            assert_eq!(rows.next(), None);
        }
    }

    // Six valid calls at the first CpG and seven at the other four.
    success(entropy(
        dir,
        &["--entropy-mode", "all", "-o", "coverage", "--min-coverage", "7"],
    ));
    for mode in ["standard", "5mc", "combined"] {
        let data = fs::read_to_string(
            dir.join(format!("coverage/{mode}_windows.bedgraph")),
        )
        .unwrap();
        let rows = data.lines().skip(1).collect_vec();
        assert_eq!(rows.len(), 1);
        assert!(rows[0].starts_with("test\t7\t15\t"));
        assert!(rows[0].ends_with("\t+\t7"));
    }
}

#[test]
fn percentile_filtering_is_shared_across_encodings_and_inputs() {
    let fixture = fixture();
    let dir = fixture.path();
    let output = run_entropy(
        dir,
        "reads.bam",
        &["--filter-percentile", "0.2"],
        &["--in-bam", "reads.bam", "--entropy-mode", "all", "-o", "pooled"],
    );
    let threshold = |output: &Output| {
        let stderr = String::from_utf8_lossy(&output.stderr);
        let values = stderr
            .lines()
            .filter_map(|line| line.split_once("calculated thresholds:"))
            .collect_vec();
        assert_eq!(values.len(), 1, "{stderr}");
        values[0].1.trim().strip_prefix("C: ").unwrap().to_owned()
    };
    let cutoff = threshold(&output);
    success(output);
    let original = run_entropy(
        dir,
        "reads.bam",
        &["--filter-percentile", "0.2"],
        &["--in-bam", "reads.bam"],
    );
    assert_eq!(threshold(&original), cutoff);
    let original_track = success(original);
    for mode in ["standard", "5mc", "combined"] {
        let track = fs::read_to_string(
            dir.join(format!("pooled/{mode}_windows.bedgraph")),
        )
        .unwrap();
        let fixed = success(run_entropy(
            dir,
            "reads.bam",
            &["--filter-threshold", &cutoff],
            &["--in-bam", "reads.bam", "--entropy-mode", mode],
        ));
        assert_eq!(track.lines().count(), 3);
        assert_same_windows(&track, &fixed);
        if mode == "standard" {
            assert_same_windows(&track, &original_track);
        }
        let one_input = success(run_entropy(
            dir,
            "reads.bam",
            &["--filter-threshold", &cutoff],
            &["--entropy-mode", mode],
        ));
        for (two, one) in
            track.lines().skip(1).zip_eq(one_input.lines().skip(1))
        {
            let count = |row: &str| {
                row.rsplit('\t').next().unwrap().parse::<u32>().unwrap()
            };
            assert_eq!(count(two), 2 * count(one));
        }
    }
}

#[test]
fn pooled_calls_determine_read_counts_and_coverage_per_mode() {
    // ML bytes 34 and 161 decode to a sum of exactly 0.765625.
    let fixture = fixture_with_ambiguous_ml([34, 161]);
    let dir = fixture.path();
    let run = |threshold: &str, args: &[&str]| {
        success(run_entropy(
            dir,
            "reads.bam",
            &["--filter-threshold", threshold],
            args,
        ))
    };
    run(
        "0.671875",
        &["--entropy-mode", "all", "--regions", "regions.bed", "-o", "pooled"],
    );
    for (mode, n, scores) in [
        (
            "standard",
            "7",
            [
                expected_entropy(&[4.0, 7.0, 10.0]),
                expected_entropy(&[4.0, 3.0]),
            ],
        ),
        (
            "5mc",
            "8",
            [expected_entropy(&[6.0, 2.0]), expected_entropy(&[4.0, 4.0])],
        ),
        (
            "combined",
            "8",
            [expected_entropy(&[1.0, 6.0, 1.0]), expected_entropy(&[7.0, 1.0])],
        ),
    ] {
        let all = fs::read_to_string(
            dir.join(format!("pooled/{mode}_windows.bedgraph")),
        )
        .unwrap();
        let single = run("0.671875", &["--entropy-mode", mode]);
        for output in [all, single] {
            for ((row, (start, end)), score) in output
                .lines()
                .skip(1)
                .zip_eq([("5", "13"), ("7", "15")])
                .zip_eq(scores)
            {
                let fields = row.split('\t').collect_vec();
                assert_eq!(&fields[..3], &["test", start, end]);
                assert_eq!(&fields[4..], &["+", n]);
                close(fields[3], score);
            }
        }
        let stats =
            fs::read_to_string(dir.join(format!("pooled/{mode}_regions.bed")))
                .unwrap();
        let row = stats.lines().nth(1).unwrap().split('\t').collect_vec();
        assert_eq!(&row[10..14], &[n, n, "2", "0"]);
        close(row[4], (scores[0] + scores[1]) / 2.0);
    }

    run(
        "0.671875",
        &["--entropy-mode", "all", "--min-coverage", "8", "-o", "coverage"],
    );
    for (mode, windows) in [("standard", 0), ("5mc", 2), ("combined", 2)] {
        let path = dir.join(format!("coverage/{mode}_windows.bedgraph"));
        assert_eq!(
            fs::read_to_string(path).unwrap().lines().skip(1).count(),
            windows
        );
    }
}

#[test]
fn combined_matches_conversion_at_ml_cutoff_boundaries() {
    for (ml, cutoff, reads) in [
        // ML 34 and 161 sum to 0.765625 and round to 0.767578125.
        ([34, 161], "0.766", "8"),
        ([34, 161], "0.767578125", "8"),
        ([34, 161], "0.768", "7"),
        // Canonical C falls from 0.671875 to 0.669921875 after the ML step.
        ([58, 25], "0.671875", "7"),
    ] {
        let fixture = fixture_with_ambiguous_ml(ml);
        let dir = fixture.path();
        let threshold = ["--filter-threshold", cutoff];
        convert_h_to_m(dir);
        let control =
            success(run_entropy(dir, "converted.bam", &threshold, &[]));
        let single = success(run_entropy(
            dir,
            "reads.bam",
            &threshold,
            &["--entropy-mode", "combined"],
        ));
        success(run_entropy(
            dir,
            "reads.bam",
            &threshold,
            &["--entropy-mode", "all", "-o", "all"],
        ));
        let all = fs::read_to_string(dir.join("all/combined_windows.bedgraph"))
            .unwrap();
        assert_eq!(control.lines().count(), 3);
        assert!(control
            .lines()
            .skip(1)
            .all(|row| row.rsplit('\t').next() == Some(reads)));
        assert_same_windows(&single, &control);
        assert_same_windows(&all, &control);
    }
}

#[test]
fn five_mc_matches_native_entropy_with_only_the_original_m_bytes() {
    let fixture = fixture_with_ambiguous_ml([34, 161]);
    let dir = fixture.path();
    let threshold = ["--filter-threshold", "0.671875"];
    let control = success(run_entropy(dir, "m-only.bam", &threshold, &[]));
    let single = success(run_entropy(
        dir,
        "reads.bam",
        &threshold,
        &["--entropy-mode", "5mc"],
    ));
    success(run_entropy(
        dir,
        "reads.bam",
        &threshold,
        &["--entropy-mode", "all", "-o", "all"],
    ));
    let all = fs::read_to_string(dir.join("all/5mc_windows.bedgraph")).unwrap();
    assert_eq!(control.lines().count(), 3);
    assert!(control.lines().skip(1).all(|row| row.ends_with("\t+\t8")));
    assert_same_windows(&single, &control);
    assert_same_windows(&all, &control);
}

#[test]
fn regions_prefix_and_zero_suppression() {
    let fixture = fixture();
    let dir = fixture.path();
    success(entropy(
        dir,
        &[
            "--entropy-mode",
            "all",
            "--regions",
            "regions.bed",
            "--prefix",
            "sample",
            "--drop-zeros",
            "-o",
            "out",
        ],
    ));
    for (mode, windows, mean) in [
        (
            "standard",
            2,
            (expected_entropy(&[4.0, 7.0, 10.0])
                + expected_entropy(&[4.0, 3.0]))
                / 2.0,
        ),
        (
            "5mc",
            2,
            (expected_entropy(&[4.5, 2.5]) + expected_entropy(&[4.0, 3.0]))
                / 2.0,
        ),
        ("combined", 1, expected_entropy(&[1.5, 5.5]) / 2.0),
    ] {
        let prefix = dir.join("out");
        let data = fs::read_to_string(
            prefix.join(format!("sample_{mode}_windows.bedgraph")),
        )
        .unwrap();
        assert_eq!(data.lines().skip(1).count(), windows);
        let stats = fs::read_to_string(
            prefix.join(format!("sample_{mode}_regions.bed")),
        )
        .unwrap();
        let rows = stats.lines().skip(1).collect_vec();
        assert_eq!(rows.len(), 1);
        let row = rows[0].split('\t').collect_vec();
        assert_eq!(row[3], "sites");
        close(row[4], mean);
        assert_eq!(&row[10..14], &["7", "7", "2", "0"]);
    }
}

#[test]
fn all_requires_a_directory_and_checks_existing_outputs() {
    let fixture = fixture();
    let dir = fixture.path();
    assert!(!entropy(dir, &["--entropy-mode", "all"]).status.success());
    assert!(!entropy(dir, &["--entropy-mode", "all", "-o", "ref.fa"])
        .status
        .success());
    fs::create_dir(dir.join("out")).unwrap();
    let existing = dir.join("out/combined_windows.bedgraph");
    fs::write(&existing, "keep").unwrap();
    assert!(!entropy(dir, &["--entropy-mode", "all", "-o", "out"])
        .status
        .success());
    assert_eq!(fs::read_to_string(&existing).unwrap(), "keep");
    assert!(!dir.join("out/standard_windows.bedgraph").exists());
    success(entropy(dir, &["--entropy-mode", "all", "-o", "out", "--force"]));
    assert!(fs::read_to_string(existing).unwrap().starts_with("#chrom\t"));
}
