use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use itertools::Itertools;
use rust_htslib::bam::{self, header::HeaderRecord};
use tempfile::{tempdir, TempDir};

fn fixture() -> TempDir {
    fixture_with_ambiguous_ml([140, 102])
}

fn fixture_with_ambiguous_ml(ambiguous: [u8; 2]) -> TempDir {
    let dir = tempdir().unwrap();
    let sequence = "AAAAACGCGCGCGCGAAAAA";
    fs::write(dir.path().join("ref.fa"), format!(">test\n{sequence}\n"))
        .unwrap();
    fs::write(dir.path().join("regions.bed"), "test\t0\t20\tsites\n").unwrap();
    let bam_path = dir.path().join("reads.bam");
    let mut header = bam::Header::new();
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "test")
            .push_tag(b"LN", sequence.len()),
    );
    let view = bam::HeaderView::from_header(&header);
    let mut writer =
        bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
    // Five CpGs produce two overlapping four-CpG windows. A star uses the
    // supplied m/h probability bytes.
    let patterns = [
        "CCCCm", "mCCCm", "mCCCm", "hCCCh", "hCCCh", "hCCCh", "*CCCm", "*****",
    ];
    for (i, pattern) in patterns.iter().enumerate() {
        let bytes = pattern
            .bytes()
            .flat_map(|state| match state {
                b'C' => [0, 0],
                b'm' => [250, 0],
                b'h' => [0, 250],
                b'*' => ambiguous,
                _ => unreachable!(),
            })
            .join(",");
        let sam = format!(
            "r{i}\t0\ttest\t1\t60\t20M\t*\t0\t0\t{sequence}\t*\tMM:Z:C+mh?,0,\
             0,0,0,0;\tML:B:C,{bytes}"
        );
        writer
            .write(&bam::Record::from_sam(&view, sam.as_bytes()).unwrap())
            .unwrap();
    }
    drop(writer);
    bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();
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

fn rewrite_bam(
    dir: &Path,
    command: &str,
    input: &str,
    output: &str,
    args: &[&str],
) {
    success(
        Command::new(env!("CARGO_BIN_EXE_modkit"))
            .current_dir(dir)
            .args([
                command,
                input,
                output,
                "--ff",
                "--threads",
                "1",
                "--suppress-progress",
            ])
            .args(args)
            .output()
            .unwrap(),
    );
    bam::index::build(dir.join(output), None, bam::index::Type::Bai, 1)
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

#[test]
fn same_calls_and_wildcards_for_every_encoding() {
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
    let thresholds = |output: &Output| {
        String::from_utf8_lossy(&output.stderr)
            .lines()
            .filter_map(|line| line.split_once("calculated thresholds:"))
            .map(|(_, value)| value.to_owned())
            .collect_vec()
    };
    let original_thresholds = thresholds(&output);
    assert_eq!(original_thresholds.len(), 1);
    success(output);
    for (mode, first) in [
        ("standard", expected_entropy(&[4.0, 7.0, 10.0])),
        ("5mc", expected_entropy(&[4.5, 2.5])),
        ("combined", expected_entropy(&[1.5, 5.5])),
    ] {
        let data = fs::read_to_string(
            dir.join(format!("pooled/{mode}_windows.bedgraph")),
        )
        .unwrap();
        let rows = data.lines().skip(1).collect_vec();
        assert_eq!(rows.len(), 2);
        assert!(rows.iter().all(|row| row.ends_with("\t+\t14")));
        close(rows[0].split('\t').nth(3).unwrap(), first);
    }
    let probability_first = run_entropy(
        dir,
        "reads.bam",
        &["--filter-percentile", "0.2"],
        &[
            "--in-bam",
            "reads.bam",
            "--entropy-mode",
            "all",
            "--pool-before-calling",
            "-o",
            "probabilities",
        ],
    );
    assert_eq!(thresholds(&probability_first), original_thresholds);
    success(probability_first);
}

#[test]
fn pool_before_calling_uses_exact_probabilities_and_per_mode_coverage() {
    // ML bytes 34 and 161 decode to a sum of exactly 0.765625.
    let fixture = fixture_with_ambiguous_ml([34, 161]);
    let dir = fixture.path();
    let run = |threshold: &str, args: &[&str]| {
        success(run_entropy(
            dir,
            "reads.bam",
            &["--filter-threshold", threshold, "--pool-before-calling"],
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
fn exact_pooling_preserves_the_ml_cutoff_boundary() {
    let fixture = fixture_with_ambiguous_ml([34, 161]);
    let dir = fixture.path();
    rewrite_bam(
        dir,
        "adjust-mods",
        "reads.bam",
        "rounded.bam",
        &["--convert", "h", "m"],
    );
    let pooled = ["--pool-before-calling", "--entropy-mode", "combined"];
    // The original sum is 0.765625. The converted BAM decodes to 0.767578125.
    for (bam, options, cutoff, reads) in [
        ("reads.bam", &pooled[..], "0.765625", "8"),
        ("reads.bam", &pooled[..], "0.766", "7"),
        ("rounded.bam", &[][..], "0.766", "8"),
    ] {
        let output = success(run_entropy(
            dir,
            bam,
            &["--filter-threshold", cutoff],
            options,
        ));
        let counts = output
            .lines()
            .skip(1)
            .map(|r| r.rsplit('\t').next().unwrap())
            .collect_vec();
        assert_eq!(counts, [reads, reads]);
    }
}

#[test]
fn bam_pooling_matches_entropy_on_a_converted_bam() {
    for (ml, cutoff, rounded_reads) in [
        // Rounding makes combined modified C pass this cutoff.
        ([34, 161], "0.766", "8"),
        // Canonical C falls from 0.671875 to 0.669921875 and is filtered.
        ([58, 25], "0.671875", "7"),
    ] {
        let fixture = fixture_with_ambiguous_ml(ml);
        let dir = fixture.path();
        let threshold = ["--filter-threshold", cutoff];
        rewrite_bam(
            dir,
            "adjust-mods",
            "reads.bam",
            "converted.bam",
            &["--convert", "h", "m"],
        );
        let stock = success(run_entropy(dir, "converted.bam", &threshold, &[]));
        let single = success(run_entropy(
            dir,
            "reads.bam",
            &threshold,
            &["--entropy-mode", "combined", "--pool-before-calling=bam"],
        ));
        success(run_entropy(
            dir,
            "reads.bam",
            &threshold,
            &[
                "--entropy-mode",
                "all",
                "--pool-before-calling=bam",
                "-o",
                "all",
            ],
        ));
        let all = fs::read_to_string(dir.join("all/combined_windows.bedgraph"))
            .unwrap();
        for output in [&single, &all] {
            assert_eq!(output.lines().count(), 3);
            for (expected, got) in
                stock.lines().skip(1).zip_eq(output.lines().skip(1))
            {
                let expected = expected.split('\t').collect_vec();
                let got = got.split('\t').collect_vec();
                assert_eq!(&got[..3], &expected[..3]);
                assert_eq!(&got[4..], &expected[4..]);
                assert_eq!(got[5], rounded_reads);
                close(got[3], expected[3].parse().unwrap());
            }
        }
    }
}

#[test]
fn compare_with_entropy_on_rewritten_bams() {
    let fixture = fixture();
    let dir = fixture.path();
    rewrite_bam(
        dir,
        "call-mods",
        "reads.bam",
        "called.bam",
        &["--filter-threshold", "0.8"],
    );
    rewrite_bam(
        dir,
        "adjust-mods",
        "called.bam",
        "combined.bam",
        &["--convert", "h", "m"],
    );
    rewrite_bam(
        dir,
        "adjust-mods",
        "called.bam",
        "5mc.bam",
        &["--ignore", "h"],
    );
    success(entropy(dir, &["--entropy-mode", "all", "-o", "all"]));
    let zero = ["--filter-threshold", "0"];
    // After hard calling, --ignore h maps original C, h and m calls to
    // m probability bytes 0, 128 and 255. Only 255 should count as m.
    let hard_m_only = ["--filter-threshold", "0", "--mod-threshold", "m:0.75"];
    for (mode, bam, decoding) in [
        ("standard", "called.bam", &zero[..]),
        ("5mc", "5mc.bam", &hard_m_only[..]),
        ("combined", "combined.bam", &zero[..]),
    ] {
        let default_entropy = success(run_entropy(dir, bam, decoding, &[]));
        let grouped = fs::read_to_string(
            dir.join(format!("all/{mode}_windows.bedgraph")),
        )
        .unwrap();
        assert_eq!(default_entropy.lines().count(), 3);
        for (rewritten_row, grouped_row) in
            default_entropy.lines().skip(1).zip_eq(grouped.lines().skip(1))
        {
            let rewritten = rewritten_row.split('\t').collect_vec();
            let grouped = grouped_row.split('\t').collect_vec();
            assert_eq!(&rewritten[..3], &grouped[..3]);
            assert_eq!(&rewritten[4..], &grouped[4..]);
            assert_eq!(rewritten[5], "7");
            close(grouped[3], rewritten[3].parse::<f64>().unwrap());
        }
    }

    // A direct conversion on the original probabilities makes the
    // previously ambiguous read pass, even using the same 0.8 cutoff.
    rewrite_bam(
        dir,
        "adjust-mods",
        "reads.bam",
        "raw-combined.bam",
        &["--convert", "h", "m"],
    );
    let raw = success(run_entropy(
        dir,
        "raw-combined.bam",
        &["--filter-threshold", "0.8"],
        &[],
    ));
    let rows = raw.lines().skip(1).collect_vec();
    assert_eq!(rows.len(), 2);
    assert!(rows.iter().all(|row| row.ends_with("\t+\t8")));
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
