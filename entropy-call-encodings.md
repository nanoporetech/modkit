# Three cytosine entropy tracks from one modBAM

Modkit issue #734 asks for three views of methylation patterns on the same reads. This branch adds one CLI option, `--entropy-mode`. On an indexed joint 5mC/5hmC modBAM, `--entropy-mode all` produces a native track, a 5mC-specific track and a combined modified-C track. The grouped modes use BAM ML precision before confidence calling. Both take the original BAM as input. [Upstream feature request](https://github.com/nanoporetech/modkit/issues/734)

## Command and output

```bash
modkit entropy --in-bam reads.bam --ref reference.fa --cpg \
  --entropy-mode all --header -o entropy_results/
```

| Selection | Competing states on joint C/m/h reads | Output |
|---|---|---|
| Omit the option or use `standard` | C, 5mC, 5hmC | Native Modkit entropy. |
| `5mc` | 5mC versus C + 5hmC | Entropy of 5mC patterns. |
| `combined` | 5mC + 5hmC versus C | Entropy of modified-C patterns. |
| `all` | Each of the three state sets above | One window track per mode. |

A single mode writes windows to stdout or the path given with `-o`. With `--regions`, it follows the existing directory convention. In `all` mode, `-o` names a directory. It contains `standard_windows.bedgraph`, `5mc_windows.bedgraph` and `combined_windows.bedgraph`. Each window row contains chromosome, start, end, entropy, strand and retained-read count.

`--regions regions.bed` also writes `standard_regions.bed`, `5mc_regions.bed` and `combined_regions.bed`. `--prefix sample` with regions prepends `sample_` to each filename. In `all` mode the command checks output paths before creating files. Use `--force` when replacing existing files.

**Migration from the fork prototype.** Replace `--entropy-mode all --pool-before-calling=bam` with `--entropy-mode all`. The same shortcut applies to `5mc` and `combined`. Remove the old pooling flag from scripts. Earlier prototype outputs computed by grouping accepted calls or using unrounded sums can differ at the same cutoff. To reproduce those historical outputs, use the earlier branch revision. [Archived prototype and validation notes](https://github.com/Fu-Yilei/modkit/blob/5de35a122c63d0d62a3bf1025dea9f5713f71577/entropy-call-encodings.md)

## From ML bytes to entropy

1. **Select the confidence thresholds.** Entropy uses a supplied `--filter-threshold` or estimates per-base cutoffs from the original input BAMs using its existing percentile sampler. It shares the resulting caller across selected modes. `--mod-threshold` applies to the modification code entering the caller. For example, the combined modified class uses the threshold for `m`, while native letter-coded `h` uses the threshold for `h`.
2. **Decode each read in the indexed batch.** The existing reader decodes MM/ML and maps read positions to the reference. All requested tracks share that work. Automatic threshold estimation is a separate sampling step and genomic batches can overlap.
3. **Construct the competing states.** Standard mode passes the original probabilities to the native caller. For grouped cytosine modes, `5mc` keeps the 5mC probability and assigns 5hmC to the canonical residual. `combined` adds the 5mC and 5hmC probabilities. Grouped modes recognize both letter codes and the numeric ChEBI equivalents 27551 and 76792. Other reported modifications retain distinct states, and non-cytosine bases use native calling.
4. **Reproduce ML precision in memory.** Use Modkit's own writer and reader conversions on each positive grouped modification probability. For a probability `p`, the byte is `min(255, floor(256 × p))` and the decoded probability is `(byte + 0.5) / 256`. Compute the canonical probability from the residual modified mass after this step. A lone decoded 5mC byte round-trips to itself. An absent or inferred modification has zero mass. An explicitly stored ML byte of zero decodes to 1/512.
5. **Call and filter within each track.** The existing caller chooses the highest-probability state among those meeting their thresholds. A position without a passing call contributes a wildcard. The existing maximum-filtered-position and minimum-coverage rules apply separately in each track. A read can therefore contribute to one track while failing the filters in another. The original motif positions always determine the candidate windows.
6. **Compute read-pattern entropy.** Each track builds its observed patterns and applies Modkit's existing fractional allocation of wildcards. Entropy is the Shannon entropy of the completed patterns divided by the number of motif positions in the window, in bits per motif position. On joint C/m/h input the theoretical per-position maximum is log₂(3) for `standard` and 1 for the two binary tracks. Additional modification states can change that bound.

### A cutoff that distinguishes the implementations

For a CpG with original ML bytes 34 (5mC) and 161 (5hmC), the decoded probabilities are 0.134765625 and 0.630859375. Their exact sum is 0.765625. Physical conversion stores byte 196, which decodes to 0.767578125. With `--filter-threshold 0.766`, standard entropy filters this CpG, `5mc` calls canonical C at 0.865234375, and `combined` calls modified C at 0.767578125. The combined call also passes a cutoff equal to 0.767578125. At 0.768 it is filtered.

Rounding can also lower the canonical probability across a cutoff. For ML bytes 58 and 25, the unrounded canonical residual is 0.671875 and the BAM-rounded residual is 0.669921875. At a cutoff of 0.671875 both in-memory combined calling and the physically converted BAM filter this CpG.

## Implementation map

| File | Change relative to upstream Modkit 0.6.4 |
|---|---|
| [Entropy CLI](modkit-core/src/entropy/subcommand.rs) | Parses the four mode names, obtains the shared thresholds, configures one writer per selected track and dispatches window and region results. |
| [Entropy processing](modkit-core/src/entropy/mod.rs) | Groups probabilities before calling and maintains independent patterns and per-position coverage for each selected track while reading a shared batch. |
| [ML conversion](modkit-core/src/mod_bam.rs) | Shares the existing midpoint decoder with the grouped caller. The existing probability-to-byte function supplies the encoder. |
| [Entropy writers](modkit-core/src/entropy/writers.rs) | Accept per-track destinations and write the native window and region schemas. Zero suppression is per window track. Passing zero-entropy windows still contribute to regional summaries. |
| [Integration tests](modkit/tests/test_entropy_encodings.rs) | Build small indexed modBAMs. Test known pattern frequencies, the CLI and output layout, coverage changes, percentile sampling, physical conversion and the numerical cutoff boundaries. |
| [User guide](book/src/intro_entropy.md) and [CLI reference](book/src/advanced_usage.md) | Document the command, probability conversion, thresholds and output files. |

## Reproducing the combined-track control

Use a separate stock Modkit executable, a coordinate-sorted indexed joint `m`/`h` BAM, its matching FASTA and an existing BED of test regions. Give both entropy runs the same numerical threshold and the same motif, window, coverage and strand settings. Estimating the same percentile again on a converted BAM can select a different number.

```bash
T=0.671875
settings=(--ref reference.fa --regions pilot.bed --cpg --num-positions 4
          --window-size 50 --min-coverage 10 --max-filtered-positions 2
          --filter-threshold "$T" --header --threads 2 --io-threads 2)
modkit-stock adjust-mods reads.bam converted.bam --convert h m --threads 2
samtools index converted.bam
modkit-stock entropy --in-bam converted.bam "${settings[@]}" -o native_combined/
modkit-fork entropy --in-bam reads.bam "${settings[@]}" --entropy-mode all -o all_tracks/
```

Compare `native_combined/windows.bedgraph` with `all_tracks/combined_windows.bedgraph` on chromosome, start, end and strand. Require identical key sets and retained-read counts, and compare scores in bits per CpG. The tolerance used below is `1e-6` for ordinary floating-point variation in Modkit's pattern summation. The `standard` control is stock entropy on the original BAM. The `5mc` control is stock entropy on a BAM that retains every original 5mC probability byte and drops the 5hmC code. Stock `adjust-mods --ignore h` redistributes the removed probability across remaining states, which gives a different 5mC control.

## Automated regression tests

The Rust fixture has eight reads over five CpGs that form two overlapping four-CpG windows. Known read-pattern frequencies give an independent expected entropy for each mode. Tests check the two numerical examples above against an actual `adjust-mods --convert h m` BAM and check 5mC against a separately written m-only BAM. Standalone and `all` outputs are compared on coordinates, strand, read count and score.

The suite also checks wildcard handling, minimum coverage, threshold sampling across multiple input BAMs, inclusive thresholds, per-modification threshold overrides, inferred canonical positions, explicit ML zeros, saturation at 255, ChEBI aliases, additional modification codes, non-cytosine calls, output headers, region summaries, prefixes, zero suppression and existing-file checks.

```bash
cargo test --locked -p modkit --test test_entropy_encodings
RUST_TEST_THREADS=1 cargo test --locked --workspace --no-fail-fast
```

Both executables used Rust 1.90.0 and the same resolved dependencies. This version of the repository ignores `Cargo.lock`. To reproduce the reviewed build from a clean checkout, generate it first.

```bash
CARGO_RESOLVER_INCOMPATIBLE_RUST_VERSIONS=fallback cargo generate-lockfile
cargo update -p scheduled-thread-pool --precise 0.2.7
cargo update -p hts-sys --precise 2.1.1
cargo build --release --locked -p modkit
```

## Pilot validation

Each original ONT pilot covered GRCh38 chr22:20,000,000–20,100,000 (0-based, half-open). The reference yielded 567 candidate windows per tissue, with four consecutive CpGs in at most 50 bp. The minimum per-position coverage was 10 and a read could have up to two filtered positions. Numerical cutoffs came from the original input and were set explicitly in all comparisons.

For each tissue we ran stock Modkit 0.6.4 on the original BAM, the independently prepared m-only BAM and a freshly converted h-to-m BAM. Both fresh conversions passed `samtools quickcheck` and retained the original alignment record counts (557 cerebellum and 558 whole blood). We ran the fork on the original BAM with each mode alone, with all three together and with the mode omitted.

| Tissue | Fixed cutoff | Mode | Eligible windows in fork and stock (of 567) | Maximum absolute score difference, `all` vs stock (bits/CpG) |
|---|---:|---|---:|---:|
| Cerebellum | 0.671875 | Standard | 561 | 0.00000080 |
| Cerebellum | 0.671875 | 5mC | 561 | 0.00000020 |
| Cerebellum | 0.671875 | Combined | 561 | 0.00000012 |
| Whole blood | 0.751953125 | Standard | 525 | 0.00000020 |
| Whole blood | 0.751953125 | 5mC | 551 | 0.00000012 |
| Whole blood | 0.751953125 | Combined | 526 | 0.00000010 |

All 3,285 eligible tissue/mode/window comparisons had identical coordinates, strand and retained-read counts. Each entropy score agreed with its physical control within 0.000001 bits per CpG. The same checks passed for standalone versus all-mode tracks and for the former explicit BAM-precision option versus the simplified command. The emitted combined tracks and the fresh h-to-m controls agreed on all 561 cerebellum and 526 whole-blood windows. They also agreed on the 6 and 41 candidate windows, respectively, that failed coverage.

**Independent check.** For paired m/h bytes, an independent Python implementation predicted the converted byte using `min(255, m_byte + h_byte + 1)`. We compared all 49,437 cerebellum and 61,899 whole-blood read/CpG observations at candidate sites with the physical h-to-m BAMs. Every byte matched. The check reconstructed per-read combined states, enforced the coverage filters and enumerated compatible wildcard completions directly from the byte values. It reproduced all 1,087 eligible combined entropy scores within 0.000001 bits per CpG. Native Modkit also showed last-digit differences on repeated runs of the same converted BAM.

All per-mode regional summary fields agreed with their stock controls (exact for counts and text, within 0.000001 for floating-point fields). A separate 10-kb cerebellum run used strand-specific CpG calls with a base cutoff of 0.72 and an h-specific cutoff of 0.9. Each mode matched its own control for all 18 positive-strand and 20 negative-strand windows.

**Reading regional medians.** Stock commit `5cecc3f` passes coordinate-ordered scores to a percentile routine that expects sorted values. Its `median_entropy` field can therefore select the middle window by coordinate. To obtain the statistical median, take the median of the passing window scores with zero-entropy windows included. [Stock regional summarizer](https://github.com/nanoporetech/modkit/blob/5cecc3fb3a9336068d9e3c68d5c08d678153dd2c/modkit-core/src/entropy/mod.rs)

## Pilot runtime

An earlier build of this branch timed the same BAM-precision algorithm while the pooling flag was still explicit. The measurements below are median wall seconds over 12 warm-cache rounds on the same shared host. Entropy used two compute and two BAM I/O threads. Full conversion includes writing a fresh BAM, indexing it and running native entropy.

| Workflow on the 100-kb interval | Cerebellum (s) | Whole blood (s) |
|---|---:|---:|
| In-memory combined | 2.011 | 2.325 |
| Native entropy on an already converted, indexed BAM | 2.008 | 2.304 |
| Physical conversion + indexing + native entropy | 4.049 | 6.834 |
| All three entropy tracks in memory | 2.918 | 3.034 |

These timings describe the two tested slices. Genome-wide speed and peak memory depend on depth, batching, motif density and thread settings. [Benchmark methods and recorded timings](https://github.com/Fu-Yilei/modkit/blob/5de35a122c63d0d62a3bf1025dea9f5713f71577/entropy-call-encodings.md#timing-bam-precision-at-fixed-cutoffs)
