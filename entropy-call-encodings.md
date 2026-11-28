# Review notes for cytosine call encodings in Modkit entropy

The change adds `--entropy-mode standard|5mc|combined|all` to `modkit entropy`.
It measures how the same reads look when called 5hmC has its own label, shares
a label with canonical C, or shares a label with 5mC. The implementation and
the baseline comparison use upstream commit
`5cecc3fb3a9336068d9e3c68d5c08d678153dd2c` (Modkit 0.6.4).

## Calling and encoding rules

Modkit reads the original MM/ML tags, estimates its usual thresholds or accepts
explicit thresholds, and calls each observed position. It applies its existing
read-spanning, filtered-position, and minimum-coverage rules. All requested
encodings use the resulting calls and read membership. Under automatic
filtering the BAM sampling step is shared as well.

| Original call | `standard` | `5mc` | `combined` |
|---|---|---|---|
| Canonical C | Canonical C | Non-5mC | Canonical C |
| 5mC (`m`) | 5mC | 5mC | Modified C |
| 5hmC (`h`) | 5hmC | Non-5mC | Modified C |
| Filtered or missing position | `*` | `*` | `*` |
| Additional modification code | Original code | Original code | Original code |

For cytosine-only data from a joint 5mC/5hmC caller, the latter two encodings
have two states. Inputs with additional modification codes can have a larger
alphabet. The cytosine encodings recognize numeric ChEBI codes 27551 (5mC)
and 76792 (5hmC). Standard mode follows the original code identities,
including the representation used in the input. Uppercase `C` in an MM
modification code retains its SAM meaning of an unspecified cytosine
modification. [SAM optional fields specification](https://samtools.github.io/hts-specs/SAMtags.pdf)

For example, a read can assign probabilities of 0.05 to C, 0.55 to 5mC, and
0.40 to 5hmC. With a uniform cutoff of 0.80 the original caller filters this
position. Every encoding receives a wildcard. Adding 0.55 and 0.40 before
calling would produce a passing modified-C call at 0.95. The fork implements
the first interpretation, which lets each mode use exactly the same coverage.

Each encoding builds its own read-pattern frequencies before computing
Shannon entropy. A wildcard contributes fractional counts to the compatible
patterns in that encoding. For instance, with C, m, and h observed at one
position, the wildcard can match three states in the standard alphabet and
two in either grouped alphabet. This order matters when reproducing the
calculation independently. The reported unit is bits per motif position. For
complete uniform patterns, the theoretical ceilings are log2(3) bits per
position for three states and 1 bit per position for two states.

## Implementation plan and changes

| Step | Implementation |
|---|---|
| 1. Select the encodings | The CLI expands the requested mode into an ordered list. The default is `standard`. `all` selects standard, 5mc, then combined. |
| 2. Call and select reads once | Each indexed window batch uses the existing BAM reader, threshold caller and pattern accumulator. Reads, strand handling, wildcards, and per-position coverage are established before the calculation branches. The existing indexed batches can overlap, and automatic threshold estimation is a separate sampling step. |
| 3. Encode the retained patterns | A per-window map assigns symbols to observed modification codes. Codes that share a state in the selected encoding get the same symbol. Canonical calls use the existing canonical symbol and filtered calls use the existing wildcard. |
| 4. Calculate window and regional results | Each selected encoding passes its patterns to the existing entropy calculation. Each region receives its own summary of the window scores for that encoding. Results retain the existing column order and floating-point precision. |
| 5. Write one track per encoding | Single-mode genome output supports stdout or a file. All-mode output uses a directory. Output buffers are flushed explicitly and write errors propagate to the command. The new multi-file path checks for existing destinations before opening the first file and uses exclusive creation unless `--force` is set. |
| 6. Check scientific and CLI behavior | Portable tests exercise exact pattern distributions, wildcard handling, minimum coverage, automatic and fixed filtering, multiple inputs, region statistics, output naming and overwrite behavior. Bounded ONT pilots compare against the unmodified executable and an independent calculation. |

The main code changes are in the following files.

- The CLI, output layout and dispatch of each result to its writer are in
  [entropy/subcommand.rs](modkit-core/src/entropy/subcommand.rs).
- The code-to-state mapping and reuse of retained `GenomeWindow` read
  patterns are in [entropy/mod.rs](modkit-core/src/entropy/mod.rs).
- Window and region writers open the selected paths, write complete rows and
  report final flush errors in [entropy/writers.rs](modkit-core/src/entropy/writers.rs).
- The executable-level regression tests generate and index a small modBAM in a
  temporary directory. [Entropy encoding integration tests](modkit/tests/test_entropy_encodings.rs)
- The user guide includes the output schema, flags and examples. The entropy
  help section in the CLI reference reflects the binary's help text.
  [Entropy chapter](book/src/intro_entropy.md) · [CLI reference](book/src/advanced_usage.md#entropy)

## Running the feature

For three genome-wide tracks from one indexed input BAM, run

```bash
modkit entropy --in-bam reads.bam --ref reference.fa --cpg \
  --entropy-mode all --threads 8 --header -o entropy_results/
```

For region summaries as well as windows, run

```bash
modkit entropy --in-bam reads.bam --ref reference.fa --cpg \
  --regions regions.bed --prefix sample --entropy-mode all \
  --threads 8 --header -o region_results/
```

| Invocation | Output |
|---|---|
| Omitted mode or `--entropy-mode standard` | Native window output to stdout or `-o FILE`. With `--regions`, the usual windows and region files. |
| `--entropy-mode 5mc` or `combined` | The same output interface as a single standard run. |
| `--entropy-mode all -o DIR` | `standard_windows.bedgraph`, `5mc_windows.bedgraph`, `combined_windows.bedgraph`. |
| `--entropy-mode all --regions BED -o DIR` | The three window files plus `standard_regions.bed`, `5mc_regions.bed`, `combined_regions.bed`. A supplied region prefix is prepended to all six names. |

Window columns are chromosome, zero-based start, exclusive end, entropy,
strand and number of retained reads. To compare tracks, join by chromosome,
start, end and strand. With default zero handling, the keys and retained-read
counts match across modes. With `--drop-zeros`, an encoding omits a window
whose entropy is zero in that encoding. Regional statistics still include
every coverage-eligible window, including those zeros.

## Portable regression tests

The full workspace run passed 185 tests with zero failures. Fourteen existing
tests were marked ignored. All five new CLI tests and the new code-mapping
unit test ran. The optimized binary built successfully and the repository's
CI formatter, nightly-2025-09-04, passed its workspace check.

```bash
cargo test --locked -p modkit --test test_entropy --test test_entropy_encodings
cargo test --locked -p mod_kit --lib entropy::
cargo test --locked --workspace
```

The integration fixture contains eight reads spanning five CpGs, which form
two overlapping four-CpG windows. Six reads have complete strong calls, one
read has a single ambiguous CpG and one read has five ambiguous CpGs.

| Check | Expected result |
|---|---|
| Fixed cutoff 0.80 | The read with five ambiguous CpGs is discarded. Seven reads contribute to both windows in all three encodings. |
| First window with a wildcard | The complete reads have one C, two m and three h calls at the variable CpG. The wildcard splits across its observed states. The three-state weights are proportional to 4, 7 and 10. The 5mc weights are 4.5 and 2.5, and the combined weights are 1.5 and 5.5. Each expected score is calculated from these weights and divided by four. |
| Second window | Its variable CpG has four m and three h calls. Standard and 5mc retain that diversity. Combined entropy is zero. |
| Write BAMs with `call-mods` and `adjust-mods`, then run default `entropy` | Calling at 0.80 before conversion reproduces the two window scores and seven retained reads for each encoding. Converting `h` to `m` on the original BAM first makes the eighth read pass both windows at the same cutoff. The portable test invokes these existing subcommands from the package under test. The pilot below also exercises a separately built upstream binary. |
| Minimum coverage of seven | The first CpG has six valid calls. Exactly the second window passes in every output. |
| Repeated BAM input and automatic filtering | The same fixture supplied twice produces one estimated threshold report and 14 retained reads per window in each encoding. |
| Region output with a prefix and `--drop-zeros` | Standard and 5mc write two windows, combined writes one. All three summaries include both eligible windows and retain the same read counts. |
| Output collisions | A missing output directory argument, a file used as a directory, and an existing destination without `--force` return errors. The pre-existing file survives the collision check. `--force` replaces it. |
| Modification identity | Core unit tests cover SAM letters, both numeric equivalents, and preservation of other modification codes. |

The repository specifies Rust 1.90.0 and ignores `Cargo.lock`. When resolving
from a fresh checkout for this review, two transitive dependencies required
compatible versions. Both the base executable and the feature used the same
lockfile. To reproduce the resolver setup used for validation, run

```bash
CARGO_RESOLVER_INCOMPATIBLE_RUST_VERSIONS=fallback cargo generate-lockfile
cargo update -p scheduled-thread-pool --precise 0.2.7
cargo update -p hts-sys --precise 2.1.1
cargo build --release --locked -p modkit
```

For a fixed zero cutoff use `--filter-threshold 0`. On this base revision
the entropy subcommand accepts `--no-filtering` but still enters threshold
estimation. Both executables logged an estimated C cutoff of 0.9941406 on
the same small fixture with that flag. The new encodings use the existing
caller under either invocation.

## Validation on ONT data

Two indexed ONT modBAM subsets cover the same 100-kb interval on human
chromosome 22. Both used four CpGs per window, a 50-bp maximum span, minimum
coverage 10, up to two filtered positions per read, and the 10th-percentile
confidence filter. Data remained local. Only aggregate results are reported.

| Pilot | Shared threshold | Passing windows in each mode | Largest absolute difference from the independent calculation, in bits per CpG |
|---|---:|---:|---:|
| Cerebellum | 0.671875 | 561 | 0.000000742 |
| Whole blood | 0.7519531 | 525 | 0.000000271 |

- Across 1,086 windows, `all` and the corresponding single-mode invocations
  produced identical coordinates, strands and read counts. All window scores
  agreed within 0.000001 bits per CpG. Standard-mode output also agreed with an
  unmodified build of the same upstream commit within that tolerance.
- Regional summaries were compared field by field. Window counts, read
  counts and identifiers matched exactly. Differences in entropy summary
  fields were below 0.000001 bits per CpG.
- A separate Python/pysam calculation took two inputs from Modkit's output,
  the reported window coordinates and the original confidence cutoff. For each
  window it read the original BAM's m/h ML bytes, decoded each probability as
  `(byte + 0.5) / 256`, obtained canonical probability by subtraction, and
  projected calls on both read orientations onto the reference CpGs. It
  independently applied the cutoff and read and coverage rules, grouped the
  calls for each encoding, split each wildcard equally among observed states
  at that position, and calculated Shannon entropy of the read patterns
  divided by four. It reproduced all read counts and all 3,258 scores. The
  comparison covered 22,143 retained read-window patterns containing a
  wildcard. The same read can occur in several windows. This check starts
  after threshold estimation and window discovery.
- A separate 10-kb check used strand-specific CpG motifs, a fixed threshold
  of 0.72 and an h-specific threshold of 0.90. All modes matched baseline
  coordinates and read counts across 18 positive-strand and 20 negative-strand
  windows.
- Three additional synthetic mixtures, each with 20 reads, reproduced all
  nine analytical expectations from their original BAMs.

## Validation with rewritten BAMs

An unmodified build of Modkit 0.6.4 wrote new BAMs with `call-mods` and
`adjust-mods` and ran default `entropy` on each. The fork ran
`--entropy-mode all` directly on each original BAM. Both sides used the same
region and window settings. The two inputs had explicit, paired `m` and
`h` tags. All rewritten
BAMs passed `samtools quickcheck`, indexed successfully and retained all 557
cerebellum or 558 whole-blood alignments.

For the cerebellum example below, `modkit` is the upstream executable and
`modkit-fork` is the feature executable. Use the cutoff reported for the
original input by the first command (0.671875 here, 0.7519531 for whole blood).

```bash
common=(--ref chr22.fa --regions pilot.bed --cpg --num-positions 4
        --window-size 50 --min-coverage 10 --max-filtered-positions 2
        --threads 2 --header)
modkit-fork entropy --in-bam original.bam "${common[@]}" \
  --filter-percentile 0.1 --entropy-mode all -o fork_results

cutoff=0.671875
modkit call-mods original.bam called.bam --filter-threshold "$cutoff"
modkit adjust-mods called.bam called.combined.bam --convert h m
modkit adjust-mods called.bam called.5mc.bam --ignore h
for bam in called.bam called.combined.bam called.5mc.bam; do
  samtools index "$bam"
done

modkit entropy --in-bam called.bam "${common[@]}" \
  --filter-threshold 0 -o stock_standard
modkit entropy --in-bam called.combined.bam "${common[@]}" \
  --filter-threshold 0 -o stock_combined
modkit entropy --in-bam called.5mc.bam "${common[@]}" \
  --filter-threshold 0 --mod-threshold m:0.75 -o stock_5mc
```

`call-mods` writes the winning class as a hard call and marks filtered
positions as unknown. The original biological confidence cutoff is applied
at that step. The subsequent entropy commands use zero as their base cutoff.
In `--convert h C`, uppercase `C` means an unspecified cytosine modification.
The 5mC control uses `--ignore h`, which redistributes the h probability.
On these hard-called joint m/h BAMs, the resulting m byte
was 0 for a called C, 128 for a called h and 255 for a called m. We verified
this mapping at all 353,646 explicitly retained read positions across the two
pilots. The `m:0.75` setting decodes only the 255 class as m and allows the other two
classes to be called canonical. The fork groups the labels directly.

| Pilot | Matched windows per mode | Scores compared across three modes | Windows with different read counts in any mode | Largest absolute score difference, bits per CpG |
|---|---:|---:|---:|---:|
| Cerebellum | 561 | 1,683 | 0 | 0.00000080 |
| Whole blood | 525 | 1,575 | 0 | 0.00000020 |

All coordinates and strands matched. In the region summaries, all count
fields matched and the largest absolute entropy difference was 0.00000040
bits per CpG.

We also tested the common two-command workflow that merges probabilities in
the **original** BAM before calling. The first entropy run below reuses the
original cutoff. The second estimates a new cutoff from the converted input.
Both are compared with the fork's `combined` track.

```bash
modkit adjust-mods original.bam raw.combined.bam --convert h m
samtools index raw.combined.bam
modkit entropy --in-bam raw.combined.bam "${common[@]}" \
  --filter-threshold "$cutoff" -o raw_fixed
modkit entropy --in-bam raw.combined.bam "${common[@]}" \
  --filter-percentile 0.1 -o raw_percentile
```

| Pilot | Cutoff on converted BAM | Fork windows | Stock windows | Shared windows | Shared windows with different read counts | Shared windows with different scores |
|---|---|---:|---:|---:|---:|---:|
| Cerebellum | Original, 0.671875 | 561 | 561 | 561 | 287 | 471 |
| Whole blood | Original, 0.7519531 | 525 | 526 | 525 | 235 | 376 |
| Cerebellum | Re-estimated, 0.7246094 | 561 | 556 | 556 | 421 | 442 |
| Whole blood | Re-estimated, 0.8496094 | 525 | 320 | 320 | 178 | 232 |

Scores are counted as different when the absolute difference exceeds 0.000001
bits per CpG. Adding m and h probabilities can change which bases pass or
which state wins even at a fixed cutoff. Re-estimating the percentile on the
converted BAM can also change which windows meet minimum coverage.

## Runtime and memory on the cerebellum pilot

The optimized executable ran on the 100-kb interval with the chromosome 22
reference sequence, two compute threads and two BAM I/O threads. Each timing
included startup, reference loading, automatic confidence estimation,
calculation and writing the window and region files. After one warm-up, three
rounds varied the order of the four invocations. The comparison used the same
executable and input for all runs.

| Median across three rounds | `--entropy-mode all` | Three sequential single-mode runs |
|---|---:|---:|
| Wall time | 2.39 s | 6.09 s in total |
| Peak resident memory | 299.0 MiB | 299.0 MiB, highest single process |

The ratio of median wall times was 2.55 on this interval. All three timed
all-mode runs reproduced the validated window and regional output to within
0.000001 bits per CpG. The six cerebellum result files together occupied
62,499 bytes. The command reads the original BAM throughout and writes its
result tables directly. These measurements cover a small region on a shared
Linux host. Genome-wide elapsed time and peak memory are still unmeasured.
