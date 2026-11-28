# Review notes for cytosine call encodings in Modkit entropy

The change adds `--entropy-mode standard|5mc|combined|all` and
`--pool-before-calling[=exact|bam]` to `modkit entropy`. A single original modBAM can
produce three tracks. By default the command groups the original confidence
calls. The optional flag groups the decoded probabilities in memory and then
calls each encoding with exact probabilities or BAM ML-byte precision. The implementation and
the baseline comparison use upstream commit
`5cecc3fb3a9336068d9e3c68d5c08d678153dd2c` (Modkit 0.6.4).

## Calling and encoding rules

Modkit reads the original MM/ML tags, estimates its usual thresholds or accepts
explicit thresholds, and calls each observed position. It applies its existing
read-spanning, filtered-position, and minimum-coverage rules. With the
default call order all requested encodings use the same calls and read
membership. Both call orders share the original threshold sampling step.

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
position. Every default encoding receives a wildcard. With
`--pool-before-calling`, combined mode adds 0.55 and 0.40 before calling and
produces a passing modified-C call at 0.95.

| Encoding with `--pool-before-calling` | Probabilities entering the confidence caller on joint C/m/h data |
|---|---|
| `standard` | P(C), P(m), P(h) |
| `5mc` | P(C) + P(h), P(m) |
| `combined` | P(C), P(m) + P(h) |

P(C) is the residual after accounting for all modification codes. Other
modifications remain distinct. Dropping only h from the modified classes in
`5mc` transfers its mass to the residual canonical class. For example,
additional 5-formylcytosine probability continues to compete separately.
The grouped m state uses the threshold for `m`, including when input codes
use ChEBI identifiers. A threshold on `h` applies wherever h remains a
separate state. Automatic sampling uses the original input distribution
once across the requested modes. Missing calls and confidence failures
within each encoding follow the existing wildcard rules.

The bare pooling flag uses exact probabilities. With
`--pool-before-calling=bam`, Modkit first sums the probabilities in each
grouped modification state. For each explicit probability `p`, it uses
its ML encoder to obtain the byte `min(255, floor(256 × p))` and its
decoder to retrieve `(byte + 0.5) / 256`. The canonical probability is
the residual after decoding. Inferred canonical calls and missing
modification states have no stored ML byte. On joint letter-coded m/h
inputs this gives the combined caller the same probabilities as
`adjust-mods --convert h m` followed by reading the converted BAM. Use the
same numerical thresholds for that comparison.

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
| 2. Decode each read once per batch | Each existing indexed window batch reads and aligns modifications from each BAM once. In default mode one call set supplies all encodings. With probability pooling, each requested encoding receives its own call set and window coverage counters from the same decoded positions. Indexed batches can overlap and automatic threshold estimation is a separate sampling step. |
| 3. Encode the retained patterns | A per-window map assigns symbols to observed modification codes. Codes that share a state in the selected encoding get the same symbol. Canonical calls use the existing canonical symbol and filtered calls use the existing wildcard. |
| 4. Calculate window and regional results | Each selected encoding passes its patterns to the existing entropy calculation. Each region receives its own summary of the window scores for that encoding. Results retain the existing column order and floating-point precision. |
| 5. Write one track per encoding | Single-mode genome output supports stdout or a file. All-mode output uses a directory. Output buffers are flushed explicitly and write errors propagate to the command. The new multi-file path checks for existing destinations before opening the first file and uses exclusive creation unless `--force` is set. |
| 6. Check scientific and CLI behavior | Portable tests exercise exact pattern distributions, wildcard handling, minimum coverage, automatic and fixed filtering, multiple inputs, region statistics, output naming and overwrite behavior. Bounded ONT pilots compare against the unmodified executable and an independent calculation. |

The main code changes are in the following files.

- The CLI, output layout and dispatch of each result to its writer are in
  [entropy/subcommand.rs](modkit-core/src/entropy/subcommand.rs).
- The shared code-to-state mapping, exact summation, confidence calling
  and window pattern accumulation are in [entropy/mod.rs](modkit-core/src/entropy/mod.rs).
- The in-memory precision option and the MM/ML reader share the same midpoint
  decoder. The in-memory option and BAM writer also use the existing
  `prob_to_qual` encoder. [ML probability conversion](modkit-core/src/mod_bam.rs)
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

To apply the original cutoff to the pooled probabilities on each read, run

```bash
modkit entropy --in-bam reads.bam --ref reference.fa --cpg \
  --entropy-mode all --pool-before-calling --threads 8 --header -o pooled_results/
```

| Invocation | Output |
|---|---|
| Omitted mode or `--entropy-mode standard` | Native window output to stdout or `-o FILE`. With `--regions`, the usual windows and region files. |
| `--entropy-mode 5mc` or `combined` | The same output interface as a single standard run. |
| `--entropy-mode all -o DIR` | `standard_windows.bedgraph`, `5mc_windows.bedgraph`, `combined_windows.bedgraph`. |
| `--entropy-mode all --regions BED -o DIR` | The three window files plus `standard_regions.bed`, `5mc_regions.bed`, `combined_regions.bed`. A supplied region prefix is prepended to all six names. |

Window columns are chromosome, zero-based start, exclusive end, entropy,
strand and number of retained reads. To compare tracks, join by chromosome,
start, end and strand. When grouping existing calls with default zero handling,
the keys and retained-read counts match across modes. Probability pooling
can change which calls pass, which spanning reads contribute, and which
windows pass minimum coverage. With `--drop-zeros`, an encoding omits a
window whose entropy is zero in that encoding. Regional statistics still
include every coverage-eligible window, including those zeros.

## Portable regression tests

The complete workspace rerun passed 190 tests with zero failures and 14
existing tests marked ignored.
All eight encoding CLI tests and three core tests for state mapping,
pooling precision and confidence calling passed. The optimized binary built
successfully and the repository's CI formatter, nightly-2025-09-04, passed
its workspace check. An earlier run failed the existing
`test_repair_regression`, whose comparison keys records by read name even
when two alignments share that name. Both BAMs had matching alignment
multisets. The repair test passed in isolation and in the full rerun.
The existing `test_pileup_no_filt` and `test_pileup_with_header` write to
the same temporary filename. A concurrent run hit that collision during
BAM-precision validation. The full-suite command below runs the tests
serially.

```bash
cargo test --locked -p modkit --test test_entropy --test test_entropy_encodings
cargo test --locked -p mod_kit --lib entropy::
RUST_TEST_THREADS=1 cargo test --locked --workspace
```

The integration fixture contains eight reads spanning five CpGs, which form
two overlapping four-CpG windows. Six reads have complete strong calls, one
read has a single ambiguous CpG and one read has five ambiguous CpGs.

| Check | Expected result |
|---|---|
| Default call order, fixed cutoff 0.80 | The read with five ambiguous CpGs is discarded. Seven reads contribute to both windows in all three encodings. |
| First window with a wildcard | The complete reads have one C, two m and three h calls at the variable CpG. The wildcard splits across its observed states. The three-state weights are proportional to 4, 7 and 10. The 5mc weights are 4.5 and 2.5, and the combined weights are 1.5 and 5.5. Each expected score is calculated from these weights and divided by four. |
| Second window | Its variable CpG has four m and three h calls. Standard and 5mc retain that diversity. Combined entropy is zero. |
| Write BAMs with `call-mods` and `adjust-mods`, then run default `entropy` | Calling at 0.80 before conversion reproduces the two window scores and seven retained reads for each encoding. Converting `h` to `m` on the original BAM first makes the eighth read pass both windows at the same cutoff. The portable test invokes these existing subcommands from the package under test. The pilot below also exercises a separately built upstream binary. |
| Minimum coverage of seven | The first CpG has six valid calls. Exactly the second window passes in every output. |
| Repeated BAM input and automatic filtering | The same fixture supplied twice produces one estimated threshold report in each invocation. The cutoff agrees between the two call orders. The default call order retains 14 reads per window in each encoding. |
| Region output with a prefix and `--drop-zeros` | Standard and 5mc write two windows, combined writes one. All three summaries include both eligible windows and retain the same read counts. |
| Output collisions | A missing output directory argument, a file used as a directory, and an existing destination without `--force` return errors. The pre-existing file survives the collision check. `--force` replaces it. |
| Modification identity | Core unit tests cover SAM letters, both numeric equivalents, and preservation of other modification codes. |
| Exact sums and the cutoff boundary | In a second version of the fixture the ambiguous observations have m/h ML bytes 34 and 161. Their exact sum of 0.765625 passes a cutoff of 0.765625 and fails at 0.766. A one-byte BAM round trip would decode the sum as 0.767578125. |
| BAM precision at a cutoff | The tests physically convert the fixture, index the BAM, and compare its native entropy scores, coordinates and read counts with both `combined` and `all` on the original input. Bytes 34 and 161 yield a newly accepted modified call at 0.766. Bytes 58 and 25 yield a newly filtered canonical call at 0.671875. Core tests cover stored ML bytes 0 and 255, a sum of one, implicit canonical calls and missing modification states. |
| Mode-specific coverage and regional scores | With the second fixture at 0.671875 the standard track retains seven reads, and both pooled tracks retain eight. With minimum coverage eight, only the pooled tracks report the two windows. Their regional scores and read counts agree with the individual runs and the expected pattern frequencies. |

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

## Validation of default calling on ONT data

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
Both are compared with the fork's default call-first `combined` track.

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

## Validation of exact probability pooling

The optimized binary ran `--entropy-mode all --pool-before-calling` on the
two original ONT pilots. It estimated the original cutoff once per input.
A separate Python/pysam calculation scanned the FASTA for four consecutive
CpGs spanning at most 50 bp, obtaining 567 candidate windows per tissue.
At each aligned site the validator expressed the decoded ML probabilities
as integers in units of 1/512, added the probabilities in each encoding, and
applied the inclusive cutoff. It handled both read orientations, excluded
spanning reads with more than two unknown calls, required ten valid calls
at each CpG, and enumerated compatible patterns for the entropy calculation.

| Original input | Original cutoff | Standard windows | Pooled 5mc windows | Pooled combined windows |
|---|---:|---:|---:|---:|
| Cerebellum | 0.671875 | 561 | 561 | 561 |
| Whole blood | 0.751953125 | 525 | 551 | 526 |

All eligible coordinates and read counts matched exactly. Each of the 3,285
window scores agreed within 0.000001 bits per CpG. Running pooled combined
alone with the explicit original cutoff reproduced the combined track from
the three-mode run. An independent single-m BAM retaining the original m
probabilities reproduced both pooled 5mc tracks with the same cutoff.

To measure the effect of the new option directly, we compared the combined
track from each call order on the original BAM at the same cutoff. In
cerebellum, 437 of 561 shared windows changed by more than 0.000001 bits
per CpG (258 increased and 179 decreased). The median absolute change
among those 437 windows was 0.1113 bits per CpG. In whole blood, 372 of
525 shared windows changed (222 increased and 150 decreased), with a
median absolute change of 0.0794 bits per CpG among the 372. One additional
blood window met coverage with pooling and has no paired score difference.

At one cerebellum read position, the m/h ML bytes were 34 and 161. Their
decoded probabilities sum to exactly 0.765625. The pooled caller accepts
that modified-C state at 0.671875. The four-CpG window containing this
observation had 51 retained reads in both call orders. Its combined score
changed from 0.168074 to 0.275700 bits per CpG.

A stock `adjust-mods --convert h m` BAM stores the sum in a fresh ML byte.
For this example the byte decodes to 0.767578125. We separately checked
the stock scores against calculations using those one-byte probabilities.
At the same original cutoff, exact pooling and the stock converted BAM
reported the same sets of combined windows. The new in-memory scores and
the stock scores differed by over 0.000001 bits per CpG at 178 of 561
cerebellum windows and 33 of 526 whole-blood windows. The per-window read
counts differed at 105 and 17 windows, respectively. The integer calculation
reproduced both results from the original bytes by including the stock BAM
encoding step only for that control.

### Regional median in the upstream baseline

The independent check also uncovered a pre-existing issue in the stock
regional summary. Upstream commit `5cecc3f` passes scores in genomic order
to a percentile function that expects sorted values. Its `median_entropy`
field therefore reflects the middle window by coordinate (or the average of
the two middle windows). For example, the 561 cerebellum standard scores
have a median of 0.16973849 and the stock summary reports 0.9075823.
Both call orders use this regional summarizer. The statistical median can
be calculated from the eligible window scores with zero-entropy windows
included. The independent checks above verified those individual scores
and their read counts.

## Validation of BAM precision against converted BAMs

For each original 100-kb pilot, stock Modkit 0.6.4 wrote a fresh
`adjust-mods --convert h m` BAM. Both BAMs passed `samtools quickcheck`,
were indexed and retained every alignment (557 cerebellum and 558 blood).
Stock `entropy` ran twice on each converted file. The feature ran directly
on the original file in both `combined` and `all` modes. Every command
used the original input's fixed numerical cutoff, four CpGs in at most
50 bp, minimum coverage 10, and at most two filtered positions per read.
The reference sequence yielded 567 candidate windows per tissue.

| Pilot | Fixed cutoff | Emitted by both | Skipped by both | Window read-count mismatches | Scores within 0.000001 bits per CpG | Largest absolute difference, single combined mode (bits per CpG) |
|---|---:|---:|---:|---:|---:|---:|
| Cerebellum | 0.671875 | 561 | 6 | 0 | 561 / 561 | 0.00000015 |
| Whole blood | 0.751953125 | 526 | 41 | 0 | 526 / 526 | 0.00000018 |

Chromosome, start, end and strand matched for every emitted window. The
combined track from `all` also matched stock within the same tolerance at
every window (largest differences 0.00000012 and 0.00000016 bits per CpG).
The previously identified cerebellum window starting at 20,016,991 now
has 47 reads and 0.0634696 bits per CpG in both workflows. The exact-sum
control still gives 49 reads and 0.03593154 bits per CpG for that window.

The single combined command and stock printed identical scores at 422 of
561 cerebellum windows and 432 of 526 blood windows. Two stock runs on the
same physical BAM printed identical scores at 419 and 423 windows,
respectively. Native entropy accumulates fractional pattern weights and
entropy terms in single precision using hash-map iteration order. The
largest stock-to-stock differences were 0.00000015 and 0.00000012 bits per
CpG. The comparison therefore records both strict equality and absolute
error.

An independent Python/pysam check computed the converted ML byte from each
pair of original bytes as `min(255, m_byte + h_byte + 1)` and compared it
with the actual byte in the stock-converted BAM at the same read and CpG.
All 49,437 cerebellum and 61,899 blood observations in the candidate CpGs
matched exactly. Independently constructing each read pattern, applying
the coverage rules and enumerating wildcard completions reproduced all
1,087 eligible scores within 0.000001 bits per CpG.

For a fixed-cutoff comparison on a joint m/h modBAM, `modkit-stock` below
is the upstream executable and `modkit-fork` is this branch. Use
`T=0.751953125` for the blood pilot.

```bash
T=0.671875
settings=(--ref reference.fa --regions pilot.bed --cpg --num-positions 4
          --window-size 50 --min-coverage 10 --max-filtered-positions 2
          --filter-threshold "$T" --threads 2 --io-threads 2 --header)
modkit-stock adjust-mods original.bam converted.bam --convert h m --ff
samtools index converted.bam
modkit-stock entropy --in-bam converted.bam "${settings[@]}" -o stock/
modkit-fork entropy --in-bam original.bam "${settings[@]}" \
  --entropy-mode combined --pool-before-calling=bam -o in_memory/
```

## Runtime and memory of default calling on the cerebellum pilot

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

## Runtime and memory with probability pooling

The same 100-kb cerebellum comparison was repeated with
`--pool-before-calling` on every invocation. The median of three warm-cache
rounds was 2.46 seconds for all three tracks together and 6.12 seconds
for three sequential single-mode commands (2.49×). Median peak resident
memory was 299.1 MiB for the combined invocation and 299.2 MiB for the
largest single-mode process. Window coordinates and read counts matched
the validated run in every round. The largest absolute difference in any
timed window or regional entropy field was 0.0000008 bits per CpG.

## Timing BAM precision at fixed cutoffs

Each 100-kb pilot ran on the optimized executable built from commit
`530e002`. The table gives median elapsed seconds over 12 warm-cache
rounds after one excluded warm-up per workflow. Each round used the same
chromosome 22 reference, four-CpG windows, a 50-bp maximum span, minimum
coverage 10, and up to two filtered positions per read. The cutoff was
0.671875 for cerebellum and 0.751953125 for whole blood.

| Workflow | Cerebellum (s) | Whole blood (s) |
|---|---:|---:|
| Combined, group the original confidence calls | 1.931 | 2.254 |
| Combined, exact probability pooling | 1.995 | 2.497 |
| Combined, BAM-precision probability pooling | 2.011 | 2.325 |
| Native entropy step on the converted BAM alone | 2.008 | 2.304 |
| Convert h to m, index the new BAM, and run native entropy | 4.049 | 6.834 |
| All three tracks, exact probability pooling | 2.830 | 3.180 |
| All three tracks, BAM-precision probability pooling | 2.918 | 3.034 |

Exact and BAM-precision commands ran consecutively with each first in six
rounds. Workflow groups rotated and the tissue order alternated. In the
combined runs, rounding took longer in six of 12 cerebellum pairs and two
of 12 blood pairs. The median percentage changes within pairs were +1.0%
and −9.0% in wall time, and +0.1% and +0.4% in process CPU time.
Median peak resident memory was about 299 MiB for both precisions.
These timings include the effect of any calls that changed at the cutoff.

Starting from an indexed original BAM, the complete conversion workflow
took 2.01 times as long as in-memory BAM precision in cerebellum and
2.94 times as long in blood. With an indexed converted BAM already
available, the entropy step took about as long as in-memory BAM precision.
For the complete workflow each repetition wrote a fresh BAM with the same
optimized Modkit executable and indexed it with `samtools index -@ 2` before
running native entropy. Timings ended at command completion. Result checks
and temporary-file cleanup took place afterward.

All workflows ran sequentially on the same shared Intel Xeon E5-2670 v3
host, restricted to six cores on one socket. Entropy used two compute and
two BAM I/O threads, and `adjust-mods` used two threads. Each timed result
reproduced the validated coordinates and read counts for its own workflow.
The largest absolute difference across timed combined scores was
0.00000023 bits per CpG. The comparison covers these two pilot subsets.
