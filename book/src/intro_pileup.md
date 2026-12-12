# Constructing bedMethyl tables.

A primary use of `modkit` is to create summary counts of modified and unmodified bases in an extended [bedMethyl](https://www.encodeproject.org/data-standards/wgbs/) format.
bedMethyl files tabulate the counts of base modifications from every sequencing read over each aligned reference genomic position.
In order to create a bedMethyl table, your modBAM must be aligned to a reference genome or transcriptome.
Although not required, providing a reference and using the `--modified-bases` option will provide the clearest results with the best computational performance.
Only **primary alignments** are used in generating the table, it is recommended to mark duplicate alignments before running as multiple primary alignments can be double counted.

## Recommended usage

> [!IMPORTANT]
> Changes for v0.6.0+

For best performance use the `--modified-bases` option with the base modifications you intend to analyze. 

For example:
```bash
modkit pileup \
  path/to/reads.bam \
  path/to/output.bed.gz \
  --modified-bases 5mC 5hmC \
  --reference path/to/reference.fasta \
  --log path/to/log.txt \ # optional, recommended
  --bgzf \ # optional
```

> [!TIP]
> Note when using a **transcriptome-aligned** modBAM (for direct RNA), pass the `--preload-references` flag to increase performance.

Passing `--modified-bases` not required, but directs Modkit to use optimized routines which will lead to better efficiency.
This option _does_ require a FASTA reference, and will only emit bedmethyl records for base modifications to the primary sequence base in the reference.
For example, a command with the option `--modified-bases 5mC 5hmC 6mA` will _not_ have 6mA records on reference Cytosine locations where a read has a C>A mismatch nor 5mC/5hmC records at reference Adenine locations.
For more details on how this option changes results from previous versions see [migrating to v0.6.0+](./migrating_060.md).

A subset of the base modifications present in the modBAM can specified
For example, passing the option `--modified-bases 5mC` when the modBAM contains 5mC and 5hmC calls will only produce 5mC records.

> [!NOTE]
> If the reference FASTA does not have an index at `path/to/reference.fasta.fai` one will be created.

### Syntax of `--modified-bases`
You may pass the "long name" such as "5mC" or a primary base and the "short name" separated by a `:`.
For example, `--modified-bases 5mC 5hmC 6mA` and `--modified-bases C:m C:h A:a` are equivalent.
ChEBI codes can also be used.
For example, a to make a pileup for a modBAM with direct RNA reads you may use: `--modified-bases A:17596 A:69426 A:a C:m C:19228 G:19229`.

> [!TIP]
> If you don't know which modified bases are present in your modBAM run: `modkit modbam check-tags $bam --head 100`.

> [!IMPORTANT]
> If you have a modBAM with very high sequencing depth (>60,000X) use the `--high-depth` argument. See [limitations](./limitations.md) for details.

### Running without a reference
A reference and `--modified-bases` is not required, for example:

```bash
modkit pileup path/to/reads.bam output/path/pileup.bed --log-filepath pileup.log
```

This command will produce a bedMethyl record for every position in the reference for which there is at least one base modification call (either modified or unmodified).
This invocation may be slower than using `--modified-bases` with a reference.

In both cases, a single file (described [below](#description-of-bedmethyl-output)) with base count summaries will be created.

The program performs best-practices filtering and manipulation of the raw data stored in the input file.
For further details see [filtering modified-base calls](./filtering.md).


## Common options that change how base modifications are tabulated

### Narrowing output to CpG dinucleotides

For user convenience, the counting process can be modulated using several additional transforms and filters.
The most basic of these is to report only counts from reference CpG dinucleotides, this behavior is enabled by passing the `--cpg` flag.
Any motif can be used see [below](#narrowing-output-to-specific-motifs).

```bash
modkit pileup path/to/reads.bam output/path/pileup.bed \
  --cpg \
  --modified-bases 5mC 5hmC \
  --ref path/to/reference.fasta
```

### Specifying `--combine-mods` and/or `--combine-strands` to simplify output

With palindromic motifs, base modification counts can be summed across strands with `--combine-strands`:

```bash
modkit pileup \
  path/to/reads.bam \
  output/path/pileup.bed \
  --modified-bases 5mC 5hmC \
  --cpg \
  --combine-strands \
  --ref path/to/reference.fasta \
```
Note that the strand field of the output will be marked as '.' indicating that the strand information has been lost.

Finally, `--combine-mods` can be used to produce a bedMethyl with binary "modified/not-modified" counts and percentages:

```bash
modkit pileup \
  path/to/reads.bam \
  output/path/pileup.bed \
  --modified-bases 5mC 5hmC \
  --combine-mods \
  --ref path/to/reference.fasta \
  [--cpg] \  # optional
  [--combine-strands] \ #optional
```

As can be seen in the above example, these flags can be combined to generate the following output types (flags in `[braces]` indicate that it is optional):
1. Nothing: All modifications at each, stranded, position.
1. `--cpg`: Narrow output to only CpGs.
1. `--combine-mods [--cpg]`: sum counts of all modification types together.
1. `--combine-strands --cpg [--combine-mods]`: Sum (+)-strand and (-)-strand counts onto the (+)-strand position.

To restrict output to only certain CpGs, pass the `--include-bed` option with the CpGs or regions to be used, see [this page](./intro_include_bed.md) for more details.

```bash
modkit pileup path/to/reads.bam output/path/pileup.bed \
  --modified-bases 5mC 5hmC \
  --cpg \
  --ref path/to/reference.fasta \
  --include-bed path/to/my_cpgs.bed
```

### Narrowing output to specific motifs

By default, `modkit` will output a BED row for all genomic positions where there is at least one base modification for the reference base in the input modBAM.
We define a motif as a short DNA sequence potentially containing [degenerate codes](https://en.wikipedia.org/wiki/Nucleic_acid_notation).
To ease downstream analysis, the `--motif <Motif> <offset, 0-based>` option can be used to pre-filter and annotate the bedMethyl rows.
The `--cpg` flag is a alias for `--motif CG 0` where the sequence motif is `CG` and the offset is `0`, meaning pileup base modification counts for the first `C` in the motif on the top strand the second `C` (complement to `G`) on the bottom strand.
Another example may be `--motif GATC 1`, signaling to pileup counts for the `A` in the second position on the top strand and the `A` in the third position on the bottom strand.

When multiple motifs are specified the `name` column ([column 4](#bedmethyl-column-descriptions)), will indicate which motif the counts are tabulated for.
For example, if `--motif CGCG 2 --motif CG 0` are passed you may see lines such as:

```text
oligo_741_adapters  39 40 m,CG,0   4	-	39	40	255,0,0	4 100.00 4 0 0 0 0 0 0
oligo_741_adapters  39 40 m,CGCG,2 4	-	39	40	255,0,0	4 100.00 4 0 0 0 0 0 0
```

The `--combine-strands` flag can be combined with `--motif` however all motifs must be reverse-complement palindromic (`CG` _is_ a palindrome but `CHH` is not).
Only one motif at a time is supported with `--combine-strands` is used (see [limitations](./limitations.md) for details).

## Partitioning reads based on phasing information with `--phased`

If you have a modBAM with phased reads containing a `HP` tag. These can be partitioned into separate bedMethyl files on output by passing the `--phased` flag.

```bash
modkit pileup path/to/reads.bam output/directory/ \
  --cpg --modified-bases 5mC 5hmC --ref <reference.fasta> --phased
```
The output will be 3 files: `hp1.bedmethyl`, `hp2.bedmethyl`, and `combined.bedmethyl`.
hp1.bedmethyl and hp2.bedmethyl contain counts for records with `HP=1` and `HP=2` tags, respectively. combined.bedmethyl contains counts for all modBAM records.

For more information on the individual options see the [Advanced Usage](./advanced_usage.md) help document.

## Description of bedMethyl output.

Below is a description of the bedMethyl columns generated by `modkit pileup`. A brief description of the
bedMethyl specification can be found on [Encode](https://www.encodeproject.org/data-standards/wgbs/).

### Definitions:

* N<sub>mod</sub> - Number of calls passing filters that were classified as a residue with a specified base modification.
* N<sub>canonical</sub> - Number of calls passing filters were classified as the canonical base rather than modified. The
exact base must be inferred by the modification code. For example, if the modification code is `m` (5mC) then
the canonical base is cytosine. If the modification code is `a`, the canonical base is adenine.
* N<sub>other mod</sub> - Number of calls passing filters that were classified as modified, but where the modification is different from the listed base (and the corresponding canonical base is equal). For example, for a given cytosine there may be 3 reads with
`h` calls, 1 with a canonical call, and 2 with `m` calls. In the bedMethyl row for `h` N<sub>other_mod</sub> would be 2. In the
`m` row N<sub>other_mod</sub> would be 3.
* N<sub>valid_cov</sub> - the valid coverage. N<sub>valid_cov</sub> = N<sub>mod</sub> + N<sub>other_mod</sub> + N<sub>canonical</sub>, also used as the `score` in the bedMethyl
* N<sub>diff</sub> - Number of reads with a base other than the canonical base for this modification. For example, in a row
for `h` the canonical base is cytosine, if there are 2 reads with C->A substitutions, N<sub>diff</sub> will be 2.
* N<sub>delete</sub> - Number of reads with a deletion at this reference position
* N<sub>fail</sub> - Number of calls where the probability of the call was below the threshold. The threshold can be
set on the command line or computed from the data (usually failing the lowest 10th percentile of calls).
* N<sub>nocall</sub> - Number of reads aligned to this reference position, with the correct canonical base, but without a base
modification call. This can happen, for example, if the model requires a CpG dinucleotide and the read has a
CG->CH substitution such that no modification call was produced by the basecaller.

### bedMethyl column descriptions.

| column | name                         | description                                                                     | type  |
|--------|------------------------------|---------------------------------------------------------------------------------|-------|
| 1      | chrom                        | name of reference sequence from BAM header                                      | str   |
| 2      | start position               | 0-based start position                                                          | int   |
| 3      | end position                 | 0-based exclusive end position                                                  | int   |
| 4      | modified base code and motif | single letter code for modified base and motif when more than one motif is used | str   |
| 5      | score                        | equal to N<sub>valid_cov</sub>                                                  | int   |
| 6      | strand                       | '+' for positive strand '-' for negative strand, '.' when strands are combined  | str   |
| 7      | start position               | included for compatibility                                                      | int   |
| 8      | end position                 | included for compatibility                                                      | int   |
| 9      | color                        | included for compatibility, always 255,0,0                                      | str   |
| 10     | N<sub>valid_cov</sub>        | see definitions above.                                                          | int   |
| 11     | percent modified             | (N<sub>mod</sub> / N<sub>valid_cov</sub>) * 100                                 | float |
| 12     | N<sub>mod</sub>              | see definitions above                                                           | int   |
| 13     | N<sub>canonical</sub>        | see definitions above                                                           | int   |
| 14     | N<sub>other_mod</sub>        | see definitions above                                                           | int   |
| 15     | N<sub>delete</sub>           | see definitions above                                                           | int   |
| 16     | N<sub>fail</sub>             | see definitions above                                                           | int   |
| 17     | N<sub>diff</sub>             | see definitions above                                                           | int   |
| 18     | N<sub>nocall</sub>           | see definitions above                                                           | int   |

## bedRMod output

> [!IMPORTANT]
> Changes for v0.6.5

The bedRMod specification includes multiple header lines which all start with the `#` character.
Enabling this output can be done by passing `--bedrmod` on the command line, keep in mind that this flag requires `--modified-bases` and `--ref`.
Although this output specification is intended for direct RNA base modifications, some of the header fields may be generally useful.
In addition to the header, the bedRMod output adds several per-position modification score columns to the standard bedMethyl columns, described below.

### Output files

bedRMod output cannot be written to stdout.
The `out_bed` argument is used as a prefix and two files are written:

| file             | contents                                                                                                            |
|------------------|---------------------------------------------------------------------------------------------------------------------|
| `<out>.bedrmod`  | Final output: bedRMod header lines, a column-name header line, and the 18 bedMethyl columns plus 6 extra columns.     |
| `<out>.bed`      | Intermediate output with the 18 bedMethyl columns plus `score_bayesian`, `score_kl`, and `max_pred_qual` (columns 19-21). |

The `.bedrmod` file is the one you will usually want; `score_native`, `kl_frequency_delta`, and `rank` are only in that file because they are computed after all positions have been processed (see [score_native](#score_native) below).

### Header lines

| header line                 | value                                                                                                                                                   | option                      |
|-----------------------------|---------------------------------------------------------------------------------------------------------------------------------------------------------|-----------------------------|
| `fileformat`                | always `bedRModv2`                                                                                                                                      |                             |
| `organism`                  | NCBI taxonomic identifier (default `unknown`)                                                                                                           | `--organism`                |
| `modification_type`         | e.g. `RNA` (default `RNA`)                                                                                                                              | `--modification-type`       |
| `modification_names`        | comma-separated `<code>:<MODOMICS name>:<primary base>` for each of the `--modified-bases`                                                              | `--modomics-code`           |
| `assembly`                  | genome assembly (default `unknown`)                                                                                                                     | `--assembly`                |
| `annotation_source`         | annotation source (default `unknown`)                                                                                                                   | `--annotation-source`       |
| `annotation_version`        | annotation version (default `unknown`)                                                                                                                  | `--annotation-version`      |
| `sequencing_platform`       | sequencing platform (default `ont`)                                                                                                                     | `--sequencing-platform`     |
| `basecalling`               | defaults to the `basecall_model` and `modbase_models` found in the `DS` field of the BAM `@RG` header line, empty if they cannot be found               | `--basecalling`             |
| `bioinformatics_workflow`   | defaults to the `modkit` command line                                                                                                                   | `--bioinformatics-workflow` |
| `experiment`                | experimental protocol information (default empty)                                                                                                       | `--experiment`              |
| `external_source`           | `Databank:ID` of the data (default empty)                                                                                                               | `--external-source`         |

The MODOMICS names for common RNA modification codes are filled in automatically.
For other codes, pass `--modomics-code <code> <MODOMICS short name> <primary base>`, for example `--modomics-code a m6A A`.
`modkit` will exit with an error if a MODOMICS name cannot be found for one of the `--modified-bases`.

### Columns

Columns 1-18 follow the [bedMethyl column descriptions](#bedmethyl-column-descriptions) above with one difference: column 10 is total coverage instead of N<sub>valid_cov</sub>.

| column | name                 | description                                                                                                                | type  |
|--------|----------------------|----------------------------------------------------------------------------------------------------------------------------|-------|
| 5      | score                | unchanged, equal to N<sub>valid_cov</sub>                                                                                  | int   |
| 10     | coverage             | total coverage, N<sub>valid_cov</sub> + N<sub>fail</sub>                                                                   | int   |
| 11     | percent_modified     | unchanged, (N<sub>mod</sub> / N<sub>valid_cov</sub>) * 100                                                                 | float |
| 19     | score_bayesian       | Bayesian estimate of the probability that the modification is present at this position, scaled to 0-1000                   | float |
| 20     | score_kl             | modification confidence score based on the information content (KL-divergence) of the per-read calls, scaled to 0-1000     | float |
| 21     | score_native         | equally weighted combination of scaled coverage, fraction modified, and `rank`, between 0 and 1                            | float |
| 22     | kl_frequency_delta   | (`score_kl` / 1000 - N<sub>mod</sub> / N<sub>valid_cov</sub>) * 100                                                        | float |
| 23     | max_pred_qual        | largest probability (as a 0-255 quality value) for this modification code among the reads at this position                | int   |
| 24     | rank                 | `max_pred_qual` binned into 16 levels, 0-15                                                                                | int   |

### Score details

The extra columns are calculated from the base modification probabilities of all reads with a modification call at the position, **including calls that fail the pass threshold** (N<sub>fail</sub>).
So these scores do not change when you change `--filter-threshold` or `--mod-threshold`; only the count columns do.
Reads with a deletion, a different base, or no modification call do not contribute.
Probabilities are stored in the modBAM as integer qualities _q_ in 0-255 and are converted to probabilities as _p_ = (_q_ + 0.5) / 256.
When a read has no explicit probability for a modification code (for example, a residue skipped in an MM tag using the implicit `.` mode), it contributes a probability of 0 for that code.

#### score_bayesian

This score estimates the probability that at least one read at the position carries the modification.
It is calculated separately for each modification code at each position:

1. Collect the probability _p_ of the modification code from each of the _N_ reads.
2. Find the probability at the `--bayes-percentile` quantile of these values (default 0.9).
   Reads at or above this threshold form the "modified" group, and reads below it form the "unmodified" group.
3. Calculate a prior "quality" score from the mean and population standard deviation of each group:
   _p_<sub>score</sub> = 0.6 &middot; mean<sub>mod</sub> + 0.2 &middot; (1 - sd<sub>mod</sub>) + 0.2 &middot; (1 - sd<sub>unmod</sub>).
   If the modified group is empty, sd<sub>mod</sub> is taken as 1. If the unmodified group is empty, sd<sub>unmod</sub> is taken as 0.
4. Build a Beta-style prior from an effective coverage _n_ = max(_N_, 5):
   &alpha; = max(1, log<sub>10</sub>(_n_ + 1) &middot; _p_<sub>score</sub>), &beta; = _n_ / _p_<sub>score</sub>.
5. Shrink each read's probability toward the prior: _p&#771;_ = (&alpha; + _p_) / (&alpha; + &beta; + 1).
6. The score is the probability that at least one read is modified:
   `score_bayesian` = 1000 &middot; (1 - &prod;<sub>reads</sub> (1 - _p&#771;_)).

Positions with low coverage, low-confidence calls, or widely varying calls are therefore shrunk toward lower scores.

#### score_kl

This score uses how informative (confident) each read's call is.
For each read at the position, with _K_ modification codes for the primary base (so _K_ + 1 classes including canonical):

1. Calculate the KL-divergence (in bits) of the read's probability distribution over the _K_ + 1 classes from a uniform distribution, &sum;<sub>k</sub> _p_<sub>k</sub> log<sub>2</sub>(_p_<sub>k</sub> &middot; (_K_ + 1)).
   Add this to the total evidence and to the evidence of the read's most likely (argmax) class.
2. Add log<sub>10</sub>(1 - _p_<sub>argmax</sub>) to a running sum for the argmax class.

Then, for each class _k_, with _E_<sub>k</sub> the evidence for the class, _E_ the total evidence, _L_<sub>k</sub> the sum of log<sub>10</sub>(1 - _p_<sub>argmax</sub>), and _N_<sub>reads</sub> the number of reads at the position:

&emsp; _x_<sub>k</sub> = (_L_<sub>k</sub> / _N_<sub>reads</sub>) &middot; (1 + 10<sup>2(_E_<sub>k</sub> / _E_ - 1)</sup>)

&emsp; `score_kl` = 1000 &middot; (1 - 10<sup>_x_<sub>k</sub></sup>), clamped to the range 0-1000.

The score is high when many reads confidently call the modification, and when those reads carry most of the evidence at the position.

#### kl_frequency_delta

The difference, in percentage points, between `score_kl` (as a fraction) and the fraction of valid calls that are modified (`percent_modified` / 100).
Positive values mean the KL score is higher than the observed modification frequency.

#### max_pred_qual and rank

`max_pred_qual` is the largest modification probability quality (0-255) for this modification code among the reads at the position.
`rank` bins this value:

| max_pred_qual | rank |   | max_pred_qual | rank |
|---------------|------|---|---------------|------|
| < 217         | 0    |   | 231-232       | 7    |
| 217           | 1    |   | 233-235       | 8    |
| 218-220       | 2    |   | 236-238       | 9    |
| 221-222       | 3    |   | 239-240       | 10   |
| 223-225       | 4    |   | 241-243       | 11   |
| 226-227       | 5    |   | 244-245       | 12   |
| 228-230       | 6    |   | 246-248       | 13   |
|               |      |   | 249-250       | 14   |
|               |      |   | > 250         | 15   |

#### score_native

An equally weighted combination of coverage, modification frequency, and rank:

&emsp; `score_native` = &frac13; &middot; cov<sub>s</sub> + &frac13; &middot; _f_ + &frac13; &middot; rank<sub>s</sub>

where:
* cov<sub>s</sub> is log<sub>2</sub>(coverage + 1), with coverage from column 10, min-max scaled
* _f_ is `percent_modified` / 100
* rank<sub>s</sub> is `rank`, min-max scaled

The minimum and maximum for scaling are taken over all records **for the same modification code** in the output, so `score_native` is relative to the other positions in the same run.
Each term is clamped to 0-1.

### bedRMod options

| option                 | default | description                                                                                                         |
|------------------------|---------|---------------------------------------------------------------------------------------------------------------------|
| `--bayes-percentile`   | 0.9     | quantile of the per-read probabilities used to split reads into "modified" and "unmodified" groups for `score_bayesian` |

The remaining bedRMod options set header values, see [Header lines](#header-lines) above.
The `--bedrmod` flag cannot be combined with `--with-header`, `--combine-strands`, `--combine-mods`, or `--phased`.

More details about bedRMod can be found [here](https://dieterich-lab.github.io/euf-specs/bedRModv2.pdf).


## Performance considerations 
> [!IMPORTANT]
> Changes for v0.6.0

As of version 0.6.0 the efficiency of `pileup` has been greatly improved.
As a result, fewer threads are often required to get high throughput.
For example, increasing threads beyond 8 a 40X human genome BAM will often not yield much benefit.
