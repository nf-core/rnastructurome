# nf-core/rnastructurome: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.0.0 - Bronze Junction - [21 December 2026]

Contributors: @Vicbeg, @pmb59.

### `Added`

- A QC gate (`--qc_gate off|warn|stop`, default `warn`) checks post-trim FastQC, mapped reads (from STAR's log on the genome route, as STAR leaves unmapped reads out of its BAM; or mean read depth on viral genomes and with `--qc_gate_on_depth`), the DMS A+C signal and replicate correlation, plus advisory checks on the rf-count mutation profile. Each check is reported as PASS, WARN or FAIL in `pipeline_info/qc_gate/qc_gate_report.tsv` and a MultiQC table; with `--qc_gate stop` the run ends at the first FAIL. Thresholds are set with the `--qc_*` parameters. A check with nothing to measure, such as a replicate correlation that is NaN for every pair or a treated group with no untreated sample of its own, warns instead.
- R2DT diagrams now come with R2DT's RNA 2D JSON layout (`fold/<group>/structures/r2dt/<transcript>.json`), for tools such as RNAcanvas and RNAvigate that draw their own data on the layout.
- Genomes, annotations and transcript FASTAs are pinned for 32 organisms: those most used in chemical probing (human, mouse, zebrafish, budding yeast, _Arabidopsis_, rice and durum wheat) and other common model organisms (among them rat, fruit fly, _C. elegans_, chicken, _Xenopus_, fission yeast, _P. falciparum_, maize and bread wheat; the full list is in `conf/ensembl_genomes.config`): each is downloaded from one genebuild on the accession-keyed Ensembl FTP (`conf/ensembl_genomes.config`) and checked against its `md5sum.txt` (a file missing from `md5sum.txt` stops the run), so runs of the same pipeline version use the same files. Before, every run took the newest Ensembl release. The versions report now gives the pin in place of `current`. Setting `--ensembl_release` to a release number turns the pins off. `--ensembl_genome_pin_overrides` pins chosen organisms to another assembly or genebuild and leaves the other pins in place. Downloads from that FTP are retried with increasing waits, as it drops connections now and then.
- Short dengue strain keys (`dengue_virus_eden2402`, `dengue_virus_eden3295`, `dengue_virus_eden863`, `dengue_virus_eden2270`, `dengue_virus_s16803`) resolve to their GenBank genomes.

### `Changed`

- `rf-fold`'s per-transcript dot plots are now published in `fold/<group>/dp/`, keeping pairs at 10% probability or above. They replace the per-transcript `.bp` arcs in `fold/<group>/bp/`, which held the same pairs with the probability reduced to a colour bin; the merged `transcript_bp/` and `genome_bp/` tracks are unchanged.
- The default `rf-fold` slope/intercept for DMS changes from `4.6`/`-2` to `3.0`/`-0.6`, and the NAI intercept from `-0.8` to `-0.6`. Both were chosen with `rf-jackknife` over public DMS and NAI datasets, scored against comparative (CRW) rRNA and Rfam structures. Refolding whole transcripts, the new DMS default agreed better with the reference structures in 9 of 11 DMS datasets (mean mFMI +0.050), with no dataset worse by more than 0.016; the NAI change gained less (+0.010) and no dataset lost more than 0.016. Results change for DMS and NAI samples; set `--rffold_slope 4.6 --rffold_intercept -2` (DMS) or `--rffold_intercept -0.8` (NAI) to reproduce earlier releases.
- `rf-count` now counts only transcripts with at least as many reads as the lower of `--rfnorm_nan` and `--rfnorm_normfactor_min_coverage` (1000 for MaP and 50 for RT-stop by default), as transcripts with fewer could not get a value in `rf-norm` or `rf-normfactor`; before, every transcript with a read was counted, which on a whole transcriptome took days. A sample with no transcript that deep stops the run with a message saying so. Its per-transcript BAM splits now run in parallel (`-p ${task.cpus}`).

### `Fixed`

- [#34](https://github.com/nf-core/rnastructurome/pull/34) - Normalisation groups are now keyed by `sample_group` and `replicate` as a pair, and `replicate` can no longer contain underscores. Before, the two were joined with `_`, so groups such as `A_rep` + `1` and `A` + `rep_1` were merged and could be paired with the wrong control.
- [#35](https://github.com/nf-core/rnastructurome/pull/35) - The workflow summary in the MultiQC report is now built from the samplesheet as already parsed, instead of a second parse that split on commas. Quoted values, such as a quoted pH, no longer stop the run, and quoted commas no longer shift columns.
- A normalisation factor of 0 or NaN from `rf-normfactor` now stops the run at `RNAFRAMEWORK_RFNORMFACTOR`, with a message naming the treated samples and what to check (their depth, signal and labels) or change (leave them out, or `--rfnorm_use_normfactor false`). Before, each group's `rf-norm` failed with "Normalization factor must be > 0" after three retries, without saying which sample was at fault.
- A gzipped local `--gtf` now goes through `GTF_SANITIZE`, which writes it out as plain text, for every organism. Before, only yeast did, so on the genome route gffread wrote an empty transcript FASTA and STAR rejected the GTF. Its IDs are still rewritten only for yeast, so they keep matching the FASTA.
- RT-stop runs with `--bowtie_all false` no longer fail at alignment: `--strata` is now passed to bowtie only with `-a`, `-m` or `-k` above 1, since bowtie 1 exits on it otherwise.
- A `sample_group`/`replicate` group with more than one treated sample now stops with an error, as groups with more than one control already did. `rf-norm` takes one treated RC file, so every treated sample after the first was silently left out of the reactivities; give runs of the same sample the same `sample` name so they are concatenated.
- `AVERAGE_WIG` now averages replicate WIGs one chromosome at a time instead of loading every replicate genome-wide, which ran out of memory at 96 GB on six human replicates. The output is unchanged.
- `RNAFRAMEWORK_RFCORRELATE` now builds its per-replicate folders with one batched `ln` instead of a `perl` and an `ln` call per transcript XML, which on a whole human transcriptome took over three hours before `rf-correlate` started.
- `RNAFRAMEWORK_RFFOLD` builds its `experiment*/` and expected-transcript folders the same way, as it had the same per-XML loop.
- MaP reads on the default genome route are no longer also counted on overlapping antisense transcripts. STAR's `TranscriptomeSAM` output places each read on every overlapping transcript, on either strand, and `rf-count -m` keeps reverse-strand alignments, so the antisense transcript got the read's mutations complemented (A and C read as T and G). `RSeQC infer_experiment` now runs on the default route too, and stranded MaP samples keep only sense-oriented alignments before `rf-count`. Unstranded MaP samples get a warning. RT-stop samples were not affected, as `rf-count` drops reverse-strand alignments in RT-stop mode.
- `--rfcount_strandedness first|second|unstranded` now overrides the strandedness RSeQC infers, with a warning where they differ; before, it only applied where inference could not run. The new default, `auto`, keeps the inferred value. Inference can call a stranded library unstranded on ncRNA-only references, where reads from unannotated mRNAs overlap only antisense ncRNA records.
- RSeQC strandedness is now called from the reads it can assign to a strand (stranded at 80% agreement, as in nf-core/rnaseq), provided at least half the sampled reads were assigned; with fewer, the assigned minority can point the wrong way, as on chrM-rich libraries against an ncRNA-only reference. Before, a sample needed more than 70% of all reads in one orientation, so reads RSeQC could not assign (those overlapping annotation on both strands) pushed stranded libraries to unstranded: a DMS-MaPseq library with 68% forward, 13% reverse and 19% undetermined reads was called unstranded and kept its antisense alignments.
- MaP reads on the default genome route are no longer given false mutations at their ends. STAR's `TranscriptomeSAM` output defaulted to RSEM-compatible alignments, which extend soft-clipped ends back into the alignment, so `rf-count` scored untrimmed adapter and non-templated bases as mismatches, and which drop every read with an indel. `STAR_ALIGN_MAP` now passes `--quantTranscriptomeSAMoutput BanSingleEnd`, keeping soft clips and indels. On a mitochondrial DMS-MaPseq library with 80% of reads clipped (63 bases on average), 71% of untreated alignments carried a mutation.
- Samples with a denatured control now get cross-experiment normalisation factors. `rf-normfactor` used to crash on a denatured rate of 0 or an RT-stop transcript without stops, leaving `rf-norm` to normalise each sample on its own, and shifted denatured rates after filtering; the RNA Framework update fixes this ([dincarnato/RNAFramework#100](https://github.com/dincarnato/RNAFramework/issues/100)). Bases with a denatured rate of 0 are left out of the factors and reported by `rf-norm` as NaN rather than 0, and factors written after a thread crash are no longer used.
- RDAT files now give the samplesheet `chemical` as the modifier; before, every RDAT said `DMS`.
- `rf-norm`, `rf-wiggle`, toRDAT, `dotplot2bp`, `rf-eval` and `rf-jackknife` no longer use node-local scratch, whose unstaging `ls` failed with "Argument list too long" on references with many transcripts.
- When the RC files of a normalisation group share no transcript (for example each sample probed a different segment), `rf-norm` now normalises each sample on its own instead of the run failing in `rf-normfactor`.
- A sample whose profiles cover no `rf-eval` reference structure now gets an empty `rf-eval` table instead of failing the run.
- `rf-jackknife` now weights every reference structure equally and tests the whole slope and intercept ranges. It used to weight references by their ID order in a multi-reference call, and its default grid stopped at slope 4.8 and intercept -0.2; the RNA Framework update fixes both ([dincarnato/RNAFramework#101](https://github.com/dincarnato/RNAFramework/issues/101)).
- Species in an EnsemblGenomes collection directory (for example most fungi) are now found when resolving a genome or GTF; before, only species directly under a division were.
- Rows that share a `sample` name, which are merged as runs of one sample, must now agree on every column but `sample_id`. Before, only single- versus paired-end was checked, and the merged sample silently took the first row's metadata. Numbers are compared by value, so a pH of `8` and `8.0` agree.
- `rf-normfactor` no longer pools groups from different assays (principle, method, chemical, or DMS at pH 8 and above) for one reference into one set of factors. Before, the first group sorted by file name set the scoring for all of them. Such a reference is now normalised group by group, with a warning, and `--rfnorm_use_normfactor true` stops the run instead.
- A `sample_group` whose replicates come from different references or assays now stops the run before `rf-fold`. Before, they were folded together under the first replicate's metadata.
- A local `--gtf` is no longer replaced by the synthetic GTF made for an NCBI FASTA of the same reference. Two FASTA or GTF files for one reference now stop the run, where before the last one to arrive was used. A genome that is not on Ensembl and comes from NCBI now always takes NCBI's annotation, even when Ensembl has a GTF for the species (as EnsemblBacteria can), since that GTF names other sequences.
- `--rffold_ct` now writes CT files to `fold/<group>/ct/` alongside the dot-bracket, which `rf-fold` always writes. Before, `rf-fold -ct` replaced the dot-bracket, so RDAT conversion, structure plots and R2DT found no structures.
- `--rfjackknife_only_common` no longer drops every transcript: `rf-jackknife` now gets one folder per `rf-norm` group, instead of one per XML file.
- `--rfcount_mask_file` and `--rffold_fold_constraint_file` are now staged as task inputs. Before, their paths were written into the command, so relative paths and files outside the container failed, and `-resume` missed a changed file at the same path.
- RDAT files now follow RDAT 0.34: they start with `RDAT_VERSION`, their data rows are `REACTIVITY:1` and `REACTIVITY_ERROR:1` to match `ANNOTATION_DATA:1`, and values are tab-separated. RDAT readers such as RMDB's `rdat_kit` skipped the old unindexed `REACTIVITY` rows.
- `--rfnorm_nan` is now checked as an integer at launch. Before, a value that was not a number passed validation and stopped the run with `For input string`.
- `--rfnorm_norm_independent` with `rf-normfactor` factors no longer stops `rf-norm`: `rf-normfactor` now also reports one factor per base then, and 90% winsorising factors are passed per base as `A:x:y`. Before, per-base factors were only made for four-base DMS.

### `Parameters`

Most boolean options that were on by default are renamed so that they default to `false`; the behaviour of a run with default settings does not change. Runs that set one of the old names must use the new name, inverted.

| Old parameter                    | New parameter                            |
| -------------------------------- | ---------------------------------------- |
| `--four_base_dms`                | `--skip_four_base_dms`                   |
| `--correlate_replicates`         | `--skip_correlate_replicates`            |
| `--r2dt`                         | `--skip_r2dt`                            |
| `--structextract_plot`           | `--skip_structextract_plot`              |
| `--rffold_use_alifold`           | `--skip_rffold_alifold`                  |
| `--rffold_dotplot`               | `--skip_rffold_dotplot`                  |
| `--rffold_shannon_entropy`       | `--skip_rffold_shannon_entropy`          |
| `--rfjackknife_pool_all`         | `--skip_rfjackknife_pool_all`            |
| `--rfwiggle_report_zeroes`       | `--rfwiggle_skip_zeroes`                 |
| `--rfjackknife_mfmi`             | `--rfjackknife_standard_fmi`             |
| `--rfjackknife_relaxed`          | `--rfjackknife_strict_fmi`               |
| `--rfjackknife_keep_lonelypairs` | `--rfjackknife_drop_lonelypairs`         |
| `--rfeval_ignore_terminal`       | `--rfeval_include_terminal`              |
| `--rfeval_keep_pseudoknots`      | `--rfeval_drop_pseudoknots`              |
| `--rfeval_keep_lonelypairs`      | `--rfeval_drop_lonelypairs`              |
| `--skip_markdup`                 | removed; use `--markdup`                 |
| `--fuzzy_untreated_pairing`      | removed; use `--exact_untreated_pairing` |

### `Dependencies`

- RNA Framework 2.9.8 to 2.9.9, which fixes the `rf-normfactor` and `rf-jackknife` bugs above; it also fixes `rf-correlate` with sample labels containing `:` and `rf-count -om` not converting U to T.
- The RNA Framework containers and conda environments pin ViennaRNA 2.7.2, the version the `rf-fold` DMS and NAI defaults were calibrated with; without the pin RNA Framework 2.9.9 resolves ViennaRNA 2.8.0, which changes `rf-jackknife` results.
- nf-core modules updated: samtools and htslib 1.23.1 to 1.25 (`samtools/coverage` from 1.24), bowtie2 2.5.4 to 2.5.5 with samtools 1.24 in its container, FastQC 0.12.1 to 0.13.0 and gffread 0.12.7 to 0.12.9.

| software      | previously | now    |
| ------------- | ---------- | ------ |
| RNA Framework | 2.9.8      | 2.9.9  |
| samtools      | 1.23.1     | 1.25   |
| htslib        | 1.23.1     | 1.25   |
| bowtie2       | 2.5.4      | 2.5.5  |
| FastQC        | 0.12.1     | 0.13.0 |
| gffread       | 0.12.7     | 0.12.9 |

### `Deprecated`

### `Removed`

- `--skip_markdup` and `--fuzzy_untreated_pairing`, deprecated in v1.1.0, are removed; use `--markdup` and `--exact_untreated_pairing`.
- The samplesheet column `group` is removed from the input schema. It was deprecated and unused, as `rf-norm` groups samples by `sample_group` and `replicate`.

## v1.1.0 - Copper Hairpin - [22 October 2026]

Contributors: @Vicbeg. Reviewers: @vagkaratzas, @piplus2, @nschan, @d4straub.

**Behaviour change:** treated groups whose `sample_group` shares no leading substring with any control now get no control; the reference-wide lone-control fallback is gone. ([#16](https://github.com/nf-core/rnastructurome/pull/16))

### `Added`

- [#19](https://github.com/nf-core/rnastructurome/pull/19) - `--four_base_dms` (default `true`) applies four-base DMS analysis (Mitchell et al., 2023; RNA Framework 2.9.8) to DMS-MaP samples at pH ≥ 8: `rf-count` keeps only G→C/G→T mutations on G and drops indels, and `rf-norm` and `rf-normfactor` normalise each base separately over the whole transcript. These samples always use Mitchell normalisation (`--rfnorm_norm_method` is ignored), and `--rfnorm_score_method` 1 or 2 is rejected at launch. Set it to `false` for the previous all-mutation, single-scale behaviour.
- [#19](https://github.com/nf-core/rnastructurome/pull/19) - `--rffold_use_alifold` (default `true`) folds the replicates of a multi-replicate group together with RNAalifold (`rf-fold -ua`, new in RNA Framework 2.9.8), giving one consensus structure constrained by all their reactivity profiles; set it to `false` for the previous per-replicate RNAfold folding.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `--cutadapt_nextseq_trim` passes Cutadapt `--nextseq-trim` with the given 3′ quality cutoff, stripping the high-quality poly-G tails that 2-colour (NextSeq/NovaSeq) chemistry leaves behind and quality trimming misses.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `--cutadapt_discard_untrimmed` drops reads in which no adapter was found, for short-insert libraries (e.g. tRNA, miRNA) where every genuine read runs into the adapter. It cannot be combined with `--cutadapt_quality_only`.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `--rfcount_map_max_coverage` passes rf-count's `--max-coverage` for MaP samples, downsampling each transcript above the cap (minimum `1000`), so a transcript at extreme depth (e.g. a viral genome at ~10<sup>6</sup>×) counts in hours rather than days. Off by default. Ignored with `--count_genome true`.

### `Changed`

- [#19](https://github.com/nf-core/rnastructurome/pull/19) - With RNA Framework 2.9.8, `rf-fold` draws its SVG structure plots itself, so the pipeline no longer passes it `-vrp` (`--rffold_vienna_rnaplot` still sets `RNAplot` for the ViennaRNA and `rf-structextract` plots).
- [#19](https://github.com/nf-core/rnastructurome/pull/19) - Results change for existing analyses because the two new options above default to `true`: DMS-MaP samples at pH ≥ 8 get four-base DMS reactivities, and groups with more than one replicate get one RNAalifold consensus structure instead of per-replicate RNAfold structures. Set `--four_base_dms false` and `--rffold_use_alifold false` to reproduce earlier releases.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - Fuzzy control pairing now picks the untreated or denatured control whose `sample_group` shares the longest leading substring with the treated group, rather than matching on the first substring only, so each arm of a design such as `HFF_uninfected` / `HFF_HCMV_05hpi` / `HFF_HCMV_72hpi` gets its own control instead of aborting as ambiguous. A lone control is reused across an arm's replicates, and denatured controls are resolved the same way.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `rf-count` now counts only the references that have alignments, instead of running one `samtools view` per FASTA entry; whole-transcriptome runs (~250k human transcripts) previously never finished. RC files therefore list only covered references. The `codon` profile now gives the genome-route `rf-count` task the same resources as the transcriptome-route one.

### `Fixed`

- [#16](https://github.com/nf-core/rnastructurome/pull/16) - Fuzzy control pairing only borrows a control from the same reference, so samples from different organisms can no longer pair.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - A `sample_group`/`replicate` group whose samples come from different organisms now stops with an error instead of pairing them.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - A `sample_group`/`replicate` group with more than one untreated or denatured sample now stops with a clear error instead of crashing; give runs of the same control the same sample name so they are concatenated.
- [#16](https://github.com/nf-core/rnastructurome/pull/16),[#19](https://github.com/nf-core/rnastructurome/pull/19) - `rf-count` no longer dies with "Unable to extract" when any of the first BAM records lacks an MD tag (an unmapped mate is enough), fixed upstream in RNA Framework 2.9.8 ([#98](https://github.com/dincarnato/RNAFramework/issues/98)).
- [#16](https://github.com/nf-core/rnastructurome/pull/16),[#19](https://github.com/nf-core/rnastructurome/pull/19) - `rf-count` no longer hangs at 100% CPU on references containing IUPAC ambiguity codes (e.g. `Y`, `R`); RNA Framework 2.9.8 reads them as `N`, so those positions report no reactivity ([#99](https://github.com/dincarnato/RNAFramework/issues/99)).
- [#19](https://github.com/nf-core/rnastructurome/pull/19) - The run summary in the MultiQC report now reads the samplesheet `pH` (or `--pH`), so DMS runs at pH ≥ 8 report `ACGU` reactive bases and, with four-base DMS, `-nm 4 -4d`; the tools always received the correct arguments.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - R2DT no longer fails on a missing `.command.env` when no sequences are extracted for drawing.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `--rfnorm_norm_method 1` (2-8% normalisation) is accepted again; the launch guard and schema rejected it while `docs/usage.md` documented it.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - The rf-fold flag letters quoted in the `nextflow_schema.json` descriptions of `rffold_unconstrained`, `rffold_vienna_no_lonely_pairs`, `rffold_vienna_constrained`, `rffold_vienna_max_bp_span`, `rffold_fold_constraint_file` and `rffold_dotplot` now match what the pipeline passes (`-i`, `-nlp`, `-hc`, `-md`, `-c`, `-dp`).
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `.bp` arc files list base pairs sorted by position instead of in rf-fold's arbitrary dot-plot order, so reruns give identical files.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `count/rfcount_summary_all_samples.tsv` lists samples in name order instead of the order their `rf-count` tasks finished, so reruns give identical files.
- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `rf-normfactor` no longer silently drops RC files whose sample name starts with a digit (e.g. `125ng_r1.rc`): `rf-rctools index` numifies such a bare filename into an argument index, so the file is now passed with a directory prefix.

### `Removed`

- [#16](https://github.com/nf-core/rnastructurome/pull/16) - `--rffold_vienna_bp_span` and `--rffold_unpaired_constraint_file`, which were declared but never used; rf-fold has no corresponding flags.

### `Dependencies`

- [#19](https://github.com/nf-core/rnastructurome/pull/19) - RNA Framework 2.9.7 to 2.9.8

| software      | previously | now   |
| ------------- | ---------- | ----- |
| RNA Framework | 2.9.7      | 2.9.8 |

### `Deprecated`

- [#20](https://github.com/nf-core/rnastructurome/pull/20) - `--skip_markdup` is replaced by `--markdup` (default `false`) and `--fuzzy_untreated_pairing` by `--exact_untreated_pairing` (default `false`), so boolean options default to `false`. The old names still work, inverted, with a deprecation warning.

## v1.0.0 - [8 September 2026]

Contributors: @Vicbeg, @pmb59. Reviewers: @chriswyatt1, @dialvarezs, @matthdsm, @FernandoDuarteF.

First release of nf-core/rnastructurome, which analyses chemical high-throughput RNA structure-probing data and predicts RNA secondary structures from it. The pipeline covers **SHAPE** and **DMS** chemistries read out by either the **RT-stop** or **mutational profiling (MaP)** principle, and runs in two modes depending on the reference: a **genome** route aligned with STAR and a **transcriptome** route aligned with Bowtie/Bowtie2.

### `Added`

- Single- and paired-end FASTQ input, with re-sequenced samples concatenated automatically.
- Read quality control with [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) before and after adapter and quality trimming with [Cutadapt](https://cutadapt.readthedocs.io/).
- Optional UMI extraction and UMI-aware deduplication with [UMI-tools](https://umi-tools.readthedocs.io/); position-based duplicate removal with [SAMtools markdup](https://www.htslib.org/) is available but off by default.
- Reference genomes and annotations downloaded automatically from [Ensembl](https://www.ensembl.org/), falling back to [NCBI](https://www.ncbi.nlm.nih.gov/datasets/) for bacteria, viruses and other organisms Ensembl does not cover, or supplied directly as local files.
- Genome-route alignment with [STAR](https://github.com/alexdobin/STAR), and transcriptome-route alignment with [Bowtie](https://bowtie-bio.sourceforge.net/) for RT-stop and [Bowtie2](https://bowtie-bio.sourceforge.net/bowtie2/) for MaP.
- BAM sorting, indexing and alignment statistics with [SAMtools](https://www.htslib.org/).
- Per-base reactivity counting with [rf-count](https://rnaframework-docs.readthedocs.io/en/latest/rf-count/), tallying mutations for MaP and RT-stops for RT-stop on transcript coordinates.
- An alternative genome-coordinate counting path with [rf-count-genome](https://rnaframework-docs.readthedocs.io/en/latest/rf-count-genome/), resolving library strandedness with [BEDOPS](https://bedops.readthedocs.io/) and [RSeQC](https://rseqc.sourceforge.net/) and extracting per-transcript reactivity with [rf-rctools](https://rnaframework-docs.readthedocs.io/en/latest/rf-rctools/).
- Reactivity normalisation with [rf-norm](https://rnaframework-docs.readthedocs.io/en/latest/rf-norm/), pairing treated, untreated and denatured samples automatically and selecting scoring and normalisation methods from the controls present.
- Replicate reproducibility QC with [rf-correlate](https://rnaframework-docs.readthedocs.io/en/latest/rf-correlate/), reporting pairwise Pearson and Spearman correlation of reactivity profiles.
- RNA secondary structure prediction across grouped replicates with [rf-fold](https://rnaframework-docs.readthedocs.io/en/latest/rf-fold/), using chemistry- and reagent-aware folding defaults.
- Reactivity, Shannon entropy and base-pair arc tracks in transcript and genome coordinates, generated with [rf-wiggle](https://rnaframework-docs.readthedocs.io/en/latest/rf-wiggle/) and [UCSC wigToBigWig](https://genome.ucsc.edu/).
- 2D structure diagrams coloured by reactivity, drawn with [ViennaRNA](https://www.tbi.univie.ac.at/RNA/) RNAplot and, where a template model exists for the RNA type, with [R2DT](https://github.com/RNAcentral/R2DT) alongside them. R2DT is container-only, so `-profile conda` draws with ViennaRNA alone.
- RMDB-compatible RDAT export combining per-transcript reactivity and structure.
- Optional folding calibration against known structures with [rf-jackknife](https://rnaframework-docs.readthedocs.io/en/latest/rf-jackknife/), which tunes the slope and intercept passed to rf-fold.
- Optional structural-element extraction of high-confidence, low-reactivity and low-Shannon motifs with [rf-structextract](https://rnaframework-docs.readthedocs.io/en/latest/rf-structextract/).
- Optional structure-accuracy evaluation with [rf-eval](https://rnaframework-docs.readthedocs.io/en/latest/rf-eval/), reporting AUROC, DSCI and the unpaired coefficient against an automatic rotation baseline.
- Aggregated quality-control report with [MultiQC](http://multiqc.info/), including alignment, reactivity and replicate-correlation summaries.
- Test profiles for the genome route, the transcriptome route, a prokaryote run with jackknife calibration, and a full-size rice DMS-MaPseq dataset.

### `Fixed`

### `Dependencies`

### `Deprecated`
