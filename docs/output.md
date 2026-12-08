# bbglab/deepUMIcaller: Output

## Introduction

This document describes the output produced by the pipeline.

## Pipeline overview

- [Directory Structure](#directory-structure)
- [Mutations](#mutations)
- [BAM files](#bam-files)
- [Duplex QC metrics](#duplex-qc-metrics)
- [Basic mutations QC](#basic-mutations-qc)
- [Interal processing files](#internal-files)

## Directory Structure

```{console}
{outdir}
├── annotation                          # only if annotate_mutations=true
│   └── <sample>.duplex.filtered.vep.vcf.gz
├── duplex_reads_bam
│   ├── <sample>.sorted.bam
│   └── <sample>.sorted.bam.csi
├── metrics
│   ├── duplex
│   │   ├── fgumi_seqmetrics
│   │   ├── fgumi_seqmetricsontarget
│   │   ├── familymetrics
│   │   ├── familymetricsontarget
│   │   │   ├── <sample>.duplex.pdf
│   │   │   └── metrics_summary.tsv
│   │   ├── familymetricsofftarget
│   │   ├── optimal_sequencing
│   │   │   └── compiled_stats.optimal_sequencing.tsv
│   │   ├── umicollisions
│   │   └── groupreadsbyumi
│   ├── coverage_n_depth
│   │   ├── duplex
│   │   │   ├── computedepth
│   │   │   ├── coverageglobal
│   │   │   ├── coveragetargeted
│   │   │   └── qualimapqcduplex
│   │   ├── all_molecules
│   │   │   ├── discardedcoverageglobal
│   │   │   ├── discardedcoveragetargeted
│   │   │   └── qualimapqcallmolecules
│   │   └── raw
│   │       └── qualimapqcraw
│   ├── fastqc
│   └── mutations
│       ├── mutated_reads
│       ├── mutsperpos
│       ├── mutsperpos_cohort_summary
│       └── sigprofiler
│           ├── all
│           ├── purine
│           └── pyrimidine
├── multiqc
├── mutations_vcf
│   └── <sample>.duplex.filtered.vcf
├── pipeline_info
└── processing_files
    ├── callingvardictduplex
    ├── createbed
    ├── multiqc_duplex
    ├── nsxposition
    ├── readjustregions
    └── sortbamamfiltered
```

## Mutations

Mutations VCF

(optional) Variant annotation

### Key role

- Provides a single-sample VCF with all the mutations detected in duplex reads.
- Filter flags (`low_mappability`, `low_complex_repetitive`, `nanoseq_snp`, `nanoseq_noise`, `n_rich`, `no_pileup_support`, ...) are annotated in the FILTER column of every record; no variant is discarded from the VCF, leaving filter decisions to the user (or to deepCSA downstream).
- For each mutation, four variant allele frequency (VAF) values can be computed:
  - **VAF_vd** — VAF as computed by VarDict at calling time.
  - **VAF** — duplex VAF: ALT duplex consensus reads / all duplex consensus reads at the position (recomputed from `samtools mpileup` over the duplex BAM).
  - **VAF_AM** — all-molecules VAF: ALT consensus reads (duplex + single-strand) / all consensus reads (recomputed from `samtools mpileup` over the all-molecules BAM).
  - **VAF_ND** — no-duplex VAF: ALT non-duplex reads / all non-duplex reads covering the position.
- Each record also carries the mean position in read and the standard deviation of this value. These values can be used to identify potential issues with the calling of certain variants.
- When `annotate_mutations=true`, an Ensembl VEP-annotated VCF is published under `annotation/`.

### Outputs

- mutations_vcf
- annotation (only when `annotate_mutations=true`)

## BAM files

### Key role

- BAM files are essential for the downstream analysis to compute the sequencing depth at each position.
- Having the `amfiltered` BAM file in `processing_files/sortbamamfiltered/` allows you to merge sequencing data from the same sample coming from different libraries and do the calling together.

### Outputs

- duplex_reads_bam
- processing_files/sortbamamfiltered

## Duplex QC metrics

Metrics to assess the quality of the duplex library prep.

### Key role

- MultiQC provides a summary of the several metrics computed in the pipeline and described here below.
- Family metrics plots are key to make decisions on the optimal sequencing based on the sample diversity.
- FASTQC is important for identifying preexisting problems in the sequencing data.
- QualiMap outputs basic coverage, on target percentage, and other metrics of the different aligned BAM files.
- Discarded coverage files provide a view on the regions of the genome where reads are being lost due to poor mapping.
- Compute depth contains the values of depth per position for each sample. (third column of the .tsv files)
- Coverage global includes a summary of the depth per each region in the global_exons_file provided in the pipeline, in this way there is a bit more useful information on the coverage per region.

### Outputs

- fgumi_seqmetrics
- fgumi_seqmetricsontarget

- discardedcoverageglobal
- discardedcoveragetargeted

- familymetrics
- familymetricsontarget
- familymetricsofftarget
- optimal_sequencing
- fastqc

- multiqc

- qualimapqcallmolecules
- qualimapqcduplex
- qualimapqcraw

- computedepth

- coverageglobal

### Examples

#### Family metrics plots

![FamilyMetricsPlotsIDT](images/family_metrics_idt.png)

a-d. Distribution of family sizes of unique molecules in 4 DNA duplex libraries prepared from
different samples. Unique molecules are separated depending on whether (red) or not (black)
they form duplex consensus reads. A vertical blue line represents the mode of the duplex
consensus family sizes. The value of this mode (family size peak) is presented within the legend
box. Numbers at the right side of the plots present key metrics of the duplex consensus building
process. These plots are generated by the deepUMIcaller family metrics module (see
FAMILYMETRICS deepUMIcaller step 12b,d in the Supp. Note 1). While family size distributions
with mode above 4 and from a library with duplicate rate above 75% are deemed good, we
normally request more sequencing from libraries with mode below 10 (as the case shown in panel
a).

#### Off target family metrics plots

`familymetricsofftarget` contains, for each sample, the family size distribution of the reads
that fall outside the target regions (`<sample>.off_target.pdf`). The curves are computed by
subtracting the on target family size distribution from the distribution of all molecules, so
they show the fraction of off target reads as a function of the family size, split by whether
the family forms a duplex consensus read (black) or not (red). The blue dashed line marks the
mode of the duplex family sizes. `curves_summary.tsv` holds the same curves in tabular form for
the whole cohort, with one row per sample, quality level (`allm` and `duplex`) and duplex state,
using the same layout as the `curves_summary.tsv` files of the other family metrics folders.

#### Optimal sequencing

`optimal_sequencing` contains a single cohort table
(`compiled_stats.optimal_sequencing.tsv`) whose main purpose is to tell you **how much extra
sequencing each sample needs** to reach the desired number of duplicated copies per molecule. There will be samples where no more sequencing is required. For each sample it reports:

- `raw_reads` and `current_GBs` — the sequencing already obtained.
- `missing_raw_reads_for_optimal` and `missing_GBs_for_optimal` — the extra raw reads and GBs
  still required. These are the key columns: they are zero when the sample is already
  sequenced enough, and positive otherwise.
- `total_GBs_for_optimal` — the total sequencing the sample would need.
- `all_unique_molecules` — the number of unique molecules in the library.
- `all_duplex_conversion_rate` — the duplex conversion rate at the optimal sequencing level.
- `on_target_unique_molecules_perc` — the fraction of unique molecules that fall on target.
- `amplification_bias_on_off` — the amplification bias between on and off target regions.

Samples with a large `missing_GBs_for_optimal` are the ones that would benefit most from
additional sequencing.

## Basic mutations QC

### Key role

- Quickly assess the quality of the variants called in the duplex reads. Via simple checks such as the plot of position of the variant in the reads and the mutation frequencies per trinucleotide, you can quickly tell if the variants are occurring based on the expected mutational processes or it is enriched in artifacts. You can also compare the variant calls in purine vs pyrimidine sites and see if there is any obvious differences. No apparent differences at this point does not mean that mutations are all clean.

- mutsperpos_cohort_summary includes a representation of the enrichment of mutations at the beginning of the reads for each of the samples in the cohort and for each of the single base substitution types. It also includes a couple of tsv files showing which samples failed the QCs and what are the values of the ratio of mean number of mutations per position found in the first 5 (by default) positions of the read vs the rest of the read.

### Outputs

- mutsperpos_cohort_summary
- mutsperpos
- sigprofiler/all
- sigprofiler/purine
- sigprofiler/pyrimidine

### Examples

#### Mutations per position QCs

![Mutations_per_position_QCs](images/mutation_per_position.png)

a,b. Number of mutations identified at each position of their supporting reads, colored by
nucleotide change type. The black line represents the fraction of mutations identified at each
position.The heatmaps represent the ratio of the mean number of mutations in the first 5 bps of
the read divided by the mean number of mutations per bp in the rest of the positions of the read.
These are computed separately for each possible mutation type and are plotted in the same order
as the legend of the plot. Values greater than 2 indicate the need to carry out further clipping, or
discarding the sample if clipping is not enough to correct the issue. These plots are generated by
deepUMIcaller (see deepUMIcaller Supp. Note 1, steps 43 and 44; and they are stored in
metrics/mutations/ directory). In both cases deepUMIcaller was run with a default trimming of 10
bps at the beginning of the reads.

## Internal files

### Key role

- Each of the following files contains specific information of intermediate processings of the data.

### Outputs

- pipeline_info: compiles basic information of the nextflow run

- callingvardictduplex: contains all the outputs of the variant calling done by VarDict ([click here for more info](https://github.com/AstraZeneca-NGS/VarDictJava))

- createbed: each BED file contains a definition of the regions that have been sequenced in that sample.

- nsxposition: each file has 4 columns: chromosome, position, total_depth (including Ns), and N count.

- readjustregions: this directory contains BED files per sample with information on the regions surrounding mutation calls, targetted regions and others that are used internally for searching and recounting specific mutations. We include it as part of the output just in case it is useful.
