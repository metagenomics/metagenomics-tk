# Binning 

The binning module groups together assembled contigs to create bins representing genomes.
Depending on whether ONT, short-read, hybrid and/or multi-sample binning should be executed, 
multiple binning configurations are offered.

For multi-sample binning, a group of samples must first be configured. 
If one of these samples fails QC or assembly, leaving only one sample per group,
then the sample is switched from multi-sample binning to per-sample binning.

## Short Read 

For short-read data the Toolkit supports MetaBAT2, SemiBin2, MetaBinner and QuickBin.
Every binning tool that is specified in the `binning` section of the configuration file is executed.

### Input

=== "Example command with optional single-end reads (Metabat2)"

    ```
    ---8<--- "scripts/modules/binning/test_binning.sh:func"
    ```

=== "Example command with optional single-end reads (QuickBin)"

    ```
    ---8<--- "scripts/modules/binning/test_binning_quickbin.sh:func"
    ```

=== "TSV table short read"

    ```TSV
    ---8<--- "test_data/binning/samples.tsv"
    ```

=== "TSV table unpaired short read"

    ```TSV
    ---8<--- "test_data/binning/samplesUnpaired.tsv"
    ```

=== "TSV table for contigs"

    ```TSV
    ---8<--- "test_data/binning/assembly.tsv"
    ```

### MetaBinner

[MetaBinner](https://github.com/ziyewang/MetaBinner) is an ensemble binner that combines coverage and k-mer composition profiles.
It is enabled by adding a `metabinner` section to the `binning` configuration:

```YAML
steps:
  binning:
    metabinner:
      minContigLength: 500
      kmerSize: 4
```

where

  * `minContigLength` is the minimum length of a contig. Shorter contigs are not used for binning.

  * `kmerSize` is the k-mer size that is used for creating the k-mer composition profile.

MetaBinner needs a lot of memory and is therefore executed on the `highmemLarge` flavor (see [resources](../configuration.md#configuration-of-computational-resources-used-for-pipeline-runs)).

### QuickBin

QuickBin is the binner of the [BBTools](https://sourceforge.net/projects/bbmap/) suite.
It is enabled by adding a `quickbin` section to the `binning` configuration:

```YAML
steps:
  binning:
    quickbin:
      additionalParams: " mincontig=100 minseed=2500 "
```

where `additionalParams` are parameters that are passed directly to QuickBin.

### Output

#### Contig Coverage

CoverM is executed on all alignment files to provide basic contig coverage information.
The output consists of two files. One file contains the output of all CoverM's default methods.
The other file contains metabat-specific metrics offered by CoverM.

`contigCoverage/*_default_coverm_coverage.tsv`

: The following methods are used as parameters for CoverM to produce this file `mean trimmed_mean variance length count reads_per_base rpkm tpm`.

`contigCoverage/*_metabat_coverm_coverage.tsv`

: The parameter for CoverM is just `metabat`. 

#### Alignment

`contigMapping/*.bam`

: Alignment file containing the alignment of reads mapped back to the assembly.

`contigMapping/*_unmapped.fq.gz`

: Reads that could not be mapped back.

#### Genome Coverage

CoverM is executed on all alignment files to provide basic coverage information of all generated genomes.
Every file is based on a CoverM method `mean trimmed_mean variance length count reads_per_base rpkm tpm`.

`genomeCoverage/*_count.tsv`

`genomeCoverage/*_mean.tsv`

`genomeCoverage/*_relative_abundance.tsv`

`genomeCoverage/*_rpkm.tsv`

`genomeCoverage/*_tpm.tsv`

`genomeCoverage/*_trimmed_mean.tsv`

#### Read Mapping Quality

`readMappingQuality/*_flagstat.tsv`

: Samtools flagstat output

`readMappingQuality/*_flagstat_failed.tsv`

: Samtools flagstat output of failed reads in horizontal format.

`readMappingQuality/*_flagstat_passed.tsv`

: Samtools flagstat output of passed reads in horizontal format.

#### Binning Tool Output

The output always has the same directory structure for all binning tools:

Example Semibin2:

`semibin2/*_bin.*.fa`

: Generated bins.

`semibin2/*_bin_contig_mapping.tsv`

: Bin to contig mapping.

`semibin2/*_bins_stats.tsv`

: Basic sequence stats produced by `seqkit`. 

`semibin2/*_contigs_depth.tsv`

: Output of the jgi_summarize_bam_contig_depths file.

`semibin2/*_notBinned.fa`

: Contigs that could not be binned.

## ONT

For Nanopore data the Toolkit supports MetaBAT2 and MetaCoAG.

### Input

=== "Command for Nanopore reads (Metabat2)"

    ```BASH
    ---8<--- "scripts/modules/binning/test_binningONT.sh:func"
    ```

=== "TSV table reads"

    ```TSV
    ---8<--- "test_data/binningONT/samplesONT.tsv"
    ```

=== "TSV table for contigs"

    ```TSV
    ---8<--- "test_data/binningONT/assemblyONT.tsv"
    ```

=== "TSV for quality of ONT reads"

    ```TSV
    ---8<--- "test_data/binningONT/quality.tsv"
    ```

### Output

The output is the same as for short read data. 

## Multi-sample Binning Short Read

For short read multi-sample data the Toolkit supports SemiBin2.

### Input

=== "Command for short reads (SemiBin2)"

    ```BASH
    ---8<--- "scripts/modules/binning/test_multiBinning.sh:func"
    ```

=== "TSV for quality of paired reads"

    ```TSV
    ---8<--- "test_data/multiBinning/samples.tsv"
    ```

=== "TSV for quality of unpaired reads"

    ```TSV
    ---8<--- "test_data/multiBinning/samplesUnpaired.tsv"
    ```

=== "TSV for contigs"

    ```TSV
    ---8<--- "test_data/multiBinning/assembly.tsv"
    ```

=== "TSV for group information"

    ```TSV
    ---8<--- "test_data/multiBinning/groups.tsv"
    ```

### Output

In addition to the files produced for short read data, the following files are also created:

#### Concatenated Assembly Alignment

`concatenatedAssemblyMapping/*.bam`

: This alignment file contains the mapping of reads from each sample back to the concatenated assembly, which consists of all the assemblies specified in the groups file.

`concatenatedAssemblyMapping/*_unmapped.fq.gz`

: Reads that could not be mapped back.

## Multi-sample Binning ONT

### Input

=== "Command for Nanopore reads (SemiBin2)"

    ```BASH
    ---8<--- "scripts/modules/binning/test_multiBinningONT.sh:func"
    ```

=== "TSV for ONT reads"

    ```TSV
    ---8<--- "test_data/multiBinningONT/samplesONT.tsv"
    ```

=== "TSV for contigs"

    ```TSV
    ---8<--- "test_data/multiBinningONT/assemblyONT.tsv"
    ```

=== "TSV for group information"

    ```TSV
    ---8<--- "test_data/multiBinningONT/groups.tsv"
    ```

=== "TSV for quality information"

    ```TSV
    ---8<--- "test_data/multiBinningONT/quality.tsv"
    ```

### Output

The output is the same as for multi-sample short read data. 

## Hybrid

Hybrid samples (see [input](../pipeline_input.md#hybrid-nanopore-illumina)) are binned in the full pipeline mode
(`-entry wFullPipeline`) on the contigs of the [hybrid assembly](assembly.md#hybrid-assembly).
There is no separate module entry point for the hybrid binning.

The Illumina reads are mapped to the contigs with bwa-mem2 and the Nanopore reads with minimap2.
Both alignments are used for binning. The Toolkit supports MetaBAT2 and SemiBin2 for hybrid samples,
but only one of them can be enabled at the same time (there is no bin refinement for hybrid samples yet).

* **MetaBAT2**: The depth of every contig is computed separately for the Illumina and for the Nanopore alignment,
  so MetaBAT2 gets one coverage column per read type.
  As for Nanopore samples, the identity threshold for the Nanopore alignment is derived from the median quality of the Nanopore reads.

* **SemiBin2**: Both alignments are used as separate coverage columns.
  SemiBin2 recommends the long-read mode (`--sequencing-type long_read`) for hybrid data.

The abundances (contig coverage and bin statistics) of hybrid samples are computed on the Illumina alignment only.

=== "Command"

    ```
    -entry wFullPipeline -params-file example_params/fullPipelineHybrid.yml
    ```

=== "MetaBAT2 Configuration"

    ```YAML
    ---8<--- "example_params/fullPipelineHybrid.yml:binningHybrid"
    ```

=== "SemiBin2 Configuration"

    ```YAML
    ---8<--- "example_params/fullPipeline_fraction/fullPipeline_hybrid_fraction_metaflye_semibin2.yml:binningHybrid"
    ```

### Output

The coverage and binning tool output is the same as for short read data (see [Contig Coverage](#contig-coverage)
and [Binning Tool Output](#binning-tool-output)), but there are two alignment folders:

`illuminaMapping/*.bam`

: Alignment of the Illumina reads to the assembly. This alignment is used for all abundance values.

`ontMapping/*.bam`

: Alignment of the Nanopore reads to the assembly.

`illuminaMapping/*_unmapped.fq.gz`, `ontMapping/*_unmapped.fq.gz`

: Reads that could not be mapped back (only if fragment recruitment is enabled).

## Multi-sample Binning Hybrid

Hybrid samples with the same `MULTI_BINNING_GROUP` (see [input](../pipeline_input.md#multi-sample-binning)) are binned together with SemiBin2
if the `multiBinningHybrid` section is configured:

1. The assemblies of all samples of a group are concatenated.

2. The Illumina reads (bwa-mem2) and the Nanopore reads (minimap2) of every sample are mapped against the concatenated assembly.
   Every alignment is used as a separate coverage column, i.e. a group of two samples results in four coverage columns.

3. SemiBin2 is trained on every sample and bins the contigs of every sample in long-read mode.

If `multiBinningHybrid` is not configured, or if only one sample of a group is left after quality control and assembly,
the samples are binned individually as described in the [Hybrid](#hybrid) section.
As for single hybrid samples, the abundances are computed on the alignment of the Illumina reads against the assembly of the sample.

=== "Command"

    ```
    -entry wFullPipeline -params-file example_params/fullPipeline_fraction/fullPipeline_hybrid_fraction_binning_multi_sample.yml
    ```

=== "Configuration"

    ```YAML
    ---8<--- "example_params/fullPipeline_fraction/fullPipeline_hybrid_fraction_binning_multi_sample.yml:multiBinningHybrid"
    ```

=== "Sample Sheet"

    ```TSV
    ---8<--- "test_data/fullPipeline/hybrid_multiBinning.tsv"
    ```

### Output

The bins and their statistics are written to the `semibin2Hybrid` folder.
In addition to the files produced for single hybrid samples, the following files are created:

`concatenatedAssemblyMapping/illumina/*.bam`, `concatenatedAssemblyMapping/ont/*.bam`

: Alignments of the Illumina and Nanopore reads of every sample against the concatenated assembly of its group.

`semibin2Hybrid/training/`

: SemiBin2 features and trained model of every sample.
