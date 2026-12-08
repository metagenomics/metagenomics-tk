nextflow.enable.dsl=2

include { pGetBinStatistics; pCovermContigsCoverage; pConcatContigs; \
	pBwa2; pBwa2 as pBwa2Concat; pMinimap2; pMinimap2 as pMinimap2Concat; \
	_wMultiBinningSemiBin2 } from './processes'
include { createMap ; mapJoin } from '../utils/methods'


/*
*
* Multi-sample binning of hybrid samples (Nanopore + Illumina) with SemiBin2.
*
* contigs: [SAMPLE, CONTIGS]
* combinedReads: [SAMPLE, ONT READS, PAIRED READS, UNPAIRED READS, MEDIAN QUALITY]
* sampleGroups: [SAMPLE, GROUP, GROUP SIZE]
*
*/
workflow wMultiBinningHybridList {
  take:
    contigs
    combinedReads
    sampleGroups
  main:
    _wMultiBinningHybrid(contigs, combinedReads, sampleGroups)
  emit:
    binsStats = _wMultiBinningHybrid.out.binsStats
    bins = _wMultiBinningHybrid.out.bins
    mapping = _wMultiBinningHybrid.out.mapping
    notBinnedContigs = _wMultiBinningHybrid.out.notBinnedContigs
    unmappedReads = _wMultiBinningHybrid.out.unmappedReads
    contigCoverage = _wMultiBinningHybrid.out.contigCoverage
    binContigMapping = _wMultiBinningHybrid.out.binContigMapping
}


workflow _wMultiBinningHybrid {
  take:
    contigs
    combinedReads
    sampleGroups
  main:
    SAMPLE_IDX = 0
    GROUP_IDX = 0
    ONT_IDX = 1
    PAIRED_END_IDX = 2
    UNPAIRED_END_IDX = 3
    DO_NOT_ESTIMATE_QUALITY = "-1"

    illuminaReads = combinedReads | map { it -> [it[SAMPLE_IDX], it[PAIRED_END_IDX], it[UNPAIRED_END_IDX]] }
    ontReads = combinedReads | map { it -> [it[SAMPLE_IDX], it[ONT_IDX]] }

    // 1) Map the reads of every sample against its own assembly.
    // The Illumina mapping is used for the abundances, both mappings provide the unmapped reads.
    pBwa2(Channel.value(true), \
      Channel.value([params.modules.multiBinningHybrid, \
      "illuminaMapping", params.steps?.multiBinningHybrid?.bwa2?.additionalParams?.bwa2, \
      params.steps?.multiBinningHybrid?.bwa2?.additionalParams?.samtoolsView, \
      params.steps.containsKey("fragmentRecruitment")]), \
      contigs | join(illuminaReads, by: SAMPLE_IDX))
    pBwa2.out.mappedReads | set { mappedIlluminaReads }

    pMinimap2(Channel.value(true), \
      Channel.value([params.modules.multiBinningHybrid, \
      "ontMapping", params.steps?.multiBinningHybrid?.minimap?.additionalParams?.minimap, \
      params.steps?.multiBinningHybrid?.minimap?.additionalParams?.samtoolsView, \
      params.steps.containsKey("fragmentRecruitment")]), \
      contigs | join(ontReads, by: SAMPLE_IDX))

    unmappedReads = pMinimap2.out.unmappedReads | join(pBwa2.out.unmappedReads)

    // 2) Concatenate all assemblies per group.
    sampleGroups
      | join(contigs, by: SAMPLE_IDX)
      | map { sample, group, groupSize, filePath -> tuple(groupKey(group, groupSize), filePath, sample) }
      | groupTuple(remainder: true)
      | pConcatContigs

    pConcatContigs.out.contigs | set { concatContigs }

    // 3) Map the Illumina and Nanopore reads of every sample against the concatenated assembly of its group.
    sampleGroups
      | map { sample, group, _groupSize -> [group, sample] }
      | combine(concatContigs, by: GROUP_IDX)
      | map { _group, sample, concatenatedContigs -> [sample, concatenatedContigs] }
      | set { sampleConcatContigs }

    pBwa2Concat(Channel.value(true), \
      Channel.value([params.modules.multiBinningHybrid, \
      "concatenatedAssemblyMapping/illumina", params.steps?.multiBinningHybrid?.bwa2?.additionalParams?.bwa2, \
      params.steps?.multiBinningHybrid?.bwa2?.additionalParams?.samtoolsView, false]), \
      sampleConcatContigs | join(illuminaReads, by: SAMPLE_IDX))

    pMinimap2Concat(Channel.value(true), \
      Channel.value([params.modules.multiBinningHybrid, \
      "concatenatedAssemblyMapping/ont", params.steps?.multiBinningHybrid?.minimap?.additionalParams?.minimap, \
      params.steps?.multiBinningHybrid?.minimap?.additionalParams?.samtoolsView, false]), \
      sampleConcatContigs | join(ontReads, by: SAMPLE_IDX))

    // SemiBin2 uses every BAM file as a separate coverage column.
    pBwa2Concat.out.mappedReads | join(pMinimap2Concat.out.mappedReads, by: SAMPLE_IDX) \
      | map { sample, illuminaBam, ontBam -> [sample, [illuminaBam, ontBam]] } \
      | set { concatMapping }

    // 4) Run SemiBin2 (long read mode, since the assembly is based on Nanopore reads).
    _wMultiBinningSemiBin2(
      Channel.value("LONG"),
      Channel.value([params.steps?.multiBinningHybrid?.semibin2?.additionalParams?.featureGeneration]),
      Channel.value([params.modules.multiBinningHybrid, "semibin2Hybrid/training", \
        params.steps?.multiBinningHybrid?.semibin2?.additionalParams?.training]),
      Channel.value([params.modules.multiBinningHybrid, "semibin2Hybrid", \
        params.steps?.multiBinningHybrid?.semibin2?.additionalParams?.binning]),
      sampleGroups,
      concatContigs,
      contigs,
      concatMapping
    )

    _wMultiBinningSemiBin2.out.bins
      | filter { sample, bins -> bins.size() > 0 }
      | set { bins }

    _wMultiBinningSemiBin2.out.notBinned | set { notBinned }
    _wMultiBinningSemiBin2.out.binContigMapping | set { binContigMapping }

    // Flatten binning outputs per sample and create a map with the
    // following entries [BIN_ID:bin.name, SAMPLE:sample, PATH:bin]
    bins
      | map { it -> Utils.flattenTuple(it) }
      | flatMap { it -> createMap(it) }
      | set { binMap }

    // Abundances (contig coverage, bin statistics) of hybrid samples are based on the Illumina reads only.

    // 5) Contig coverage
    pCovermContigsCoverage(Channel.value(params?.steps?.multiBinningHybrid.find{ it.key == "contigsCoverage"}?.value), \
      Channel.value([params.modules.multiBinningHybrid, "contigCoverage", \
      params?.steps?.multiBinningHybrid?.contigsCoverage?.additionalParams]), \
      mappedIlluminaReads | combine(Channel.value(DO_NOT_ESTIMATE_QUALITY)))

    // 6) Bin statistics
    binContigMapping | join(mappedIlluminaReads, by: SAMPLE_IDX) \
      | combine(Channel.from("semibin2Hybrid")) | join(bins, by: SAMPLE_IDX) \
      | combine(Channel.value(DO_NOT_ESTIMATE_QUALITY)) \
      | set { binStatsInput }

    pGetBinStatistics(Channel.value(params.modules.multiBinningHybrid), binStatsInput)

    pGetBinStatistics.out.binsStats | map { it -> file(it[1]) } \
      | splitCsv(sep: '\t', header: true) | set { binsStats }
    mapJoin(binsStats, binMap, "BIN_ID", "BIN_ID") | set { binMap }

  emit:
    binsStats = binMap
    bins = bins
    mapping = mappedIlluminaReads
    notBinnedContigs = notBinned
    unmappedReads = unmappedReads
    contigCoverage = pCovermContigsCoverage.out.coverage
    binContigMapping = binContigMapping
}
