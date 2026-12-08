nextflow.enable.dsl=2

include { pGetBinStatistics as pGetBinStatistics; \
	pCovermContigsCoverage; pMinimap2; pBwa2 } from './processes'
include { createMap ; mapJoin } from '../utils/methods'

process pMetabatHybrid {

    container "${params.metabat_image}"

    label 'large'

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename -> Output.getOutput("${sample}", params.runid, "metabat", params.modules.binningHybrid, filename) }

    input:
      tuple val(sample), path(contigs, stageAs: 'contigs.fasta'), path(ontBam, stageAs: 'ontMapping.bam'), path(illuminaBam, stageAs: 'illuminaMapping.bam'), val(medianQuality)

    output:
      tuple val("${sample}"), path("${sample}_bin.*.fa", arity: '0..*'), emit: bins
      tuple val("${sample}"), file("${sample}_notBinned.fa"), optional: true, emit: notBinned
      tuple val("${sample}"), file("${sample}_bin_contig_mapping.tsv"), optional: true, emit: binContigMapping
      tuple file(".command.sh"), file(".command.out"), file(".command.err"), file(".command.log")


    script:
      // The identity threshold for the Nanopore depth is derived from the median read quality (as in the ONT binning).
      ontPercentIdentity = "--percentIdentity=" + Utils.getMappingIdentityParam(Double.parseDouble(medianQuality))
      template 'metabatHybrid.sh'
}

workflow wHybridBinningList {
  take:
    contigs
    combinedReads
  main:
    _wHybridBinning(contigs, combinedReads)
  emit:
    binsStats = _wHybridBinning.out.binsStats
    bins = _wHybridBinning.out.bins
    mapping = _wHybridBinning.out.mapping
    notBinnedContigs = _wHybridBinning.out.notBinnedContigs
    unmappedReads = _wHybridBinning.out.unmappedReads
    contigCoverage = _wHybridBinning.out.contigCoverage
    binContigMapping = _wHybridBinning.out.binContigMapping
}

workflow _wHybridBinning {
  take:
    contigs
    combinedReads
  main:
    SAMPLE_IDX = 0
    ONT_IDX = 1
    PAIRED_END_IDX = 2
    UNPAIRED_END_IDX = 3
    ONT_MEDIAN_QUALITY_IDX = 4
    DO_NOT_ESTIMATE_QUALITY = "-1"
    
    illuminaReads = combinedReads | map {it -> [it[SAMPLE_IDX], it[PAIRED_END_IDX], it[UNPAIRED_END_IDX]] }
    ontReads = combinedReads | map {it -> [it[SAMPLE_IDX], it[ONT_IDX]] }
    medianQuality = combinedReads | map {it -> [it[SAMPLE_IDX], it[ONT_MEDIAN_QUALITY_IDX]] }
    
    //1) Run BWA2 mapping    
    bwaInput = contigs | join(illuminaReads, by: SAMPLE_IDX) 
    pBwa2(Channel.value(params?.steps?.containsKey("binningHybrid") && params?.steps?.binningHybrid.containsKey("bwa2")), \
      Channel.value([params.modules.binningHybrid, \
      "illuminaMapping", params.steps?.binningHybrid?.bwa2?.additionalParams?.bwa2, \
      params.steps?.binningHybrid?.bwa2?.additionalParams?.samtoolsView,
      params.steps.containsKey("fragmentRecruitment")]), \
      bwaInput )    
    pBwa2.out.mappedReads | set { mappedIlluminaReads }


    //2) Run Minimap2 mapping
    minimapInput = contigs | join(ontReads, by: SAMPLE_IDX) 
    pMinimap2(Channel.value(params?.steps?.containsKey("binningHybrid") && params?.steps?.binningHybrid.containsKey("minimap")), \
      Channel.value([params.modules.binningHybrid, \
      "ontMapping", params.steps?.binningHybrid?.minimap?.additionalParams?.minimap, \
      params.steps?.binningHybrid?.minimap?.additionalParams?.samtoolsView, params.steps.containsKey("fragmentRecruitment")]), \
      minimapInput )
    pMinimap2.out.mappedReads | set { mappedONTReads }

    unmappedReads = pMinimap2.out.unmappedReads | join(pBwa2.out.unmappedReads)


    //4) Run metabat
    //TODO: run with combinedBAM?
    bins = channel.empty()
    notBinned = channel.empty()
    binContigMapping = channel.empty()
    if(params.steps?.binningHybrid?.containsKey("metabat")) {
      metabatInput = contigs | join(pMinimap2.out.mappedReads) | join(pBwa2.out.mappedReads) | join(medianQuality)
      pMetabatHybrid(metabatInput)
      pMetabatHybrid.out.bins | set { bins }
      pMetabatHybrid.out.notBinned | set { notBinned }
      pMetabatHybrid.out.binContigMapping | set { binContigMapping }
    }

    // Flatten metabat outputs per sample and create a map with the 
    // following entries [BIN_ID:bin.name, SAMPLE:sample, PATH:bin]
    bins
        | map { it -> Utils.flattenTuple(it) }
        | flatMap { it -> createMap(it) }
        | set { binMap }

 
    // Abundances (contig coverage, bin statistics) of hybrid samples are based on the Illumina reads only.
    // The Nanopore mapping is only used for binning.

    //5)Coverm
    pCovermContigsCoverage(Channel.value(params?.steps?.binningHybrid.find{ it.key == "contigsCoverage"}?.value), Channel.value([params.modules.binningHybrid, \
	"contigCoverage", params?.steps?.binningHybrid?.contigsCoverage?.additionalParams]), \
	mappedIlluminaReads | combine(Channel.value(DO_NOT_ESTIMATE_QUALITY)))
    
    //6) Compute bin statistics:
     binContigMapping | join(mappedIlluminaReads, by: SAMPLE_IDX) \
	| combine(Channel.from("metabatHybrid")) | join(bins, by: SAMPLE_IDX) \
	| set { metabatBinStatisticsInput }  
     metabatBinStatisticsInput | combine(Channel.value(DO_NOT_ESTIMATE_QUALITY)) | set {binStatsInput}
     
     pGetBinStatistics(Channel.value(params.modules.binningHybrid), binStatsInput)

     // Add bin statistics 
     pGetBinStatistics.out.binsStats | map { it -> file(it[1]) } \
	| splitCsv(sep: '\t', header: true) | set { binsStats }
     mapJoin(binsStats, binMap, "BIN_ID", "BIN_ID") | set {binMap}      

  emit:
    binsStats = binMap
    bins = bins
    mapping = mappedIlluminaReads
    notBinnedContigs = notBinned
    unmappedReads = unmappedReads
    contigCoverage = pCovermContigsCoverage.out.coverage   
    binContigMapping = binContigMapping
}

