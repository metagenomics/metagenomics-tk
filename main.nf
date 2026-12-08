nextflow.enable.dsl=2
import java.util.regex.*;

include { wSaveSettingsList } from './modules/config/module'
include { pPublish as pPublishIllumina; pPublish as pPublishOnt; pPublish as pPublishHybrid; collectModuleFiles } from './modules/utils/processes'
include { _wGetCheckm; _wGetAssemblyFiles; _wGetIlluminaBinningFiles; } from './modules/utils/workflows'
include { wShortReadQualityControlFile; wShortReadQualityControlList} from './modules/qualityControl/shortReadQC'
include { wOntQualityControlFile; wOntQualityControlList} from './modules/qualityControl/ontQC'
include { wHybridAssemblyList } from './modules/assembly/hybridAssembler'
include { wShortReadAssemblyFile; wShortReadAssemblyList; wTestMemSelection } from './modules/assembly/shortReadAssembler'
include { wOntAssemblyFile; wOntAssemblyList } from './modules/assembly/ontAssembler'
include { wShortReadBinningList; wShortReadBinningFile; } from './modules/binning/shortReadBinning'
include { wMultiBinningShortReadList;
  wMultiBinningLongReadList; wMultiBinningShortReadFile; wMultiBinningLongReadFile; } from './modules/binning/multiBinning'
include { wLongReadBinningList; wOntBinningFile; } from './modules/binning/ontBinning'
include { wHybridBinningList } from './modules/binning/hybridBinning'
include { wMultiBinningHybridList } from './modules/binning/multiBinningHybrid'
include { wEMGBList; _wExportPipeline } from './modules/export/emgb'
include { wMagAttributesFile; \
	wMagAttributesList as wMagAttributesList; \
	wMagAttributesList as wRecruitedGenomesAttributesList; } from './modules/magAttributes/module.nf'
include { wDereplicateFile; wDereplicateList} from './modules/dereplication/bottomUpClustering/module'
include { wAnalyseMetabolitesList; wAnalyseMetabolitesFile } from './modules/metabolomics/module'
include { wListReadMappingBwa; wFileReadMappingBwa} from './modules/readMapping/mapping.nf'
include { wFragmentRecruitmentFile; wFragmentRecruitmentList;} from './modules/fragmentRecruitment/module'
include { wAnnotateFile; wAnnotateList as wAnnotateBinsList; \
          _wCreateProkkaInput; _wCreateProkkaGtdbInput;  \
	  wAnnotateList as wAnnotateUnbinnedList; \
	  wAnnotateList as wAnnotatePlasmidList; \
	  wAnnotateList as wAnnotateRecruitedGenomesList; } from './modules/annotation/module'
include { wCooccurrenceList; wCooccurrenceFile } from './modules/cooccurrence/module'
include { wPlasmidsList; wPlasmidsPath; } from './modules/plasmids/module'
include { wInputFile } from './modules/input/module'


def checkVersions(){
  supportedVersionsFormatted = params.supportedVersions.collect({ version -> version.YEAR + "." + version.MONTH })
  isVersionMatched = params.supportedVersions.collect({ version -> nextflow.version.matches(">=" + version.YEAR + "." + version.MONTH) \
	&& nextflow.version.matches("<" + version.YEAR + "." + (version.MONTH + 1)) }).any()

  if(!isVersionMatched){
    println "The meta-omics-toolkit was tested against the following Nextflow versions $supportedVersionsFormatted -- You are running version $nextflow.version"
    println "You can still use a different Nextflow version by using --skipVersionCheck "
    exit 1
  }
}

if(! params.skipVersionCheck){
  checkVersions()
}


def mapJoin(channel_a, channel_b, key_a, key_b){
    channel_a \
        | map{ it -> [it[key_a], it] } \
        | cross(channel_b | map{it -> [it[key_b], it]}) \
        | map { it[0][1] + it[1][1] }
}

workflow wDereplication {
   wSaveSettingsList(Channel.value("AGGREGATED"))
   wDereplicateFile(Channel.from(file(params?.steps?.dereplication?.bottomUpClustering?.input)))
}

workflow wShortReadAssembly {
   wShortReadAssemblyFile()
}

workflow wShortReadBinning {
   wShortReadBinningFile()
}

workflow wMultiBinningShortRead {
   wMultiBinningShortReadFile()
}

workflow wMultiBinningLongRead {
   wMultiBinningLongReadFile()
}

workflow wOntBinning {
   wOntBinningFile()
}

workflow wOntAssembly {
   wOntAssemblyFile()
}

workflow wOntQualityControl {
   wOntQualityControlFile()
}

workflow wShortReadQualityControl {
   wShortReadQualityControlFile()
}

workflow wReadMapping {
   wFileReadMappingBwa()
}

workflow wGetModuleVersions {
        params.modules.each { println "$it.value.name: $it.value.version.major" \
       + "." + "$it.value.version.minor" \
       + "." + "$it.value.version.patch" }
}

workflow wOutputTable {
   SAMPLE_IDX = 0
   FASTQ_FILE_LEFT_IDX = 3 
   FASTQ_FILE_RIGHT_IDX = 4 
   INSTRUMENT_IDX = 1
   MULTI_BINNING_GROUP_IDX = 2

   wInputFile() | branch {  
        ONT: it.TYPE == "OXFORD_NANOPORE"
        ILLUMINA: it.TYPE == "ILLUMINA"
        HYBRID: it.TYPE == "HYBRID"
   } | set { input }
     
   input.ILLUMINA | map { sample ->  [ sample.SAMPLE, sample.TYPE, sample.MULTI_BINNING_GROUP, sample.READS1, file(sample.READS2).name == "empty" ? "": sample.READS2 ] } \
	 | collectFile(newLine: true, seed: "SAMPLE\tINSTRUMENT\tMULTI_BINNING_GROUP\tREADS1\tREADS2"){ it -> [ "samplesILLUMINA.tsv", it[SAMPLE_IDX] \
        + "\t" + it[INSTRUMENT_IDX] \
        + "\t" + it[MULTI_BINNING_GROUP_IDX] \
	+ "\t" + it[FASTQ_FILE_LEFT_IDX].toString() \
	+ "\t" + it[FASTQ_FILE_RIGHT_IDX].toString()] } \
	| set {illuminaFile} 

   illuminaFile | view({ it -> it.text })
   pPublishIllumina(params.logDir, illuminaFile)

   input.ONT | map { sample ->  [ sample.SAMPLE, sample.TYPE,  sample.MULTI_BINNING_GROUP, sample.READS ] } \
	| collectFile(newLine: true, seed: "SAMPLE\tINSTRUMENT\tMULTI_BINNING_GROUP\tREADS"){ it -> [ "samplesONT.tsv", it[SAMPLE_IDX] \
        + "\t" + it[INSTRUMENT_IDX] \
        + "\t" + it[MULTI_BINNING_GROUP_IDX] \
	+ "\t" + it[FASTQ_FILE_LEFT_IDX].toString() ]} \
	| set {ontFile} 
   ontFile | view({ it -> it.text })
   pPublishOnt(params.logDir, ontFile)

   HYBRID_ONT_IDX = 3
   HYBRID_READS1_IDX = 4
   HYBRID_READS2_IDX = 5
   input.HYBRID | map { sample -> [ sample.SAMPLE, sample.TYPE, sample.MULTI_BINNING_GROUP, sample.ONT, sample.READS1, sample.READS2 ] } \
	| collectFile(newLine: true, seed: "SAMPLE\tINSTRUMENT\tMULTI_BINNING_GROUP\tONT\tREADS1\tREADS2"){ it -> [ "samplesHYBRID.tsv", it[SAMPLE_IDX] \
        + "\t" + it[INSTRUMENT_IDX] \
        + "\t" + it[MULTI_BINNING_GROUP_IDX] \
	+ "\t" + it[HYBRID_ONT_IDX].toString() \
	+ "\t" + it[HYBRID_READS1_IDX].toString() \
	+ "\t" + it[HYBRID_READS2_IDX].toString() ]} \
	| set {hybridFile} 
   hybridFile | view({ it -> it.text })
   pPublishHybrid(params.logDir, hybridFile)
}

workflow wPlasmids {
   wPlasmidsPath()
}

workflow wMagAttributes {
   wMagAttributesFile(Channel.fromPath(params?.steps?.magAttributes?.input))
}

workflow wFragmentRecruitment {
   wFragmentRecruitmentFile()
}

workflow wAnnotate {
   wAnnotateFile(Channel.from(file(params?.steps?.annotation?.input)))
}

workflow wMetabolomics {
   wAnalyseMetabolitesFile()
}

workflow wCooccurrence {
   wSaveSettingsList(Channel.value("AGGREGATED"))
   wCooccurrenceFile()
}

/*
* This method either returns file path or url
*/
def getPath(f){
  return params.input.perSampleOutput.startsWith("s3://")? "s3:/" + f: f
}

workflow _wFindSamplesONT { 
   take:
     sraFiles
   main:
    // get Nanopore Fastq files
    Pattern ontFastqPattern = Pattern.compile('.*/qcONT/' + params.modules.qcONT.version.major + '..*/.*/.*qc.fq.gz$')
    sraFiles | filter({ sra, path -> ontFastqPattern.matcher(path.toString()).matches()}) \
     | map{ sra,f -> [sra, getPath(f)] } | set { ontSamples }

    // get Nanopore median phred quality score
    SAMPLE_NAME=0
    SAMPLE_STATS=1

    Pattern ontStatsPattern = Pattern.compile('.*/qcONT/' + params.modules.qcONT.version.major + '..*/.*/NanoStats.tsv$')
    sraFiles | filter({ sra, path -> ontStatsPattern.matcher(path.toString()).matches()}) \
     | map{ sra,f -> [sra, getPath(f)] } | splitCsv(sep: '\t', header: true) \
     | map { sample -> [sample[SAMPLE_NAME], sample[SAMPLE_STATS].median_qual]} |set { ontMedianQuality }

    Pattern binsONTPattern = Pattern.compile('.*/binningONT/' + params.modules.binningONT.version.major + '..*/.*/.*_bin.*.fa$')
    sraFiles | filter({ sra, path -> binsONTPattern.matcher(path.toString()).matches()}) \
     | map{ sra,f -> [SAMPLE:sra, PATH: getPath(f), BIN_ID:file(f).name] } \
     | set{ ontBins }

    Pattern multiBinsONTPattern = Pattern.compile('.*/multiBinningONT/' + params.modules.multiBinningONT.version.major + '..*/.*/.*_bin.*.fa$')
    sraFiles | filter({ sra, path -> multiBinsONTPattern.matcher(path.toString()).matches()}) \
     | map{ sra,f -> [SAMPLE:sra, PATH: getPath(f), BIN_ID:file(f).name] } \
     | set{ multiBinningOntBins }

    ontBins | mix(multiBinningOntBins) | set { bins }

    // get ont binning stats
    Pattern ontBinsStatsPattern = Pattern.compile('.*/binningONT/' + params.modules.binningONT.version.major + '..*/.*/.*_bins_stats.tsv$')
    sraFiles | filter({ sra, path -> ontBinsStatsPattern.matcher(path.toString()).matches()}) \
     | splitCsv(header: true, sep: '\t') | map { sra, bins -> bins } | set{ ontBinStats }

    Pattern ontMultiBinningBinsStatsPattern = Pattern.compile('.*/multiBinningONT/' + params.modules.multiBinningONT.version.major + '..*/.*/.*_bins_stats.tsv$')
    sraFiles | filter({ sra, path -> ontMultiBinningBinsStatsPattern.matcher(path.toString()).matches()}) \
     | splitCsv(header: true, sep: '\t') | map { sra, bins -> bins } | set{ ontMultiBinningBinStats }

    ontBinStats | mix(ontMultiBinningBinStats) | set { binStats }

   emit:
     ontSamples = ontSamples
     ontMedianQuality = ontMedianQuality
     ontBins = bins
     ontBinStats = binStats
}


workflow _wFindSamplesIllumina { 
    take:
      binningFiles
      qcFiles
    main:
      binningFiles | _wGetIlluminaBinningFiles \
        | mix(qcFiles) | set { sraFiles }

      // get Illumina paired Fastq files
      Pattern illuminaPattern = Pattern.compile('.*/qc/' + params.modules.qc.version.major + '..*/.*/.*interleaved.qc.fq.gz$')
      sraFiles | filter({ sra, path -> illuminaPattern.matcher(path.toString()).matches()}) \
       | map{ sra,f -> [sra, getPath(f)] } | set { illuminaSamples }

      // get Illumina unpaired Fastq files
      Pattern unpairedIlluminaPattern = Pattern.compile('.*/qc/' + params.modules.qc.version.major + '..*/.*/.*unpaired.qc.fq.gz$')
      sraFiles | filter({ sra, path -> unpairedIlluminaPattern.matcher(path.toString()).matches()}) \
       | map{ sra,f -> [sra, getPath(f)] } | set { unpairedIlluminaSamples }

      // get Bins
      Pattern binsIlluminaPattern = Pattern.compile('.*/binning/' + params.modules.binning.version.major + '..*/.*/.*_bin.*.fa$')
      sraFiles | filter({ sra, path -> binsIlluminaPattern.matcher(path.toString()).matches()}) \
       | map{ sra,f -> [SAMPLE:sra, PATH: getPath(f), BIN_ID:file(f).name] } \
       | set{ illuminaBins }

      Pattern binsIlluminaMultiBinningPattern = Pattern.compile('.*/multiBinning/' + params.modules.multiBinning.version.major + '..*/.*/.*_bin.*.fa$')
      sraFiles | filter({ sra, path -> binsIlluminaMultiBinningPattern.matcher(path.toString()).matches()}) \
       | map{ sra,f -> [SAMPLE:sra, PATH: getPath(f), BIN_ID:file(f).name] } \
       | set{ illuminaMultiBinningBins }

      illuminaBins | mix(illuminaMultiBinningBins) | set { bins }

      // get binning stats of illumina samples
      Pattern illuminaBinsStatsPattern = Pattern.compile('.*/binning/' + params.modules.binning.version.major + '..*/.*/.*_bins_stats.tsv$')
      sraFiles | filter({ sra, path -> illuminaBinsStatsPattern.matcher(path.toString()).matches()}) \
       | splitCsv(header: true, sep: '\t') | map { sra, bins -> bins } | set{illuminaBinStats}

      Pattern illuminaMultiBinningBinsStatsPattern = Pattern.compile('.*/multiBinning/' + params.modules.multiBinning.version.major + '..*/.*/.*_bins_stats.tsv$')
      sraFiles | filter({ sra, path -> illuminaMultiBinningBinsStatsPattern.matcher(path.toString()).matches()}) \
       | splitCsv(header: true, sep: '\t') | map { sra, bins -> bins } | set{illuminaMultiBinningBinStats}
 
      illuminaBinStats | mix(illuminaMultiBinningBinStats) | set { binStats }

    emit:
      illuminaSamples = illuminaSamples
      unpairedIlluminaSamples = unpairedIlluminaSamples
      illuminaBins = bins 
      illuminaBinStats = binStats
}


workflow _wFindSamplesHybrid {
   take:
     sraFiles
   main:
    // get hybrid bins
    Pattern binsHybridPattern = Pattern.compile('.*/binningHybrid/' + params.modules.binningHybrid.version.major + '..*/.*/.*_bin.*.fa$')
    Pattern multiBinsHybridPattern = Pattern.compile('.*/multiBinningHybrid/' + params.modules.multiBinningHybrid.version.major + '..*/.*/.*_bin.*.fa$')
    sraFiles | filter({ sra, path -> binsHybridPattern.matcher(path.toString()).matches() \
        || multiBinsHybridPattern.matcher(path.toString()).matches()}) \
     | map{ sra,f -> [SAMPLE:sra, PATH: getPath(f), BIN_ID:file(f).name] } \
     | set{ hybridBins }

    // get hybrid binning stats
    Pattern hybridBinsStatsPattern = Pattern.compile('.*/binningHybrid/' + params.modules.binningHybrid.version.major + '..*/.*/.*_bins_stats.tsv$')
    Pattern hybridMultiBinsStatsPattern = Pattern.compile('.*/multiBinningHybrid/' + params.modules.multiBinningHybrid.version.major + '..*/.*/.*_bins_stats.tsv$')
    sraFiles | filter({ sra, path -> hybridBinsStatsPattern.matcher(path.toString()).matches() \
        || hybridMultiBinsStatsPattern.matcher(path.toString()).matches()}) \
     | splitCsv(header: true, sep: '\t') | map { sra, bins -> bins } | set{ hybridBinStats }

   emit:
     hybridBins = hybridBins
     hybridBinStats = hybridBinStats
}


workflow _wFragmentRecruitment {
  take:
    sraFiles
  main:
    // get genomes retrieved by fragment recruitment
    Pattern recruitedGenomesPattern = Pattern.compile('.*/fragmentRecruitment/' + params.modules.fragmentRecruitment.version.major + '..*/matches/.*$')
    sraFiles | filter({ sra, path -> recruitedGenomesPattern.matcher(path.toString()).matches()}) \
     | filter({ path -> !(path ==~ /.*command.*$/)}) \
     | map{ sra,f -> [SAMPLE:sra, PATH: getPath(f), BIN_ID:file(f).name] } \
     | unique({ bin -> bin.BIN_ID})
     | set{ recruitedGenomes }

    Pattern recruitedGenomesStatsPattern = Pattern.compile('.*/fragmentRecruitment/' + params.modules.fragmentRecruitment.version.major + '..*/stats/.*_bins_stats.tsv$')
    sraFiles | filter({ sra, path -> recruitedGenomesStatsPattern.matcher(path.toString()).matches()}) \
       | splitCsv(header: true, sep: '\t') | map { sra, bins -> bins } \
       | unique({ bin -> bin.BIN_ID}) \
       | set{recruitedGenomesStats}

   emit:
     recruitedGenomes = recruitedGenomes
     recruitedGenomesStats = recruitedGenomesStats
}

workflow _wGetSamples() {
  main:
    def runID = params.runid
    def input = params.input.perSampleOutput

    // List all available SRAIDs
    Channel.from(file(input).list()) | filter({ path -> !(path ==~ /.*summary$/) && !(path ==~ /null$/) }) \
     | filter({ path -> !(path ==~ /.*AGGREGATED$/)}) \
     | set { sraDatasets }

    // Filter samples if tsv file is provided
    if(params.containsKey("input") && params.input.containsKey("selectedSamples")){
      Channel.from(file(params.input.selectedSamples)) | splitCsv(sep: '\t', header: true) 
       | map {elem -> elem.SAMPLE } |  join(sraDatasets) | set { sraDatasets }
    }

    sraDatasets | map { sra ->  [sra, input + "/" + sra + "/" + runID + "/" ]} \
     | set {sraIDs}
  emit:
    sraIDs
    sraDatasets
}



/*
* This workflow entry point allows to aggregate information of different samples.
* It will perform analysis steps such as dereplication, read mapping and co-occurrence.
* The input files are automatically fetched as long as they adhere to the pipeline specification document (see documentation).
*/
workflow wAggregatePipeline {
    def input = params.input
    def runID = params.runid

    // Save config File
    wSaveSettingsList(Channel.value("AGGREGATED"))

    _wGetSamples()
    _wGetSamples.out.sraDatasets | set { sraDatasets }
    _wGetSamples.out.sraIDs | set { sraIDs }

    // List all files in sample directories
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.qc]) } | set { qcFiles }
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.binning]) } | set { binningFiles } 
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.multiBinning]) } | set { multiBinningFiles } 

    _wFindSamplesIllumina(binningFiles | mix(multiBinningFiles), qcFiles)

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.binningONT])} | set { binningONTFiles }
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.multiBinningONT])} | set { multiBinningONTFiles }
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.qcONT])} \
	| mix(binningONTFiles) | mix(multiBinningONTFiles) | set { binningONT }

    _wFindSamplesONT(binningONT)

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.binningHybrid, params.modules.multiBinningHybrid])} | _wFindSamplesHybrid

    // Hybrid samples (detected by their hybrid assembly output) are only represented by their
    // Illumina reads in the read mapping. Their Nanopore reads are therefore removed.
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.assemblyHybrid])} \
        | map { sraID, path -> [sraID, true] } | unique | set { hybridSamples }

    _wFindSamplesONT.out.ontSamples | join(hybridSamples, remainder: true) \
        | filter { sraID, path, isHybrid -> path && !isHybrid } \
        | map { sraID, path, isHybrid -> [sraID, path] } | set { ontSamples }

    _wFindSamplesONT.out.ontMedianQuality | join(hybridSamples, remainder: true) \
        | filter { sraID, quality, isHybrid -> quality && !isHybrid } \
        | map { sraID, quality, isHybrid -> [sraID, quality] } | set { ontMedianQuality }

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.fragmentRecruitment])} |  _wFragmentRecruitment

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.magAttributes])} | set { selectedSRAMagAttributes}

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.annotation])} | set { selectedAnnotation}

    selectedSRAMagAttributes | _wGetCheckm 
    _wGetCheckm.out.checkm | set { checkm }

    // get gtdbtk summary files
    Pattern gtdbPattern = Pattern.compile('.*/magAttributes/' + params.modules.magAttributes.version.major + '..*/.*/.*_gtdbtk_[^_]*_combined.tsv$' )
    selectedSRAMagAttributes | filter({ sra, path -> gtdbPattern.matcher(path.toString()).matches()}) \
     | map { sraID, bins -> bins } \
     | splitCsv(sep: '\t', header: true) \
     | set { gtdb }

    // Get genome scale metabolic model files
    BIN_FILE_IDX = 0
    Pattern modelPattern = Pattern.compile('.*/metabolomics/' + params.modules.metabolomics.version.major + '..*/.*/.*model.xml$' )
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.metabolomics])} \
     | filter({ sra, path -> modelPattern.matcher(path.toString()).matches()}) \
     | map { sraID, model -> [sraID, model.name.split(".model.xml")[BIN_FILE_IDX], model]} \
     | set { models }

    recruitedGenomes = _wFragmentRecruitment.out.recruitedGenomes

    recruitedGenomesStats =  _wFragmentRecruitment.out.recruitedGenomesStats

    mapJoin(_wFindSamplesIllumina.out.illuminaBinStats | mix(_wFindSamplesONT.out.ontBinStats) \
        | mix(_wFindSamplesHybrid.out.hybridBinStats) \
        | mix(recruitedGenomesStats), checkm, "BIN_ID", "BIN_ID") \
        | set {checkmBinStats}

    mapJoin(checkmBinStats, _wFindSamplesIllumina.out.illuminaBins | mix(_wFindSamplesONT.out.ontBins) \
        | mix(_wFindSamplesHybrid.out.hybridBins) \
        | mix(recruitedGenomes), "BIN_ID", "BIN_ID") \
        | set {binsStatsComplete}

    _wFindSamplesIllumina.out.illuminaSamples | mix(ontSamples) | view { sra, path -> "Files detected of SRA ID $sra" }

    _wAggregate(ontSamples, ontMedianQuality, _wFindSamplesIllumina.out.illuminaSamples, \
        _wFindSamplesIllumina.out.unpairedIlluminaSamples, binsStatsComplete, gtdb, models)
}


/*
* This workflow entry point allows to aggregate information of different samples.
* It will perform analysis steps such as dereplication, read mapping and co-occurrence.
* The input files are automatically fetched as long as they adhere to the pipeline specification document (see documentation).
*/
workflow wExportPipeline {
    _wExportPipeline()
}


workflow _wAggregate {
   take:
     samplesONT
     ontMedianQuality
     samplesPaired
     samplesSingle
     binsStats
     gtdb
     models
   main:
     representativeGenomesTempDir = params.tempdir + "/representativeGenomes"
     file(representativeGenomesTempDir).mkdirs()

     if (params?.steps?.dereplication?.useOnlyBinRefinement) {
        // Nanopore and hybrid bins are not refined (only one binner each), so they are always kept.
        binsStats = binsStats.filter { it.PATH.toString().contains("magscot") || it.PATH.toString().contains("binningONT") \
           || it.PATH.toString().contains("binningHybrid") || it.PATH.toString().contains("multiBinningHybrid") }
     }

     wDereplicateList(binsStats)

     REPRESENTATIVES_PATH_IDX = 0
     wDereplicateList.out \
	| splitCsv(sep: '\t') \
        | map { it -> file(it[REPRESENTATIVES_PATH_IDX]) }\
        | set { representativesList }

     wListReadMappingBwa(samplesONT, ontMedianQuality, samplesPaired, samplesSingle, representativesList)

     // For the models we do not need the sample name
     wCooccurrenceList(wListReadMappingBwa.out.trimmedMeanMatrix, gtdb, models | map { model -> model.tail() })
}


/*
*
* This workflow configures the pipeline and sets additional parameters that are
* needed to fullfill the provided configuration.
*
*/
workflow _wConfigurePipeline {

    file(params.tempdir).mkdirs()

    // For plasmid detection we need the assembly graph of the assembler
    if(params.steps.containsKey("plasmid")){
       def fastg = [ fastg: true]
       params.steps.assembly.each { 
	 assembler, parameter -> params.steps.assembly.get(assembler).putAll(fastg)
       }
    }

    // If memory resources should be predicted by megahit then nonpareil and kmc
    // must be enabled
    if(params.steps?.assembly?.megahit?.resources?.RAM?.mode == "PREDICT"){
	if(!params.steps?.qc.containsKey("nonpareil")){
          def nonpareil = [ nonpareil: [additionalParams: " -v 10 -r 1234 "]]
          params.steps.qc.putAll(nonpareil) 
        }

	if(!params.steps?.qc.containsKey("kmc")){
          def kmc = [ kmc: [additionalParams: [ count: " -sm -cs10000 ", histo: " -cx50000 "]]]
          params.steps.qc.putAll(kmc) 
        }
    }
}


workflow wSaveSettings {
  inputSamples = wInputFile()
  wSaveSettingsList(inputSamples | map { it -> it.SAMPLE })
}


workflow _wProcessIllumina {
    take:
      reads
      binningLabels
    main:
      SAMPLE_IDX=0
      GROUP_IDX=0
      GROUP_2_IDX=1
      GROUP_SIZE_IDX=3
      wShortReadQualityControlList(reads)
      wShortReadQualityControlList.out.readsPair \
 	| join(wShortReadQualityControlList.out.readsSingle) | set { qcReads }
      wShortReadAssemblyList(qcReads, wShortReadQualityControlList.out.nonpareil, 
      wShortReadQualityControlList.out.kmerFrequencies)

      // Figure out whether the sample belongs to a multi binning group
      IS_MULTI_SAMPLE_IDX = 4
      READS_FILE_IDX = 1
      READS_UNPAIRED_FILE_IDX = 2
      qcReads | combine(binningLabels, by:SAMPLE_IDX ) | branch { sample ->
        singleSample: !sample[IS_MULTI_SAMPLE_IDX]
        multiSample: sample[IS_MULTI_SAMPLE_IDX]
      } | set {sampleTypeReads}

      // Make sure that the number of contigs per group matches the number of read samples per group because certain samples may fail.
      sampleTypeReads.multiSample 
        | map { sample -> [sample[SAMPLE_IDX], sample[READS_FILE_IDX], sample[READS_UNPAIRED_FILE_IDX]] } 
        | combine(wShortReadAssemblyList.out.contigs, by: SAMPLE_IDX) | set { qualityCheckedData }
      
      // Check the number of samples per group
      // If there is more than one sample then go on to multibinning
      // otherwise continue with single binning
      qualityCheckedData | join(binningLabels | map { sample -> [sample[SAMPLE_IDX], sample[GROUP_2_IDX], sample[GROUP_SIZE_IDX]]}, by: SAMPLE_IDX) 
        | map { sample, readsPair, readsSingle, contigs, group, groupSize -> tuple( groupKey(group, groupSize), [sample, readsPair, readsSingle, contigs, group, groupSize]) }
        | groupTuple(remainder: true)
        | branch { group, samples ->
            singleSample: samples.size() == 1
            multiSample: samples.size() > 1
            failedSample: samples.size() == 0 
        } | set { checkedSamples }

        checkedSamples.multiSample | map{ group, samples -> samples} | flatMap | set { multiSamples}

        checkedSamples.singleSample | map{ group, samples -> samples} | flatMap | set { singleSample}

        multiSamples | multiMap { sample, readsPair, readsSingle, contigs, group, groupSize  ->
            contigs: [sample, contigs]
            reads: [sample, readsPair, readsSingle]
            binningLabels: [sample, group, groupSize]
        } | set { multiSamplesInput } 

      wMultiBinningShortReadList(multiSamplesInput.contigs, multiSamplesInput.reads, multiSamplesInput.binningLabels)

      singleSample | multiMap { sample, readsPair, readsSingle, contigs, group, groupSize  ->
            contigs: [sample, contigs]
            reads: [sample, readsPair, readsSingle]
        } | set { singleSampleInput } 

      wShortReadAssemblyList.out.contigs 
	| combine(binningLabels 
	| filter({sample, group, isMultiSample, groupCount -> !isMultiSample }), by: SAMPLE_IDX)  
	| map { sample, contigs, group, isMultiSample, groupCount -> [sample, contigs] }  
	| set { singleSampleContigs }

      wShortReadBinningList(singleSampleContigs | mix(singleSampleInput.contigs),  sampleTypeReads.singleSample 
        | map { sample -> [sample[SAMPLE_IDX], sample[READS_FILE_IDX], sample[READS_UNPAIRED_FILE_IDX]] } 
        | mix(singleSampleInput.reads))

      wShortReadBinningList.out.notBinnedContigs 
        | mix(wMultiBinningShortReadList.out.notBinnedContigs)
        | set { notBinnedContigs }

      wShortReadBinningList.out.bins
        | mix(wMultiBinningShortReadList.out.bins)
        | set { bins }

      wShortReadBinningList.out.binsStats
        | mix(wMultiBinningShortReadList.out.binsStats)
        | set { binsStats }

      wShortReadBinningList.out.mapping
        | mix(wMultiBinningShortReadList.out.mapping)
        | set { mapping }

      wShortReadBinningList.out.unmappedReads
        | mix(wMultiBinningShortReadList.out.unmappedReads)
        | set { unmappedReads }

      wShortReadBinningList.out.binContigMapping
        | mix(wMultiBinningShortReadList.out.binContigMapping)
        | set { binContigMapping }

      wShortReadBinningList.out.contigCoverage
        | mix(wMultiBinningShortReadList.out.contigCoverage)
        | set { contigCoverage }

    emit:
      contigs = wShortReadAssemblyList.out.contigs 
      notBinnedContigs = notBinnedContigs 
      bins = bins 
      binsStats = binsStats
      fastg = wShortReadAssemblyList.out.fastg
      binContigMapping = binContigMapping
      mapping = mapping
      unmappedReads = unmappedReads
      contigCoverage = contigCoverage
      readsPair = wShortReadQualityControlList.out.readsPair
      readsSingle = wShortReadQualityControlList.out.readsSingle
      readsPairSingle = qcReads
}

workflow _wProcessOnt {
    take:
      reads
      binningLabels
    main:
      SAMPLE_IDX=0
      GROUP_IDX=0
      GROUP_2_IDX=1
      GROUP_SIZE_IDX=3

      wOntQualityControlList(reads)
      wOntQualityControlList.out.reads | set { ontQCReads }
      wOntQualityControlList.out.medianQuality | set { medianQuality }
      wOntAssemblyList(ontQCReads | join(medianQuality))

      // Figure out whether the sample belongs to a multi binning group
      IS_MULTI_SAMPLE_IDX = 4
      READS_FILE_IDX = 1
      ontQCReads | combine(binningLabels, by:SAMPLE_IDX ) | branch { sample ->
        singleSample: !sample[IS_MULTI_SAMPLE_IDX]
        multiSample: sample[IS_MULTI_SAMPLE_IDX]
      } | set {sampleTypeReads}

      // Make sure that the number of contigs per group matches the number of read samples per group because certain samples may fail.
      sampleTypeReads.multiSample 
        | map { sample -> [sample[SAMPLE_IDX], sample[READS_FILE_IDX]] } 
        | combine(wOntAssemblyList.out.contigs, by: SAMPLE_IDX) | set { qualityCheckedData }
      
      // Check the number of samples per group
      // If there is more than one sample then go on to multibinning
      // otherwise continue with single binning
      qualityCheckedData | join(binningLabels | map { sample -> [sample[SAMPLE_IDX], sample[GROUP_2_IDX], sample[GROUP_SIZE_IDX]]}, by: SAMPLE_IDX) 
        | map { sample, reads, contigs, group, groupSize -> tuple( groupKey(group, groupSize), [sample, reads, contigs, group, groupSize]) }
        | groupTuple(remainder: true)
        | branch { group, samples ->
            singleSample: samples.size() == 1
            multiSample: samples.size() > 1
            failedSample: samples.size() == 0 
        } | set { checkedSamples }

        checkedSamples.multiSample 
            | map{ group, samples -> samples} | flatMap | set { multiSamples}

        checkedSamples.singleSample 
            | map{ group, samples -> samples} | flatMap | set { singleSample}

        multiSamples | multiMap { sample, reads, contigs, group, groupSize  ->
            contigs: [sample, contigs]
            reads: [sample, reads]
            binningLabels: [sample, group, groupSize]
        } | set { multiSamplesInput } 

      wMultiBinningLongReadList(multiSamplesInput.contigs,
        multiSamplesInput.reads, 
        multiSamplesInput.binningLabels, medianQuality)

        singleSample | multiMap { sample, reads, contigs, group, groupSize  ->
            contigs: [sample, contigs]
            reads: [sample, reads]
        } | set { singleSampleInput } 

      wLongReadBinningList(wOntAssemblyList.out.contigs | mix(singleSampleInput.contigs), 
        sampleTypeReads.singleSample | map { sample -> [sample[SAMPLE_IDX], sample[READS_FILE_IDX]]} | mix(singleSampleInput.reads), wOntAssemblyList.out.graph, \
    	wOntAssemblyList.out.headerMapping, wOntAssemblyList.out.info, medianQuality)

      wLongReadBinningList.out.notBinnedContigs 
        | mix(wMultiBinningLongReadList.out.notBinnedContigs)
        | set { notBinnedContigs }

      wLongReadBinningList.out.bins
        | mix(wMultiBinningLongReadList.out.bins)
        | set { bins }

      wLongReadBinningList.out.binsStats
        | mix(wMultiBinningLongReadList.out.binsStats)
        | set { binsStats }

      wLongReadBinningList.out.mapping
        | mix(wMultiBinningLongReadList.out.mapping)
        | set { mapping }

      wLongReadBinningList.out.unmappedReads
        | mix(wMultiBinningLongReadList.out.unmappedReads)
        | set { unmappedReads }

      wLongReadBinningList.out.binContigMapping
        | mix(wMultiBinningLongReadList.out.binContigMapping)
        | set { binContigMapping}

      wLongReadBinningList.out.contigCoverage
        | mix(wMultiBinningLongReadList.out.contigCoverage)
        | set { contigCoverage }

    emit:
      contigs = wOntAssemblyList.out.contigs
      binContigMapping = binContigMapping
      notBinnedContigs = notBinnedContigs
      bins = bins 
      binsStats = binsStats
      mapping = mapping
      unmappedReads = unmappedReads
      contigCoverage = contigCoverage
      reads = ontQCReads
      gfa = wOntAssemblyList.out.graph
      medianQuality = medianQuality
}

workflow _wProcessHybrid {
    take:
      reads
      binningLabels
    main:
      //Illumina QC:
      illuminaReads = reads  | map { it -> [ it.SAMPLE, it.READS1, it.READS2 ]}
      wShortReadQualityControlList(illuminaReads)
      wShortReadQualityControlList.out.readsPair \
 	| join(wShortReadQualityControlList.out.readsSingle) | set { qcReads }

      //ONT QC:
      ontReads = reads | map { it -> [ it.SAMPLE, it.ONT ]}
      wOntQualityControlList(ontReads)
      wOntQualityControlList.out.reads | set { ontQCReads }
      wOntQualityControlList.out.medianQuality | set { medianQuality }

      //combine qc-ed ont and illumina reads and medianQuality:
      combinedReads = ontQCReads.join(qcReads).join(medianQuality)

      //Run Assembly:
      wHybridAssemblyList(combinedReads)

      //Run Binning:
      // Samples of a multi binning group are co-binned if multiBinningHybrid is enabled,
      // otherwise they are binned individually.
      runMultiBinning = params.steps.containsKey("multiBinningHybrid")

      if(!runMultiBinning) {
        binningLabels \
          | filter { _sample, _group, isMultiSample, _groupCount -> isMultiSample } \
          | view { sample, _group, _isMultiSample, _groupCount -> "WARNING: multiBinningHybrid is not enabled, " \
                + "hybrid sample ${sample} will be binned individually." }
      }

      // [SAMPLE, ONT, PAIRED, UNPAIRED, MEDIAN QUALITY, CONTIGS, GROUP, IS MULTI SAMPLE, GROUP COUNT]
      HYBRID_GROUP_IDX = 6
      HYBRID_GROUP_COUNT_IDX = 8
      combinedReads \
        | join(wHybridAssemblyList.out.contigs) \
        | join(binningLabels) \
        | branch { _sample, _ont, _paired, _unpaired, _quality, _contigs, _group, isMultiSample, _groupCount ->
            singleSample: !runMultiBinning || !isMultiSample
            multiSample: true
        } | set { sampleType }

      // Check the number of samples per group, because certain samples may fail during QC or assembly.
      // If there is more than one sample left then go on to multi binning, otherwise continue with single binning.
      sampleType.multiSample \
        | map { sample -> tuple(groupKey(sample[HYBRID_GROUP_IDX], sample[HYBRID_GROUP_COUNT_IDX]), sample) } \
        | groupTuple(remainder: true) \
        | branch { _group, samples ->
            singleSample: samples.size() == 1
            multiSample: samples.size() > 1
        } | set { checkedSamples }

      // The group size is set to the number of samples that are left, so that later grouping steps do not wait for failed samples.
      checkedSamples.multiSample \
        | flatMap { _group, samples -> samples.collect { sample -> sample.take(HYBRID_GROUP_COUNT_IDX) + [samples.size()] } } \
        | multiMap { sample, ont, paired, unpaired, quality, contigs, group, _isMultiSample, groupCount ->
            contigs: [sample, contigs]
            reads: [sample, ont, paired, unpaired, quality]
            binningLabels: [sample, group, groupCount]
        } | set { multiSamplesInput }

      sampleType.singleSample \
        | mix(checkedSamples.singleSample | flatMap { _group, samples -> samples }) \
        | multiMap { sample, ont, paired, unpaired, quality, contigs, _group, _isMultiSample, _groupCount ->
            contigs: [sample, contigs]
            reads: [sample, ont, paired, unpaired, quality]
        } | set { singleSampleInput }

      wHybridBinningList(singleSampleInput.contigs, singleSampleInput.reads)

      wMultiBinningHybridList(multiSamplesInput.contigs, multiSamplesInput.reads, multiSamplesInput.binningLabels)

      wHybridBinningList.out.notBinnedContigs | mix(wMultiBinningHybridList.out.notBinnedContigs) | set { notBinnedContigs }
      wHybridBinningList.out.bins | mix(wMultiBinningHybridList.out.bins) | set { bins }
      wHybridBinningList.out.binsStats | mix(wMultiBinningHybridList.out.binsStats) | set { binsStats }
      wHybridBinningList.out.mapping | mix(wMultiBinningHybridList.out.mapping) | set { mapping }
      wHybridBinningList.out.unmappedReads | mix(wMultiBinningHybridList.out.unmappedReads) | set { unmappedReads }
      wHybridBinningList.out.contigCoverage | mix(wMultiBinningHybridList.out.contigCoverage) | set { contigCoverage }
      wHybridBinningList.out.binContigMapping | mix(wMultiBinningHybridList.out.binContigMapping) | set { binContigMapping }

    emit:
      contigs = wHybridAssemblyList.out.contigs
      notBinnedContigs = notBinnedContigs
      bins = bins
      binsStats = binsStats
      mapping = mapping
      unmappedReads = unmappedReads
      contigCoverage = contigCoverage
      binContigMapping = binContigMapping
      combinedReads = combinedReads
      readsPair = wShortReadQualityControlList.out.readsPair
      readsSingle = wShortReadQualityControlList.out.readsSingle
      readsPairSingle = qcReads
      readsONT = ontQCReads
      fastg = wHybridAssemblyList.out.fastg
      gfa = wHybridAssemblyList.out.gfa
      medianQuality = medianQuality
}

workflow _wMagAttributes {
  take:
    generatedBins
    recruitedGenomes
  main:
    wMagAttributesList(Channel.value("generated"), generatedBins)
    wRecruitedGenomesAttributesList(Channel.value("recruited"), recruitedGenomes)
 emit:
    checkm = wMagAttributesList.out.checkm | mix(wRecruitedGenomesAttributesList.out.checkm)
    gtdb = wMagAttributesList.out.gtdb | mix(wRecruitedGenomesAttributesList.out.gtdb)
    gtdbMissing = wMagAttributesList.out.gtdbMissing | mix(wRecruitedGenomesAttributesList.out.gtdbMissing)
    generatedCheckmFiles = wMagAttributesList.out.checkmFiles
    gtdbCombinedSummaryFiles = wMagAttributesList.out.gtdbCombinedSummaryFiles 
}


/*
* 
* Main workflow entrypoint. Takes list of files containing reads as input and produces assembly, binning, dereplication and metabolomics 
* results depending on the specification of the input.yml.
* 
* Input file with columns seperated by tabs: 
* Dataset_ID Left_Read Right_Read
*
* Left and right read could be https, s3 links or file path. 
*/
workflow wFullPipeline {

    _wConfigurePipeline()

    inputSamples = wInputFile()

    inputSamples | filter({ sample -> sample.TYPE == 'ILLUMINA' }) | set { illuminaInputSamples } 
    illumina = _wProcessIllumina( illuminaInputSamples | map { it -> [ it.SAMPLE, it.READS1, it.READS2 ]}, 
    illuminaInputSamples | map { it -> [ it.SAMPLE, it.MULTI_BINNING_GROUP, it.DO_MULTI_BINNING_GROUP, it.MULTI_BINNING_GROUP_COUNT]})

    inputSamples | filter({ sample -> sample.TYPE == 'OXFORD_NANOPORE' }) | set { nanoporeSamples }
    ont = _wProcessOnt(nanoporeSamples | map { it -> [ it.SAMPLE, it.READS ]},
    nanoporeSamples | map { it -> [ it.SAMPLE, it.MULTI_BINNING_GROUP, it.DO_MULTI_BINNING_GROUP, it.MULTI_BINNING_GROUP_COUNT]})

    inputSamples | filter({ sample -> sample.TYPE == 'HYBRID' }) | set { hybridSamples }
    hybrid = _wProcessHybrid(hybridSamples,
    hybridSamples | map { it -> [ it.SAMPLE, it.MULTI_BINNING_GROUP, it.DO_MULTI_BINNING_GROUP, it.MULTI_BINNING_GROUP_COUNT]})

    ont.binsStats | mix(illumina.binsStats) | mix (hybrid.binsStats) | set { binsStats }

    SAMPLE_IDX = 0
    NOT_BINNED_PATH_IDX = 1
    ont.notBinnedContigs | mix(illumina.notBinnedContigs) | mix(hybrid.notBinnedContigs) 
       | map { notBinned -> [ notBinned[SAMPLE_IDX], notBinned[SAMPLE_IDX] + "_notBinned", notBinned[NOT_BINNED_PATH_IDX]]} \
       | set { notBinnedContigs }

    ont.binsStats | mix(illumina.binsStats) | mix(hybrid.binsStats) 
	| map{ bin -> [bin.SAMPLE, bin.BIN_ID, bin.PATH]} \
        | set { bins }

    illumina.fastg | mix(hybrid.fastg) | set { fastg }

    ont.gfa | mix(hybrid.gfa) | set { gfa }

    // Hybrid samples provide only their Illumina mapping (abundances of hybrid samples are based on Illumina reads).
    ont.mapping | mix(illumina.mapping) | mix(hybrid.mapping) | set { mapping } 

    // Hybrid samples: Nanopore and Illumina reads that could not be mapped to the hybrid assembly
    // are used together (same approach as in the hybrid binning).
    wFragmentRecruitmentList(illumina.unmappedReads, ont.unmappedReads, ont.medianQuality, \
        hybrid.unmappedReads, hybrid.medianQuality)

    ont.unmappedReads | mix(illumina.unmappedReads) | mix(hybrid.unmappedReads) | set { unmappedReads } 

    ont.contigCoverage | mix(illumina.contigCoverage) | mix(hybrid.contigCoverage) | set { contigCoverage } 

    ont.binContigMapping | mix(illumina.binContigMapping) | mix(hybrid.binContigMapping) | set { binContigMapping } 

    wSaveSettingsList(inputSamples | map { it -> it.SAMPLE })

    MAX_KMER = 0
    // Hybrid samples are treated like Illumina samples (plasmid coverage is based on the Illumina reads only).
    wPlasmidsList(bins | mix(notBinnedContigs), fastg | mix(gfa | combine(Channel.value(MAX_KMER))) | join(mapping) \
	,illumina.readsPairSingle | mix(hybrid.readsPairSingle), ont.reads, ont.medianQuality)

    ont.bins | mix(illumina.bins) | mix(hybrid.bins) | set {generatedBinsFiles}

    _wMagAttributes(generatedBinsFiles, wFragmentRecruitmentList.out.foundGenomesPerSample)
    _wMagAttributes.out.checkm | set { checkm }
    _wMagAttributes.out.gtdb | set { gtdb }
    _wMagAttributes.out.gtdbMissing | set { gtdbMissing }
    _wMagAttributes.out.gtdbCombinedSummaryFiles | set { gtdbCombinedSummaryFiles }
    _wMagAttributes.out.generatedCheckmFiles | set { generatedCheckmFiles }

    mapJoin(checkm, binsStats | mix(wFragmentRecruitmentList.out.binsStats), "BIN_ID", "BIN_ID") \
	 |  set { binsStats }
     
    wAnnotatePlasmidList(Channel.value("plasmid"), Channel.value("meta"), \
    wPlasmidsList.out.newPlasmids | _wCreateProkkaInput, wPlasmidsList.out.newPlasmidsCoverage, \
    wPlasmidsList.out.newPlasmidsStats, wPlasmidsList.out.newPlasmids | map { [it[SAMPLE_IDX], 1] })

    generatedBinsFiles | map { sample, bins -> [sample, bins.size()] } | set { binsCounter }

    _wCreateProkkaGtdbInput(bins, gtdb, gtdbMissing)
    wAnnotateBinsList(Channel.value("binned"), Channel.value("single"), _wCreateProkkaGtdbInput.out.prokkaInput, \
        contigCoverage, binContigMapping, binsCounter)

    wFragmentRecruitmentList.out.foundGenomesPerSample | map { sample, genomes -> [sample, genomes.size()] } | set { recruitedGenomesCounter }
    wAnnotateRecruitedGenomesList(Channel.value("binned"), Channel.value("single"), wFragmentRecruitmentList.out.foundGenomesSeperated | _wCreateProkkaInput, \
    wFragmentRecruitmentList.out.contigCoverage, wFragmentRecruitmentList.out.genomeContigMapping, recruitedGenomesCounter)

    wAnnotateUnbinnedList(Channel.value("unbinned"), Channel.value("meta"), notBinnedContigs | _wCreateProkkaInput, \
    contigCoverage, binContigMapping, notBinnedContigs | map { it -> [it[SAMPLE_IDX], 1] })

    BIN_ID_IDX = 1
    PATH_IDX = 2
    wAnnotateBinsList.out.proteins \
	| map{ it -> [SAMPLE: it[SAMPLE_IDX], BIN_ID: it[BIN_ID_IDX], PROTEINS: it[PATH_IDX]] } | set { proteins}

    wAnalyseMetabolitesList(binsStats, mapJoin(checkm, proteins, "BIN_ID", "BIN_ID"))

    // If MMseqs was also executed on MAGs then the groupTuple operator should be adjusted
    // to wait for the correct number of MAGs. 
    ADDITIONAL_NOT_BINNED = 1
    MMSEQS_TAX_RUN_ON_MAGS = false 
    MMSEQS_TAX_RUN_ONLY_ON_NOT_BINNED = 1
    MMSEQS_TAX_RUN_MAGS_AND_NOT_BINNED = 2 
    // MMseqs2 taxonomy and Metabuli are mutually exclusive and both feed the EMGB export.
    if(params.steps?.annotation?.mmseqs2_taxonomy?.runOnMAGs || params.steps?.annotation?.metabuli?.runOnMAGs){
        MMSEQS_TAX_RUN_ON_MAGS = true
    }


    // Export json files for EMGB
    wEMGBList(illumina.contigs | mix(ont.contigs) | mix(hybrid.contigs),\
	mapping, \
        generatedBinsFiles, \
        gtdbCombinedSummaryFiles, \
        generatedCheckmFiles, \
        wAnnotateBinsList.out.gff | mix(wAnnotateUnbinnedList.out.gff) \
		| combine(binsCounter | map { sample, counter -> [sample, counter+ADDITIONAL_NOT_BINNED] }, by: SAMPLE_IDX), \
        wAnnotateBinsList.out.ffn | mix(wAnnotateUnbinnedList.out.ffn) 
		| combine(binsCounter | map { sample, counter -> [sample, counter+ADDITIONAL_NOT_BINNED] }, by: SAMPLE_IDX), \
        wAnnotateBinsList.out.faa | mix(wAnnotateUnbinnedList.out.faa) 
		| combine(binsCounter | map { sample, counter -> [sample, counter+ADDITIONAL_NOT_BINNED] }, by: SAMPLE_IDX), \
        wAnnotateBinsList.out.mmseqs2_taxonomy | mix(wAnnotateUnbinnedList.out.mmseqs2_taxonomy) \
		| combine(binsCounter \
		| map { sample, counter -> [sample, MMSEQS_TAX_RUN_ON_MAGS ? MMSEQS_TAX_RUN_MAGS_AND_NOT_BINNED:MMSEQS_TAX_RUN_ONLY_ON_NOT_BINNED ] }, by: SAMPLE_IDX), \
        wAnnotateBinsList.out.blast | mix(wAnnotateUnbinnedList.out.blast)\
                | map { sample, type, db, blastResult -> [sample, db, blastResult] } \
		| combine(binsCounter | map { sample, counter -> [sample, counter+ADDITIONAL_NOT_BINNED] }, by: SAMPLE_IDX),  \
   )

   // Aggregate results of multiple samples (dereplication, read mapping, co-occurrence, ...)
   // Hybrid samples: only the Illumina reads are used for read mapping and abundance estimation.
   _wAggregate(ont.reads, ont.medianQuality, illumina.readsPair | mix(hybrid.readsPair), illumina.readsSingle | mix(hybrid.readsSingle), binsStats, \
	gtdb,  wAnalyseMetabolitesList.out.models)
}

/*
* Entrypoint when no entrypoint is set - should be extended with different params.mode because entrypoints are deprecated. 
*/
workflow {
    wFullPipeline()
}
