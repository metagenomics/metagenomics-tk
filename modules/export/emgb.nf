import java.util.regex.*;

include { pDumpLogs } from '../utils/processes'

include { wSaveSettingsList } from '../config/module'
include { _wGetCheckm; _wGetAssemblyFiles; _wGetIlluminaBinningFiles } from '../utils/workflows'
include { collectModuleFiles } from '../utils/processes'



process pEMGBAnnotatedContigs {

    container "${params.emgbAnnotatedContigs_image}"

    tag "Sample: $sample"

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename -> Output.getOutput("${sample}", params.runid, "emgb", params.modules.export, filename) }

    memory { Utils.getMemoryResources(params.resources.small, "${sample}", task.attempt, params.resources) }

    cpus { Utils.getCPUsResources(params.resources.small, "${sample}", task.attempt, params.resources) }

    when params.steps.containsKey("export") && params.steps.export.containsKey("emgb")

    containerOptions (params.apptainer ? "" : " --entrypoint='' ")

    input:
    tuple val(sample), path(contigs), path(mapping), path("bins/*")

    output:
    tuple val("${sample}"), path("${sample}.contigs.json.gz"), emit: json
    tuple env(FILE_ID), val("${output}"), val(params.LOG_LEVELS.INFO), file(".command.sh"), \
	file(".command.out"), file(".command.err"), file(".command.log"), emit: logs

    script:
    output = Output.getOutput("${sample}", params.runid, "emgb", params.modules.export, "")
    template 'emgbAnnotatedContigs.sh'
}


process pEMGBAnnotatedBins {

    container "${params.emgbAnnotatedBins_image}"

    tag "Sample: $sample"

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename -> Output.getOutput("${sample}", params.runid, "emgb", params.modules.export, filename) }

    when params.steps.containsKey("export") && params.steps.export.containsKey("emgb")

    containerOptions (params.apptainer ? "" : " --entrypoint='' ")

    label 'tiny'

    input:
    tuple val(sample), path(checkm), path(gtdbtk), path("bins/*")

    output:
    tuple val("${sample}"), path("${sample}.bins.json.gz"), emit: json
    tuple env(FILE_ID), val("${output}"), val(params.LOG_LEVELS.INFO), file(".command.sh"), \
	file(".command.out"), file(".command.err"), file(".command.log"), emit: logs

    script:
    output = Output.getOutput("${sample}", params.runid, "emgb", params.modules.export, "")
    template 'emgbAnnotatedBins.sh'
}


process pEMGBAnnotatedGenes {

    container "${params.emgbAnnotatedGenes_image}"

    tag "Sample: $sample"

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename -> Output.getOutput("${sample}", params.runid, "emgb", params.modules.export, filename) }

    secret { Utils.getSecrets(["${S3_EMGB_TITLES_ACCESS}", "${S3_EMGB_KEGG_ACCESS}"], ["S3_EMGB_TITLES_ACCESS", "S3_EMGB_KEGG_ACCESS"], ["S3_EMGB_TITLES_SECRET", "S3_EMGB_KEGG_SECRET"] ) }

    containerOptions Utils.getDockerMount(params.steps?.export?.emgb?.titles?.database, params, apptainer=params.apptainer) \
	+ Utils.getDockerMount(params.steps?.export?.emgb?.kegg?.database, params, apptainer=params.apptainer) + (params.apptainer ? "" : Utils.getDockerNetwork() + " --entrypoint='' ")

    when params.steps.containsKey("export") && params.steps.export.containsKey("emgb")

    memory { Utils.getMemoryResources(params.resources.medium, "${sample}", task.attempt, params.resources) }

    cpus { Utils.getCPUsResources(params.resources.medium, "${sample}", task.attempt, params.resources) }

    beforeScript Utils.getCreateDatabaseDirCommand("${params.polished.databases}")

    input:
    tuple val(sample), path("gff/*"), path("ffn/*"), path("faa/*"), path("taxonomy/*"), path("blastResult/*"), path("blastKeggResult/*"), path("bins/*")

    output:
    tuple val("${sample}"), path("${sample}.genes.json.gz"), emit: json
    tuple env(FILE_ID), val("${output}"), val(params.LOG_LEVELS.INFO), file(".command.sh"), \
	file(".command.out"), file(".command.err"), file(".command.log"), emit: logs

    script:
    TITLES_S5CMD_PARAMS=params?.steps?.export?.emgb?.titles?.database?.download?.s5cmd?.params ?: "" 
    TITLES_DOWNLOAD_LINK=params?.steps?.export?.emgb?.titles?.database?.download?.source ?: ""
    TITLES_MD5SUM=params.steps?.export?.emgb?.titles?.database?.download?.md5sum ?: ""
    TITLES_EXTRACTED_DB=params.steps?.export?.emgb?.titles?.database?.extractedDBPath ?: ""
    KEGG_S5CMD_PARAMS=params?.steps?.export?.emgb?.kegg?.database?.download?.s5cmd?.params ?: "" 
    KEGG_DOWNLOAD_LINK=params?.steps?.export?.emgb?.kegg?.database?.download?.source ?: ""
    KEGG_MD5SUM=params.steps?.export?.emgb?.kegg?.database?.download?.md5sum ?: ""
    KEGG_EXTRACTED_DB=params.steps?.export?.emgb?.kegg?.database?.extractedDBPath ?: ""
 
    S3_EMGB_TITLES_ACCESS=params?.steps?.export?.emgb?.titles?.database?.download?.s5cmd \
	&& TITLES_S5CMD_PARAMS.indexOf("--no-sign-request") == -1 ? "\$S3_EMGB_TITLES_ACCESS" : ""
    S3_EMGB_TITLES_SECRET=params?.steps?.export?.emgb?.titles?.database?.download?.s5cmd \
	&& TITLES_S5CMD_PARAMS.indexOf("--no-sign-request") == -1 ? "\$S3_EMGB_TITLES_SECRET" : ""

    S3_EMGB_KEGG_ACCESS=params?.steps?.export?.emgb?.kegg?.database?.download?.s5cmd && KEGG_S5CMD_PARAMS.indexOf("--no-sign-request") == -1 ? "\$S3_EMGB_KEGG_ACCESS" : ""
    S3_EMGB_KEGG_SECRET=params?.steps?.export?.emgb?.kegg?.database?.download?.s5cmd && KEGG_S5CMD_PARAMS.indexOf("--no-sign-request") == -1 ? "\$S3_EMGB_KEGG_SECRET" : ""
    output = Output.getOutput("${sample}", params.runid, "emgb", params.modules.export, "")
    template 'emgbAnnotatedGenes.sh'
}

/*
* This entrypoint transforms toolkit outputs to json files that can be imported in emgb. 
* The input files are automatically fetched as long as they adhere to the pipeline specification document (see documentation).
*/
workflow _wExportPipeline {
    def input = params.input
    def runID = params.runid

    SAMPLE_IDX = 0

    // List all available SRAIDs
    Channel.from(file(input).list()) | filter({ path -> !(path ==~ /.*summary$/) && !(path ==~ /null$/) }) \
     | filter({ path -> !(path ==~ /.*AGGREGATED$/)}) \
     | set { sraDatasets }

    // Save config File
    wSaveSettingsList(sraDatasets)

    sraDatasets | map { sra ->  [sra, input + "/" + sra + "/" + runID + "/" ]} \
     | set {sraIDs}

    // List all files in sample directories
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.qc])} | set { qcFiles }
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.binning]) } \
	| set { binningFilesIllumina } 

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.multiBinning]) } \
	| set { multiBinningFilesIllumina } 

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.binningONT])} \
        | set { binningONTFiles }

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.multiBinningONT])} \
        | set { multiBinningONTFiles }

    // Hybrid binning files are kept separately, because the bin refinement (magscot) filter only applies to Illumina.
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.binningHybrid, params.modules.multiBinningHybrid])} \
        | set { binningHybridFiles }

    binningFilesIllumina 
        | mix(multiBinningFilesIllumina)
        | mix(binningONTFiles) 
        | mix(multiBinningONTFiles) 
        | set {binningFiles}

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.magAttributes])} \
	| set { selectedSRAMagAttributes}

    // Checkm files
    selectedSRAMagAttributes | _wGetCheckm 
    _wGetCheckm.out.checkmFiles | set { checkmFiles }

    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.assemblyONT]) } | set { assemblyONTFiles } 
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.assembly]) } | set { assemblyIlluminaFiles }
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.assemblyHybrid]) } | set { assemblyHybridFiles }
    sraIDs | flatMap { sraID, path -> collectModuleFiles(path, sraID, [params.modules.annotation])} | set { selectedAnnotation}

    assemblyONTFiles | mix(assemblyIlluminaFiles) | mix(assemblyHybridFiles) | _wGetAssemblyFiles 
    _wGetAssemblyFiles.out.illuminaAssembly | mix(_wGetAssemblyFiles.out.ontAssembly) \
     | mix(_wGetAssemblyFiles.out.hybridAssembly) | set { assembly } 

    // get Bins
    Pattern binsIlluminaPattern = Pattern.compile('.*/binning/' + params.modules.binning.version.major + '..*/.*/.*_bin.*.fa$')
    binningFiles | _wGetIlluminaBinningFiles | filter({ sra, path -> binsIlluminaPattern.matcher(path.toString()).matches()}) \
     | set{ illuminaBins }

    Pattern multiBinningBinsIlluminaPattern = Pattern.compile('.*/multiBinning/' + params.modules.multiBinning.version.major + '..*/.*/.*_bin.*.fa$')
    binningFiles | _wGetIlluminaBinningFiles | filter({ sra, path -> multiBinningBinsIlluminaPattern.matcher(path.toString()).matches()}) \
     | set{ multiBinningIlluminaBins }

    Pattern multiBinningBinsONTPattern = Pattern.compile('.*/multiBinningONT/' + params.modules.multiBinningONT.version.major + '..*/.*/.*_bin.*.fa$')
    binningFiles | filter({ sra, path -> multiBinningBinsONTPattern.matcher(path.toString()).matches()}) \
     | set{ multiBinningONTBins }

    Pattern binsHybridPattern = Pattern.compile('.*/binningHybrid/' + params.modules.binningHybrid.version.major + '..*/.*/.*_bin.*.fa$')
    Pattern multiBinsHybridPattern = Pattern.compile('.*/multiBinningHybrid/' + params.modules.multiBinningHybrid.version.major + '..*/.*/.*_bin.*.fa$')
    binningHybridFiles | filter({ sra, path -> binsHybridPattern.matcher(path.toString()).matches() \
        || multiBinsHybridPattern.matcher(path.toString()).matches()}) \
     | set{ hybridBins }

    Pattern binsONTPattern = Pattern.compile('.*/binningONT/' + params.modules.binningONT.version.major + '..*/.*/.*_bin.*.fa$')
    binningFiles | filter({ sra, path -> binsONTPattern.matcher(path.toString()).matches()}) \
     | mix(illuminaBins) 
     | mix(multiBinningIlluminaBins) 
     | mix(multiBinningONTBins)
     | mix(hybridBins)
     | groupTuple(by: SAMPLE_IDX) | set{ binFiles }

    MAX_BIN_COUNTER = 1000000
    // get not Binned gff files
    Pattern annotationNotBinnedGffPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/prokka/.*_notBinned.prokka.gff.gz$' )
    selectedAnnotation | filter({ sra, path -> annotationNotBinnedGffPattern.matcher(path.toString()).matches()}) \
     | set { notBinnedGff }

    // get Bin gff files
    Pattern annotationGffPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/prokka/.*_bin..*.prokka.gff.gz$' )
    selectedAnnotation | filter({ sra, path -> annotationGffPattern.matcher(path.toString()).matches()}) \
     | mix(notBinnedGff) | map { sra, path -> [sra, file(path).baseName, path, MAX_BIN_COUNTER] }  | set { gff }

    // get not binned ffn files
    Pattern annotationNotBinnedFfnPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/prokka/.*_notBinned.ffn.gz$' )
    selectedAnnotation | filter({ sra, path -> annotationNotBinnedFfnPattern.matcher(path.toString()).matches()}) \
     | set { notBinnedFfn }

    // get ffn files
    Pattern annotationFfnPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/prokka/.*_bin..*.ffn.gz$' )
    selectedAnnotation | filter({ sra, path -> annotationFfnPattern.matcher(path.toString()).matches()}) \
     | mix(notBinnedFfn) | map { sra, path -> [sra, file(path).baseName, path, MAX_BIN_COUNTER] } | set { ffn }

    // not Binned faa files
    Pattern annotationNotBinnedPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/prokka/.*_notBinned.faa.gz$' )
    selectedAnnotation | filter({ sra, path -> annotationNotBinnedPattern.matcher(path.toString()).matches()}) \
     | set { notBinnedFaa }

    // get Bin faa files
    Pattern annotationFnaPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/prokka/.*_bin..*.faa.gz$' )
    selectedAnnotation | filter({ sra, path -> annotationFnaPattern.matcher(path.toString()).matches()}) \
     | mix(notBinnedFaa) | map { sra, path -> [sra, file(path).baseName, path, MAX_BIN_COUNTER] } | set { faa }

    // Check config files for the database that should be used for emgb
    def TAXONOMY_DB = "gtdb"
    def BLAST_DB = "uniref90"
    if(params.steps.containsKey("export") \
	&& params.steps.export.containsKey("emgb") \
        && params.steps.export.emgb.containsKey("additionalParams")){

	if(!params.steps.export.emgb.additionalParams.taxonomyDB.isEmpty()){
		TAXONOMY_DB = params.steps.export.emgb.additionalParams.taxonomyDB
	}

	if(!params.steps.export.emgb.additionalParams.blastDB.isEmpty()){
		BLAST_DB = params.steps.export.emgb.additionalParams.blastDB
	}
    }

    // get MMseqs unbinned taxonomy files
    Pattern annotationMmseqsUnbinnedTaxonomyPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + \
	'..*/taxonomy/emgb/.*/.*_unbinned.' + TAXONOMY_DB + '.taxonomy.tsv$' )
    selectedAnnotation | filter({ sra, path -> annotationMmseqsUnbinnedTaxonomyPattern.matcher(path.toString()).matches()}) \
     | map { sra, path -> [sra, TAXONOMY_DB, path, MAX_BIN_COUNTER]  } | set { mmseqsUnbinnedTaxonomy }

    // get MMseqs binned taxonomy files  
    Pattern annotationMmseqsBinnedTaxonomyPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major \
	+ '..*/taxonomy/emgb/.*/.*_binned.' + TAXONOMY_DB + '.taxonomy.tsv$' )
    selectedAnnotation | filter({ sra, path -> annotationMmseqsBinnedTaxonomyPattern.matcher(path.toString()).matches()}) \
     | map { sra, path -> [sra, TAXONOMY_DB, path, MAX_BIN_COUNTER] } | mix(mmseqsUnbinnedTaxonomy) | set { mmseqsTaxonomy }

    // get unbinned blast
    Pattern annotationBlastUnirefUnbinnedPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/(mmseqs2|diamond)/.*/.*_unbinned.' + BLAST_DB + '.blast.tsv$' )
    selectedAnnotation | filter({ sra, path -> annotationBlastUnirefUnbinnedPattern.matcher(path.toString()).matches()}) \
     | map { sra, path -> [sra, BLAST_DB, path, MAX_BIN_COUNTER] } | set { unirefUnbinnedBlast }

    // get binned blast files
    Pattern annotationBlastUnirefBinnedPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/(mmseqs2|diamond)/.*/.*_binned.' + BLAST_DB + '.blast.tsv$' )
    selectedAnnotation | filter({ sra, path -> annotationBlastUnirefBinnedPattern.matcher(path.toString()).matches()}) \
     | map { sra, path -> [sra, BLAST_DB, path, MAX_BIN_COUNTER] } \
     | mix(unirefUnbinnedBlast) | set { unirefBlast }

    // get unbinned kegg blast files
    Pattern annotationBlastKeggUnbinnedPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/(mmseqs2|diamond)/.*/.*_unbinned.kegg.blast.tsv$' )
    selectedAnnotation | filter({ sra, path -> annotationBlastKeggUnbinnedPattern.matcher(path.toString()).matches()}) \
     | map { sra, path -> [sra, "kegg", path, MAX_BIN_COUNTER] } \
     | set { keggUnbinnedBlast }

    // get binned kegg blast files
    Pattern annotationBlastKeggBinnedPattern = Pattern.compile('.*/annotation/' + params.modules.annotation.version.major + '..*/(mmseqs2|diamond)/.*/.*_binned.kegg.blast.tsv$' )
    selectedAnnotation | filter({ sra, path -> annotationBlastKeggBinnedPattern.matcher(path.toString()).matches()}) \
     | map { sra, path -> [sra, "kegg", path, MAX_BIN_COUNTER] } \
     | mix(keggUnbinnedBlast) \
     | set { keggBlast }

    // get gtdbtk summary files
    Pattern gtdbSummaryPattern = Pattern.compile('.*/magAttributes/' + params.modules.magAttributes.version.major + '..*/.*/.*_gtdbtk_generated_summary_raw_combined.tsv$' )
    selectedSRAMagAttributes | filter({ sra, path -> gtdbSummaryPattern.matcher(path.toString()).matches()}) \
     | groupTuple(by: SAMPLE_IDX) | set { gtdbSummaryFiles }

    // get Mapping
    Pattern mappingIlluminaPattern = Pattern.compile('.*/binning/' + params.modules.binning.version.major + '..*/.*/.*.bam$')
    binningFiles | filter({ sra, path -> mappingIlluminaPattern.matcher(path.toString()).matches()}) \
     | set{ illuminaMapping }

    Pattern mappingMultiBinningIlluminaPattern = Pattern.compile('.*/multiBinning/' + params.modules.multiBinning.version.major + '..*/.*/.*.bam$')
    binningFiles | filter({ sra, path -> mappingMultiBinningIlluminaPattern.matcher(path.toString()).matches()}) \
     | set{ multiBinningIlluminaMapping }

    // get ONT mapping files
    Pattern mappingONTPattern = Pattern.compile('.*/binningONT/' + params.modules.binningONT.version.major + '..*/.*/.*.bam$')
    binningFiles | filter({ sra, path -> mappingONTPattern.matcher(path.toString()).matches()}) \
     | set{ ontMapping }

    Pattern multiBinningMappingONTPattern = Pattern.compile('.*/multiBinningONT/' + params.modules.multiBinningONT.version.major + '..*/.*/.*.bam$')
    binningFiles | filter({ sra, path -> multiBinningMappingONTPattern.matcher(path.toString()).matches()}) \
     | set{ multiBinningOntMapping }

    // Hybrid samples: only the Illumina mapping is exported, as in wFullPipeline.
    Pattern mappingHybridPattern = Pattern.compile('.*/binningHybrid/' + params.modules.binningHybrid.version.major + '..*/illuminaMapping/.*.bam$')
    Pattern multiMappingHybridPattern = Pattern.compile('.*/multiBinningHybrid/' + params.modules.multiBinningHybrid.version.major + '..*/illuminaMapping/.*.bam$')
    binningHybridFiles | filter({ sra, path -> mappingHybridPattern.matcher(path.toString()).matches() \
        || multiMappingHybridPattern.matcher(path.toString()).matches()}) \
     | set{ hybridMapping }

    illuminaMapping 
        | mix(multiBinningIlluminaMapping)
        | mix(ontMapping) 
        | mix(multiBinningOntMapping) 
        | mix(hybridMapping)
        | set { mapping } 

    wEMGBList(assembly, \
	mapping, \
        binFiles, \
        gtdbSummaryFiles, \
        checkmFiles, \
        gff, \
        ffn, \
        faa, \
        mmseqsTaxonomy, \
        unirefBlast | mix(keggBlast) \
    )
}

/*
* 
* This entrypoint accepts the following channels with the following example inputs:
*
* contigs:  [test1, /path/to/test1_contigs.fa.gz]
* mapping: [test2, /path/to/test2.bam]
* bins: [test1, [/path/to/test1_bin.1.fa, /path/to/test1_bin.2.fa]]
* gtdbtk: [test2, *_gtdbtk_generated_summary_raw_combined.tsv]
* checkm: [test2, *_checkm_generated.tsv]
* gff,ffn,faa: [test2, test2_bin.2.fa, /path/to/test2_bin.2.prokka.gff.gz, counter] where counter describes the number of input files to expect
* mmseqsTaxonomy: [test1, ncbi_nr, /path/to/test1_binned.ncbi_nr.taxonomy.tsv, 10000]
* blast:
*  [test2, bacmet20_predicted, /path/to/*.bacmet20_predicted.blast.tsv]
*  [test2, kegg, /path/to/*kegg.blast.tsv]
*/
workflow wEMGBList {
  take:
    contigs
    mapping
    bins
    gtdbtk
    checkm
    gff
    ffn
    faa
    mmseqsTaxonomy
    blast
  main:
    SAMPLE_IDX = 0
    contigs |  combine(mapping, by: SAMPLE_IDX) | combine(bins, by: SAMPLE_IDX) | pEMGBAnnotatedContigs
    checkm | combine(gtdbtk, by: SAMPLE_IDX) | combine(bins, by: SAMPLE_IDX) | pEMGBAnnotatedBins

    selectedDBBlastResults = Channel.empty()
    if(params.steps.containsKey("export") \
	&& params.steps.export.containsKey("emgb") \
        && params.steps.export.emgb.containsKey("additionalParams")){
          
        BLAST_DB = "uniref90"
	if(!params.steps.export.emgb.additionalParams.blastDB.trim().isEmpty()){
		BLAST_DB = params.steps.export.emgb.additionalParams.blastDB
	}
    	blast | filter { sample, db, blastResult, counter -> db == BLAST_DB } \
		| map { sample, db, blastResult, counter -> tuple(groupKey(sample.toString(), counter), blastResult) } \
		| groupTuple(remainder: true) | map { sample, blastResult -> [sample.toString(), blastResult] } | set { selectedDBBlastResults }
    }

    selectedTaxonomyDBResult = Channel.empty()
    if(params.steps.containsKey("export") \
	&& params.steps.export.containsKey("emgb") \
        && params.steps.export.emgb.containsKey("additionalParams")){
        TAXONOMY_DB = "gtdb"
	if(!params.steps.export.emgb.additionalParams.taxonomyDB.trim().isEmpty()){
		TAXONOMY_DB = params.steps.export.emgb.additionalParams.taxonomyDB
	}
        mmseqsTaxonomy | filter { sample, db, blastRestults, counter -> db==TAXONOMY_DB } \
		| map { sample, db, blastResults, counter -> tuple(groupKey(sample.toString(), counter), blastResults) } | groupTuple(remainder: true) \
		| map { sample, blastResults -> [sample.toString(), blastResults]} | set { selectedTaxonomyDBResult }
    }

    blast | filter { sample, db, blastResult, counter -> db == "kegg" } \
		| map { sample, db, blastResult, counter -> tuple(groupKey(sample, counter), blastResult) } \
		| groupTuple(remainder: true) | map { sample, blastResult -> [sample.toString(), blastResult] } | set { selectedKeggBlastResults }

    gff | map { sample, bin, gff, counter -> tuple(groupKey(sample, counter), gff) } | groupTuple(remainder: true) \
	| combine(ffn | map { sample, bin, ffn, counter -> tuple(groupKey(sample, counter), ffn) } | groupTuple(remainder: true), by: SAMPLE_IDX) \
	| combine(faa | map { sample, bin, faa, counter -> tuple(groupKey(sample, counter), faa) } | groupTuple(remainder: true), by: SAMPLE_IDX) \
		| map { sample, ffn, faa, gff -> [sample.toString(), ffn, faa, gff] } \
	| combine(selectedTaxonomyDBResult, by: SAMPLE_IDX) \
	| combine(selectedDBBlastResults, by: SAMPLE_IDX) \
	| combine(selectedKeggBlastResults, by: SAMPLE_IDX) \
	| combine(bins, by: SAMPLE_IDX) | pEMGBAnnotatedGenes

    pEMGBAnnotatedContigs.out.logs | mix(pEMGBAnnotatedBins.out.logs, pEMGBAnnotatedGenes.out.logs) | pDumpLogs
}
