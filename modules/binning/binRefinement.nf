include { pProdigal ; pHmmSearch } from '../annotation/module'
include { pCheckM2Eval } from '../magAttributes/module'

/**
 * MAGScoT - Run MAGScoT binning refinement
 * @param sample: Sample name
 * @param contigMaps: Individual contig to bin files from binning algorithms
 * @param allHits: GTDBtk single copy marker identification of all contigs
 * @param contigs: Path to contigs
 * @return: Files containing scores, bin-contig mappings, new bins, and not binned contigs
 *
 * This process runs the MAGScoT R script on the input contig maps
 * to compare and refine the binning of multiple other binners.
 * It outputs several files containing scores, bin-contig mappings, bins, and not binned contigs.
 **/
process pMAGScoT {

    container "${params.magscot_image}"

    tag "Sample: ${sample}"

    label 'small'

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename ->
        Output.getOutput("${sample}", params.runid, "refinement/magscot", params.modules.binning, filename)
    }

    // Override default MAGScoT container entrypoint, so that the "RScript magscot" call that is normally run
    // does not clash with the Nextflow process call "/bin/bash"
    containerOptions params.apptainer ? "" : ' --entrypoint "" '

    when params.steps.containsKey("binRefinement") && params.steps.binRefinement.containsKey("magscot")

    input:
    tuple val(sample), path(contigMaps, name: "contigMaps/contigMap*.tsv"), path(allHits), path(contigs)

    output:
    tuple val("${sample}"), file("${sample}_MagScoT.*"), optional: true, emit: scores
    tuple val("${sample}"), file("${sample}_bin_contig_mapping.tsv"), val(["magscot"]), optional: true, emit: binContigMapping
    tuple val("${sample}"), path("${sample}_bin.*.fa", arity: '0..*'), val(["magscot"]), emit: bins
    tuple val("${sample}"), file("${sample}_notBinned.fa"), val(["magscot"]), optional: true, emit: notBinned
    tuple file(".command.sh"), file(".command.out"), file(".command.err"), file(".command.log")

    shell:
    '''
    # Failsafe to remove header from contigMaps file if it exists
    sed  '/^BIN_ID\tCONTIG\tBINNER$/d' !{contigMaps} > contigMap.tsv
    Rscript /opt/MAGScoT.R !{params.steps?.binRefinement?.magscot?.additionalParams} -i contigMap.tsv --hmm !{allHits} -o !{sample}_MagScoT

    # Create a new binning file according to the naming convention
    echo "Converting MAGScoT binning according to the naming convention"
    echo -e 'BIN_ID\tCONTIG\tBINNER' > !{sample}_bin_contig_mapping.tsv

    # Use head to get the first line, awk to print the first field (the filename),
    # and sed to remove everything up to and including the last dot (.) in the filename, leaving only the file extension.
    # Export the variable to use it in the xargs commands subshell further down
    export EXT=$(head -n 1 contigMap.tsv | awk '{print $1}' | sed 's/.*\\.//')

    # Remove the header and pipe the remaining lines to xargs to run the script line by line
    sed 1d !{sample}_MagScoT.refined.contig_to_bin.out | xargs -n 2 sh -c '
        # Get the first column and separate the number, remove the leading zeros
        binID=$(echo $0 | rev | cut -d"_" -f1 | rev | sed 's/^0*//')
        CONTIG=$1
        # Create a file with the contigs for each bin for reconstruction with seqkit
        echo $CONTIG >> !{sample}_bin.$binID.lst
        echo "!{sample}_bin.$binID.$EXT\t$CONTIG\tMAGScot" >> !{sample}_bin_contig_mapping.tsv
    '
    echo "Done converting"
    # Reconstructing the bins from the converted MAGScoT output list
    echo "Reconstructing bins"
    for bin in !{sample}_bin.*.lst; do
        seqkit grep -f $bin !{contigs} -o ${bin%.lst}.fa.tmp
    done
    echo "Done reconstructing bins"

    # Rename the bins to the naming convention
    for bin in $(find * -name "*bin*.fa.tmp"); do
    	BIN_NAME="$(basename ${bin})"
    	echo "Renaming bin: ${BIN_NAME}"

    	# Get id of the bin (e.g get 2 of the bin SAMPLEID_bin.2.fa.tmp)
    	ID=$(echo ${BIN_NAME} | rev | cut -d '.' -f 3 | rev)
    	echo "Bin id: ${ID}"

    	# Append bin id to every header
    	seqkit replace  -p '(.*)' -r "\\${1} MAG=${ID}" $bin > ${BIN_NAME%.tmp}
    	# Remove temporary file
    	rm $bin
    done

    # Creating un-binned contigs file
    seqkit grep -f <(cat !{sample}_bin.*.lst) -v !{contigs} -o !{sample}_notBinned.fa.tmp
    seqkit replace -p '(.*)' -r "\\${1} MAG=NotBinned" !{sample}_notBinned.fa.tmp > !{sample}_notBinned.fa
    '''
}


process pBinette {

    container "${params.binette_image}"

    tag "Sample: ${sample}"

    memory { Utils.getMemoryResources(params.resources.small, "${sample}", task.attempt, params.resources) }

    cpus { Utils.getCPUsResources(params.resources.small, "${sample}", task.attempt, params.resources) }

    containerOptions Utils.getDockerMount(params.steps?.binRefinement?.binette?.database, params, apptainer=params.apptainer) + (params.apptainer ? "" : Utils.getDockerNetwork()) 

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename ->
        Output.getOutput("${sample}", params.runid, "refinement/binette", params.modules.binning, filename)
    }

    input:
    tuple val(sample), path(contigMaps, name: "contigMaps/contigMap*.tsv"), val(inputMethods), path(contigs)

    output:
    tuple val("${sample}"), file("${sample}_bin_contig_mapping.tsv"), val(["Binette"]), optional: true, emit: binContigMapping
    tuple val("${sample}"), path("${sample}_bin.*.fa", arity: '0..*'), val(["Binette"]), emit: bins
    tuple val("${sample}"), file("${sample}_notBinned.fa"), val(["Binette"]), optional: true, emit: notBinned
    tuple file(".command.sh"), file(".command.out"), file(".command.err"), file(".command.log")

    script:
    S5CMD_PARAMS=params?.steps?.binRefinement?.binette?.database?.download?.s5cmd?.params ?: "" 
    DOWNLOAD_LINK=params?.steps?.binRefinement?.binette?.database?.download?.source ?: ""
    MD5SUM=params.steps?.binRefinement?.binette?.database?.download?.md5sum ?: ""
    EXTRACTED_DB=params.steps?.binRefinement?.binette?.database?.extractedDBPath ?: ""
    S3_checkm2_ACCESS=params?.steps?.binRefinement?.binette?.database?.download?.s5cmd && S5CMD_PARAMS.indexOf("--no-sign-request") == -1 ? "\$S3_checkm2_ACCESS" : ""
    S3_checkm2_SECRET=params?.steps?.binRefinement?.binette?.database?.download?.s5cmd && S5CMD_PARAMS.indexOf("--no-sign-request") == -1 ? "\$S3_checkm2_SECRET" : ""
    """
    if [ -z "${EXTRACTED_DB}" ]
    then
      DATABASE=${params.polished.databases}/checkm2
      LOCK_FILE=\${DATABASE}/lock.txt

      if [ ! -z "${S3_checkm2_ACCESS}" ]
      then
        export AWS_ACCESS_KEY_ID=${S3_checkm2_ACCESS}
        export AWS_SECRET_ACCESS_KEY=${S3_checkm2_SECRET}
      fi

      # Download checkm database if necessary
      mkdir -p \${DATABASE}
      flock \${LOCK_FILE} concurrentDownload.sh --output=\${DATABASE} \
        --link=${DOWNLOAD_LINK} \
        --httpsCommand="wgetStatic --no-check-certificate -O checkm2.tar.gz ${DOWNLOAD_LINK} && tar -xzvf checkm2.tar.gz && rm checkm2.tar.gz" \
        --s3FileCommand="s5cmd ${S5CMD_PARAMS} cp --concurrency ${task.cpus} ${DOWNLOAD_LINK} checkm2.tar.gz && tar -xzvf checkm2.tar.gz && rm checkm2.tar.gz" \
        --s3DirectoryCommand="s5cmd ${S5CMD_PARAMS} cp --concurrency ${task.cpus} ${DOWNLOAD_LINK} . " \
        --s5cmdAdditionalParams="${S5CMD_PARAMS}" \
        --localCommand="tar -xzvf ${DOWNLOAD_LINK}" \
        --expectedMD5SUM=${MD5SUM}
     
      export CHECKM2DB=\$(find \${DATABASE} -name "*.dmnd")
    else
      export CHECKM2DB=\$(find ${EXTRACTED_DB} -name "*.dmnd")
    fi

    mkdir binetteInput
    for map in \$(find contigMaps ! -type d); do 
      csvtk cut -t -f CONTIG,BIN_ID \${map} | tail -n +2 > binetteInput/\$(basename \${map})
    done

    binette ${params.steps.binRefinement.binette.additionalParams} --contig2bin_tables binetteInput/* --contigs ${contigs} --checkm2_db \${CHECKM2DB} 

    BIN_CONTIG_MAPPING=${sample}_bin_contig_mapping.tsv
    echo -e "BIN_ID\tCONTIG\tBINNER" > \${BIN_CONTIG_MAPPING}
    for bin in \$(find results/final_bins -name "bin*.fa"); do
      BIN_NUM=\$(echo "\$bin" | grep -oE 'bin[0-9]+' | grep -oE '[0-9]+')

      BIN_NAME="${sample}_bin.\${BIN_NUM}.fa"

      # Get id of the bin (e.g get 2 of the bin SAMPLEID_bin.2.fa)
      ID=\$(echo \${BIN_NAME} | rev | cut -d '.' -f 2 | rev)

      # Append bin id to every header
      seqkit replace  -p '(.*)' -r "\\\${1} MAG=\${ID}" \$bin > \${BIN_NAME}

      # Create bin to contig mapping and add the used binner to each line
      grep ">" \${bin} | sed 's/>//g' \
        | sed "s/^/\${BIN_NAME}\t/g;s/\$/\tbinette/" >> \${BIN_CONTIG_MAPPING}
    done

    # return not binned fasta files
    BINNED_IDS=binned.tsv
    NOT_BINNED=${sample}_notBinned.fa
    grep -h ">" \$(find results/final_bins -name "bin*.fa") | tr -d ">" > \${BINNED_IDS}
    if [ -s \${BINNED_IDS} ]; then
      # Get all not binned Ids
      seqkit grep -vf \${BINNED_IDS} ${contigs} \
        | seqkit replace  -p '(.*)' -r "\\\${1} MAG=NotBinned" > \${NOT_BINNED}
    else
      seqkit replace  -p '(.*)' -r "\\\${1} MAG=NotBinned" ${contigs} > \${NOT_BINNED}
    fi
    """
}

process pBinSpreader {

    container "${params.metaspades_image}"

    tag "Sample: ${sample}, Method: ${method}"

    label 'small'

    containerOptions params.apptainer ? "" : Utils.getDockerNetwork() + " -u \$(id -u):\$(id -g) "

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename ->
        Output.getOutput("${sample}", params.runid, "${output}/${methodOutput}", params.modules.binning, filename)
    }

    input:
    tuple val(sample), path(contigMaps, stageAs: 'inputBinContigMapping.tsv'), val(method), path(contigs), path(gfa), path(paths), path(readsPaired), path(readsUnpaired)
    val(parameters)
    val(filter)
    val(output)

    output:
    tuple val("${sample}"), file("mapping/${sample}_bin_contig_mapping.tsv"), val(outputMethodList), optional: true, emit: binContigMapping
    tuple val("${sample}"), path("bins/${sample}_bin.*.fa", arity: '0..*'), val(outputMethodList), emit: bins
    tuple val("${sample}"), file("bins/${sample}_notBinned.fa"), val(outputMethodList), optional: true, emit: notBinned
    tuple file(".command.sh"), file(".command.out"), file(".command.err"), file(".command.log")

    script:
    outputMethodList = method + "BinSpreader"
    methodOutput = method.join("")
    """

    csvtk cut -t -f CONTIG,BIN_ID ${contigMaps} | tail -n +2 > binSpreaderInputMap.tsv

    cat > reads.yaml << 'EOF'
    - orientation: "fr"
      type: "paired-end"
      interlaced reads:
        - "${readsPaired}"
    - type: "single"
      single reads:
        - "${readsUnpaired}"
    EOF

    binspreader ${gfa} binSpreaderInputMap.tsv out -t ${task.cpus} --dataset reads.yaml --paths ${paths} ${parameters}

    csvtk cut -H -t -f 2,1 out/binning.tsv > renamed_contig_binning.tsv          # BIN  CONTIG

    cut -f1 binSpreaderInputMap.tsv | sort -u > input_contigs.txt                # pre-binned CONTIGs
    seqkit fx2tab -nli "${contigs}" | awk -F'\t' '{print \$1"\t"\$2}' > contig_lengths.tsv   # CONTIG  LEN
    
    awk -F'\t' -v MIN=${filter} '
        FNR==1 { f++ }
        f==1 { len[\$1]=\$2; next }                 # contig_lengths.tsv : CONTIG LEN
        f==2 { keep[\$1]=1;  next }                 # input_contigs.txt  : pre-binned CONTIGs
        (\$2 in keep) || (len[\$2]+0 >= MIN)        # renamed_contig_binning.tsv : BIN CONTIG  -> keep on 2 
    ' contig_lengths.tsv input_contigs.txt renamed_contig_binning.tsv > renamed_contig_binning.filtered.tsv
    
    OUTDIR="bins"; mkdir -p "\$OUTDIR"
    
    cut -f1 renamed_contig_binning.filtered.tsv | sort -u | while read -r bin; do
        awk -F'\t' -v b="\$bin" '\$1==b {print \$2}' renamed_contig_binning.filtered.tsv > "\$OUTDIR/\${bin}.ids.txt"   # <-- filtered
        ID=\$(echo \${bin} | rev | cut -d '.' -f 2 | rev)
        seqkit grep -f "\$OUTDIR/\${bin}.ids.txt" ${contigs} \
    	| seqkit replace -p '(.*)' -r "\\\${1} MAG=\${ID}" > "\$OUTDIR/\${bin}"
        rm "\$OUTDIR/\${bin}.ids.txt"
    done
    
    mkdir -p mapping
    BIN_CONTIG_MAPPING=mapping/${sample}_bin_contig_mapping.tsv
    sed '1i BIN_ID\tCONTIG\tBINNER' renamed_contig_binning.filtered.tsv \
      | sed '2,\$s/\$/\tBINSPREADER/' > \${BIN_CONTIG_MAPPING}
    
    cut -f2 renamed_contig_binning.filtered.tsv | sort -u > "\$OUTDIR/binned_ids.txt"   # <-- contigs
    seqkit grep -v -f "\$OUTDIR/binned_ids.txt" ${contigs} \
        | seqkit replace -p '(.*)' -r "\\\${1} MAG=NotBinned" > "\$OUTDIR/${sample}_notBinned.fa"
    rm "\$OUTDIR/binned_ids.txt"
    """
}

process pSelectBestBins {

    container "${params.metaspades_image}"

    tag "Sample: ${sample}, Method: ${method}"

    label 'small'

    containerOptions params.apptainer ? "" : Utils.getDockerNetwork() + " -u \$(id -u):\$(id -g) "

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename ->
        Output.getOutput("${sample}", params.runid, "refinement/evaluate/binSpreaderImproved/${method[0]}", params.modules.binning, filename)
    }

    input:
    val(weight)
    tuple val(sample), val(method), path(checkmFiles, stageAs: 'checkm/checkm*'), path(bins1, stageAs: 'bins1/*'), path(bins2, stageAs: 'bins2/*'), val(isProcessed), path(contigs) 

    output:
    tuple val("${sample}"), path("decisions.tsv"), emit: decisions
    tuple val("${sample}"), path("final_bins/*"), val(outputMethodList), emit: bins
    tuple val("${sample}"), file("${sample}_notBinned.fa"), val(outputMethodList), optional: true, emit: notBinned
    tuple val("${sample}"), file("${sample}_bin_contig_mapping.tsv"), val(outputMethodList), emit: binContigMapping
    tuple file(".command.sh"), file(".command.out"), file(".command.err"), file(".command.log")

    script:
    outputMethodList = method + "BinSpreaderImproved"
    POST = isProcessed.findIndexOf { it == true } 
    PRE = isProcessed.findIndexOf { it == false } 
    CHECKM_POST = checkmFiles[POST]
    CHECKM_PRE = checkmFiles[PRE]
    bins = [bins1, bins2]
    BINS_POST = bins[POST]
    BINS_PRE = bins[PRE]
    WEIGHT = weight
    """
    mkdir final_bins

    TMPDIR=\$(mktemp -d)
    csvtk mutate2 -t -e '\$COMPLETENESS - '"$WEIGHT"' * \$CONTAMINATION' -n score "$CHECKM_PRE" \
    | csvtk cut -t -f BIN_ID,COMPLETENESS,CONTAMINATION,score \
    | csvtk rename -t -f COMPLETENESS,CONTAMINATION,score \
        -n completeness_pre,contamination_pre,score_pre > "\$TMPDIR/pre_scored.tsv"

    csvtk mutate2 -t -e '\$COMPLETENESS - '"$WEIGHT"' * \$CONTAMINATION' -n score "$CHECKM_POST" \
    | csvtk cut -t -f BIN_ID,COMPLETENESS,CONTAMINATION,score \
    | csvtk rename -t -f COMPLETENESS,CONTAMINATION,score \
        -n completeness_post,contamination_post,score_post > "\$TMPDIR/post_scored.tsv"
 
    csvtk join -t -f BIN_ID -O --na NA "\$TMPDIR/pre_scored.tsv" "\$TMPDIR/post_scored.tsv" > "\$TMPDIR/joined.tsv"

    csvtk mutate2 -t \
    -e '\$score_pre == "NA" ? "keep_post" : (\$score_post == "NA" ? "keep_pre" : (\$score_post - \$score_pre > 0 ? "keep_post" : "keep_pre"))' \
    -n decision "\$TMPDIR/joined.tsv" \
    | csvtk mutate2 -t \
        -e '\$score_pre == "NA" ? "NA" : (\$score_post == "NA" ? "NA" : (\$score_post - \$score_pre))' \
        -n delta > decisions.tsv


    csvtk cut -t  -f "BIN_ID,decision" decisions.tsv \
        | while read -r BIN_ID decision; do   

            matched_file=""

            if [ "\${decision}" == "keep_pre" ]; then  
                BINS_TO_COPY="${BINS_PRE}"
            else 
                BINS_TO_COPY="${BINS_POST}"
            fi;  

            # Loop through the string natively using Bash word-splitting.
            for file in \${BINS_TO_COPY}; do
                if [[ "\$file" == *"\${BIN_ID}."* ]]; then
                    cp \$file final_bins
                    break
                fi
            done
        done

    # Create bin to contig mapping
    BIN_CONTIG_MAPPING=${sample}_bin_contig_mapping.tsv
    echo -e "BIN_ID\tCONTIG\tBINNER" > \${BIN_CONTIG_MAPPING}

    for bin in \$(find final_bins -name "*.fa"); do 
	    BIN_NAME="\$(basename \$bin)"
	    seqkit seq --name --only-id \${bin}  \\
		    | sed "s/^/\${BIN_NAME}\t/g;s/\$/\t${method}+BinSpreaderImproved/" >> \${BIN_CONTIG_MAPPING}
    done

    # return not binned fasta files
    BINNED_IDS=binned.tsv
    NOT_BINNED=${sample}_notBinned.fa
    grep -h ">" \$(find final_bins/ -name "*.fa") | tr -d ">" > \${BINNED_IDS}
    if [ -s \${BINNED_IDS} ]; then
        # Get all not binned Ids
        seqkit grep -vf \${BINNED_IDS} ${contigs} \\
            | seqkit replace  -p '(.*)' -r "\\\${1} MAG=NotBinned" > \${NOT_BINNED}
    else
        seqkit replace  -p '(.*)' -r "\\\${1} MAG=NotBinned" ${contigs} > \${NOT_BINNED}
    fi
    """
}

process pEvaluateBestResult {

    container "${params.metaspades_image}"

    tag "Sample: ${sample}"

    label 'small'

    containerOptions params.apptainer ? "" : Utils.getDockerNetwork() + " -u \$(id -u):\$(id -g) "

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename ->
        Output.getOutput("${sample}", params.runid, "refinement/final", params.modules.binning, filename)
    }

    input:
    tuple val(sample), path(checkmFiles, stageAs: 'checkm/checkm*'), val(methods)

    output:
    tuple val("${sample}"), path("scores.tsv"), emit: scores
    tuple val("${sample}"), env(SELECTED_BINNER), emit: binner
    tuple file(".command.sh"), file(".command.out"), file(".command.err"), file(".command.log")

    script:
    formatted_methods = methods.collect { inner_list -> 
        "\"" + inner_list.join('+') + "\"" 
    }.join(' ')
    """
    CHECKM=( ${checkmFiles} )
    METHODS=( ${formatted_methods} )
    WEIGHT=${params.steps.binRefinement.evaluate.additionalParams.weight}
    MAX_CONTAMINATION=${params.steps.binRefinement.evaluate.additionalParams.maxContamination}
    MIN_COMPLETENESS=${params.steps.binRefinement.evaluate.additionalParams.minCompleteness}

    # MIMAG-style quality thresholds 
    HQ_MIN_COMPLETENESS=90
    HQ_MAX_CONTAMINATION=5
    MQ_MIN_COMPLETENESS=50
    MQ_MAX_CONTAMINATION=10

    TOTAL_ITEMS=\${#CHECKM[@]}

    for (( i=0; i<\${TOTAL_ITEMS}; i++ )); do
        CURRENT_CHECKM=\${CHECKM[\$i]}
        CURRENT_METHOD=\${METHODS[\$i]}

        FILTERED_BINS=\$(csvtk filter2 -t -f "\\\$COMPLETENESS > \$MIN_COMPLETENESS && \\\$CONTAMINATION < \$MAX_CONTAMINATION" \${CURRENT_CHECKM})
        FILTERED_SCORE=\$(echo -e "\$FILTERED_BINS" | csvtk mutate2 -t -e "\\\$COMPLETENESS - \${WEIGHT} * \\\$CONTAMINATION" -n score \\
        | csvtk summary -t -f "score:sum,score:count" \\
        | tail -n 1)

        # Handle empty results if no bins pass the quality threshold
        if [[ "\$FILTERED_SCORE" =~ "score:count" || -z "\$FILTERED_SCORE" ]]; then
            FILTERED_SCORE="0\t0"
        fi

        FILTERED_STATS=\$(echo -e "\$FILTERED_BINS" | csvtk summary -t -f "COMPLETENESS:mean,CONTAMINATION:mean,COMPLETENESS:stdev,CONTAMINATION:stdev" \\
        | tail -n 1)

        HQ_COUNT=\$(csvtk filter2 -t -f "\\\$COMPLETENESS > \$MIN_COMPLETENESS && \\\$CONTAMINATION < \$MAX_CONTAMINATION" \${CURRENT_CHECKM} \\
        | csvtk filter2 -t -f "\\\$COMPLETENESS >= 90 && \\\$CONTAMINATION <= 5" | csvtk nrow -t)

        MQ_COUNT=\$(csvtk filter2 -t -f "\\\$COMPLETENESS > \$MIN_COMPLETENESS && \\\$CONTAMINATION < \$MAX_CONTAMINATION" \${CURRENT_CHECKM} \\
        | csvtk filter2 -t -f "\\\$COMPLETENESS >= 50 && \\\$COMPLETENESS < 90 && \\\$CONTAMINATION <= 10" | csvtk nrow -t)

        HQ_COUNT_UNFILTERED=\$(cat \${CURRENT_CHECKM} | csvtk filter2 -t -f "\\\$COMPLETENESS >= 90 && \\\$CONTAMINATION <= 5" | csvtk nrow -t)

        MQ_COUNT_UNFILTERED=\$(cat \${CURRENT_CHECKM} | csvtk filter2 -t -f "\\\$COMPLETENESS >= 50 && \\\$COMPLETENESS < 90 && \\\$CONTAMINATION <= 10" | csvtk nrow -t)

        UNFILTERED_STATS=\$(csvtk summary -t -f "COMPLETENESS:count,COMPLETENESS:mean,CONTAMINATION:mean,COMPLETENESS:stdev,CONTAMINATION:stdev" \${CURRENT_CHECKM} \\
        | tail -n 1)

        if [[ "\$UNFILTERED_STATS" =~ "COMPLETENESS:count" || -z "\$UNFILTERED_STATS" ]]; then
            UNFILTERED_STATS="0\t0\t0\t0\t0"
        fi

        # Combine all metrics into a temporary file
        echo -e "\${CURRENT_METHOD}\t\${FILTERED_SCORE}\t\${FILTERED_STATS}\t\${HQ_COUNT}\t\${MQ_COUNT}\t\${UNFILTERED_STATS}\t\${HQ_COUNT_UNFILTERED}\t\${MQ_COUNT_UNFILTERED}" >> scores_tmp.tsv
    done

    HEADER="METHOD\tSCORE_ON_FILTERED\tNUMBER_OF_BINS_FILTERED\t"
    HEADER_FILTERED="AVG_COMPLETENESS_FILTERED\tAVG_CONTAMINATION_FILTERED\tSTDDEV_COMPLETENESS_FILTERED\tSTDDEV_CONTAMINATION_FILTERED\tHIGH_QUALITY_BINS_FILTERED\tMEDIUM_QUALITY_BINS_FILTERED\t"
    HEADER_UNFILTERED="NUMBER_OF_BINS_UNFILTERED\tAVG_COMPLETENESS_UNFILTERED\tAVG_CONTAMINATION_UNFILTERED\tSTDDEV_COMPLETENESS_UNFILTERED\tSTDDEV_CONTAMINATION_UNFILTERED\tHIGH_QUALITY_BINS_UNFILTERED\tMEDIUM_QUALITY_BINS_UNFILTERED"

    echo -e "\$HEADER\$HEADER_FILTERED\$HEADER_UNFILTERED" > scores.tsv
    sort -t\$'\t' -gk 2,2 scores_tmp.tsv >> scores.tsv

    SELECTED_BINNER=\$(cat scores.tsv | cut -f 1 | tail -n 1)
    """
}


process pExportBestResult {

    container "${params.ubuntu_image}"

    tag "Sample: ${sample}, Method: ${method}"

    label 'small'

    containerOptions params.apptainer ? "" : Utils.getDockerNetwork()

    publishDir params.output, mode: "${params.publishDirMode}", saveAs: { filename ->
        Output.getOutput("${sample}", params.runid, "refinement/final", params.modules.binning, filename)
    }

    input:
    tuple val(sample), val(method), path(bins, stageAs: 'bins/*'), path(notBinned), path(binToContigMapping) 

    output:
    tuple path("bins/*", includeInputs: true), path("method.txt"), path("${notBinned}", includeInputs: true), path("${binToContigMapping}", includeInputs: true)

    script:
    """
    echo ${method}  > method.txt
    """
}


workflow _wMAGScoT {
    take:
    contigs
    binContigMapping
    multiSampleLabels

    main:
        SAMPLE_IDX = 0
        CONTIG_MAPPING_IDX = 1
        pProdigal(contigs)
        pHmmSearch(pProdigal.out.prodigal_faa)

        binContigMapping 
            | combine(multiSampleLabels, by: SAMPLE_IDX) 
            | map { sample, binContigMapping, method, group, isMultiSample, groupSize -> [sample, binContigMapping, method, getNumberOfBinningToolsForRefinement(isMultiSample)] } 
            | map { sample, binContigMapping, method, numberOfBinningTools -> tuple( groupKey(sample, numberOfBinningTools), binContigMapping) } 
            | groupTuple(by: SAMPLE_IDX)
            | join(pHmmSearch.out.allhits, by: SAMPLE_IDX)
            | join(contigs, by: SAMPLE_IDX)
            | set { magscot_input }

        pMAGScoT(magscot_input)
        pMAGScoT.out.bins | set { bins }
        pMAGScoT.out.notBinned | set { notBinned }
        pMAGScoT.out.binContigMapping | set { binContigMapping }
    emit:
    bins = bins
    notBinned = notBinned
    binContigMapping = binContigMapping
}

workflow _wImproveWithBinSpreader {
    take:
        weight
        binsPre
        binsPost
        contigs
        checkmInput
    main:
        SAMPLE_IDX = 0
        METHOD_IDX = 1
        METHOD_WITHOUT_BINSPREADER_IDX = 0
        checkmInput | pCheckM2Eval

        pCheckM2Eval.out.checkm | set { evaluationInput }

        evaluationInput | branch {
            sample, checkm, method ->
                pre: method.size()<2
                post: method.size()==2
        } | set { evaluationInputStage }

        evaluationInputStage.pre 
            | map { sample, checkm, method -> [sample, checkm, method[METHOD_WITHOUT_BINSPREADER_IDX]]}
            | combine(binsPre | map { sample, inputBins, method -> [sample, inputBins, method[METHOD_WITHOUT_BINSPREADER_IDX]]}, by: [SAMPLE_IDX,2]) 
            | map {result -> return result + false} 
            | set { evaluationInputStagePre }

        evaluationInputStage.post 
            | map { sample, checkm, method -> [sample, checkm, method[METHOD_WITHOUT_BINSPREADER_IDX]]}
            | combine(binsPost | map { sample, bins, method -> [sample, bins, method[METHOD_WITHOUT_BINSPREADER_IDX]]}, by: [SAMPLE_IDX,2]) 
            | map {result -> return result + true}
            | set { evaluationInputStagePos }

        evaluationInputStagePre | mix(evaluationInputStagePos)
            | groupTuple(by: [SAMPLE_IDX, METHOD_IDX], size: 2)
            | combine(contigs, by: SAMPLE_IDX)
            | map { id, label, tsvs, fastas, bools, contigs ->
                def zip = [tsvs, fastas, bools].transpose().sort { it[0] }
                return [id, label, zip.collect{it[0]}, zip.collect{it[1]}, zip.collect{it[2]}, contigs]
            }
            | map { sample, method, checkm, allBins, isProcessed, contigs -> [sample, [method], checkm, allBins[0], allBins[1], isProcessed, contigs] } 
	    | set { pSelectBestBinsInput  }
            
        pSelectBestBins(weight, pSelectBestBinsInput)

        pSelectBestBins.out.bins | set { bins } 
        pSelectBestBins.out.notBinned | set { notBinned }
        pSelectBestBins.out.binContigMapping | set { binContigMapping }
    emit:
        bins = bins
        notBinned = notBinned
        binContigMapping = binContigMapping
}


workflow _wBinSpreaderAfterPerSample {
    take:
        contigs
        inputBins
        binContigMapping
        gfa
        paths
        reads
        binSpreaderParameters
        binSpreaderFilter
    main:
        SAMPLE_IDX = 0
        METHOD_WITHOUT_BINSPREADER_IDX = 0
        binContigMapping
         | combine(contigs, by: SAMPLE_IDX)
         | combine(gfa, by: SAMPLE_IDX)
         | combine(paths, by: SAMPLE_IDX)
         | combine(reads, by: SAMPLE_IDX)
         | set { binSpreaderInput }

        pBinSpreader(binSpreaderInput, binSpreaderParameters, binSpreaderFilter, channel.value("refinement/binSpreaderAfterPerSample")) 

        pBinSpreader.out.bins | set { bins } 
        pBinSpreader.out.notBinned | set { notBinned }
        pBinSpreader.out.binContigMapping | set { binContigMapping }

        if (params.steps.containsKey("binRefinement") 
            && params.steps.binRefinement.containsKey("preBinSpreader")
            && params.steps.binRefinement.preBinSpreader.additionalParams.improve){

            _wImproveWithBinSpreader(channel.value(params.steps.binRefinement.preBinSpreader.additionalParams.weight), inputBins, bins, contigs, inputBins 
                | mix(bins) 
                | map { sample, bins, method -> [sample, bins, method, Output.getOutput(sample, params.runid, "refinement/preBinSpreader/checkm2", params.modules.binning, "")]}) 
            _wImproveWithBinSpreader.out.bins | set { bins } 
            _wImproveWithBinSpreader.out.notBinned | set { notBinned }
            _wImproveWithBinSpreader.out.binContigMapping | set { binContigMapping }
        }
    emit:
        bins = bins
        notBinned = notBinned
        binContigMapping = binContigMapping
}


workflow _wBinSpreaderAfterRefinement {
    take:
        contigs
        inputBins
        binContigMapping
        gfa
        paths
        reads
        binSpreaderParameters
        binSpreaderFilter
    main:
        SAMPLE_IDX = 0
        binContigMapping
         | combine(contigs, by: SAMPLE_IDX)
         | combine(gfa, by: SAMPLE_IDX)
         | combine(paths, by: SAMPLE_IDX)
         | combine(reads, by: SAMPLE_IDX)
         | set { binSpreaderInput }

        pBinSpreader(binSpreaderInput, binSpreaderParameters, binSpreaderFilter, channel.value("refinement/binSpreaderAfterRefinement"))

        pBinSpreader.out.bins | set { bins }
        pBinSpreader.out.notBinned | set { notBinned }
        pBinSpreader.out.binContigMapping | set { binContigMapping }

        if (params.steps.containsKey("binRefinement") 
            && params.steps.binRefinement.containsKey("postBinSpreader")
            && params.steps.binRefinement.postBinSpreader.additionalParams.improve){

            _wImproveWithBinSpreader(channel.value(params.steps.binRefinement.postBinSpreader.additionalParams.weight), inputBins, bins, contigs, inputBins 
                | mix(bins) 
                | map { sample, bins, method -> [sample, bins, method, Output.getOutput(sample, params.runid, "refinement/postBinSpreader/checkm2", params.modules.binning, "")]})
            _wImproveWithBinSpreader.out.bins | set { bins } 
            _wImproveWithBinSpreader.out.notBinned | set { notBinned }
            _wImproveWithBinSpreader.out.binContigMapping | set { binContigMapping }
        }

    emit:
        bins = bins
        notBinned = notBinned
        binContigMapping = binContigMapping
}

workflow wRefinementList {

    take:
    contigs
    binContigMapping
    bins
    multiSampleLabels
    notBinnedContigs
    gfa
    paths
    reads

    main:
    _wRefinement(contigs, binContigMapping, bins, multiSampleLabels, notBinnedContigs, gfa, paths, reads)

    emit:
    bins = _wRefinement.out.bins
    notBinned = _wRefinement.out.notBinned
    binContigMapping = _wRefinement.out.binContigMapping
}

def getNumberOfBinningTools(isMultiSample){
    def excludes = ['bwa2', 'bowtie', 'contigsCoverage', 'genomeCoverage', 'mode', 'preBinSpreader', 'postBinSpreader', 'evaluate']
    def binningTools = params.steps.binning.findAll { key, val -> !(key in excludes) }?.size()
    def binRefiner = params.steps.binRefinement.findAll { key, val -> !(key in excludes) }?.size()
    def multiSampleBinningTools = 0
    def preBinSpreader = 1
    def postBinSpreader = 1

    if(isMultiSample && params.steps.containsKey("multiBinning")){
       multiSampleBinningTools = params.steps.multiBinning.findAll { key, val -> !(key in excludes) }?.size()
    }

    if(params.steps.binRefinement.containsKey("preBinSpreader")){
        preBinSpreader = 2
    }

    if(params.steps.binRefinement.containsKey("postBinSpreader")){
        postBinSpreader = 2
    }
 
    return (binningTools + multiSampleBinningTools) * preBinSpreader + binRefiner * postBinSpreader
}


def getNumberOfBinningToolsForRefinement(isMultiSample){
    def excludes = ['bwa2', 'bowtie', 'contigsCoverage', 'genomeCoverage']
    def binningTools = params.steps.binning.findAll { key, val -> !(key in excludes) }?.size()
    def multiSampleBinningTools = 0

    if(isMultiSample && params.steps.containsKey("multiBinning")){
       multiSampleBinningTools = params.steps.multiBinning.findAll { key, val -> !(key in excludes) }?.size()
    }

    return binningTools + multiSampleBinningTools
}

/*
*
* This workflow takes an input_reads channel as input with the following format [SAMPLE, READS PAIRED, READS UNPAIRED]
* and a contigs channel with the format [SAMPLE, CONTIGS]
*
*/
workflow _wRefinement {
    take:
    contigs
    binContigMapping
    inputBins
    multiSampleLabels
    inputNotBinned
    gfa
    paths
    reads

    main:
    SAMPLE_IDX = 0
    METHOD_IDX=1

    bins = channel.empty()
    notBinned = channel.empty()
    allNotBinned = channel.empty()
    allBinContigMapping = channel.empty()
    binsToEvaluate = channel.empty()

    allBinContigMapping | mix(binContigMapping) | set {allBinContigMapping} 
    binsToEvaluate | mix(inputBins) | set {binsToEvaluate} 
    
    allNotBinned | mix(inputNotBinned) | set {allNotBinned}

    if (params.steps.containsKey("binRefinement") && params.steps.binRefinement.containsKey("preBinSpreader")) {
        _wBinSpreaderAfterPerSample(contigs, inputBins, binContigMapping, gfa, paths, reads, channel.value(params.steps.binRefinement.preBinSpreader.additionalParams.binSpreader),
		channel.value(params.steps.binRefinement.preBinSpreader.additionalParams.filter))
        _wBinSpreaderAfterPerSample.out.bins | set { bins }
        _wBinSpreaderAfterPerSample.out.notBinned | set { notBinned }
        _wBinSpreaderAfterPerSample.out.binContigMapping | set { binContigMapping }

        binsToEvaluate | mix(bins) | set {binsToEvaluate} 
        allNotBinned | mix(notBinned) | set {allNotBinned}
        allBinContigMapping | mix(binContigMapping) | set {allBinContigMapping} 
    }

    // Only use MAGScoT bins if the user has selected the refinement step
    if (params.steps.containsKey("binRefinement") && params.steps.binRefinement.containsKey("magscot")) {
        _wMAGScoT(contigs, binContigMapping, multiSampleLabels)
        _wMAGScoT.out.bins | set { bins }
        _wMAGScoT.out.notBinned | set { notBinned }
        _wMAGScoT.out.binContigMapping | set { binContigMapping }

        binsToEvaluate | mix(bins) | set {binsToEvaluate} 
        allNotBinned | mix(notBinned) | set {allNotBinned}
        allBinContigMapping | mix(binContigMapping) | set {allBinContigMapping} 
    } else if (params.steps.containsKey("binRefinement") && params.steps.binRefinement.containsKey("binette")){
        SAMPLE_IDX = 0
        CONTIG_MAPPING_IDX = 1
        binContigMapping 
            | combine(multiSampleLabels, by: SAMPLE_IDX) 
            | map { sample, binContigMapping, method, group, isMultiSample, groupSize -> [sample, binContigMapping, method, getNumberOfBinningToolsForRefinement(isMultiSample)] } 
            | map { sample, binContigMapping, method, numberOfBinningTools -> tuple( groupKey(sample, numberOfBinningTools), binContigMapping, method) } 
            | groupTuple(by: SAMPLE_IDX)
            | join(contigs, by: SAMPLE_IDX)
            | pBinette

        pBinette.out.bins | set { bins }
        pBinette.out.notBinned | set { notBinned }
        pBinette.out.binContigMapping | set { binContigMapping }

        binsToEvaluate | mix(bins) | set {binsToEvaluate} 
        allNotBinned | mix(notBinned) | set {allNotBinned}
        allBinContigMapping | mix(binContigMapping) | set {allBinContigMapping} 
    }

    if (params.steps.containsKey("binRefinement") && params.steps.binRefinement.containsKey("postBinSpreader")) {
        _wBinSpreaderAfterRefinement(contigs, bins, binContigMapping, gfa, paths, reads, 
		channel.value(params.steps.binRefinement.postBinSpreader.additionalParams.binSpreader),
		channel.value(params.steps.binRefinement.postBinSpreader.additionalParams.filter))
        _wBinSpreaderAfterRefinement.out.bins | set { bins }
        _wBinSpreaderAfterRefinement.out.notBinned | set { notBinned }
        _wBinSpreaderAfterRefinement.out.binContigMapping | set { binContigMapping }

        binsToEvaluate | mix(bins) | set {binsToEvaluate} 
        allNotBinned | mix(notBinned) | set {allNotBinned}
        allBinContigMapping | mix(binContigMapping) | set {allBinContigMapping} 
    }

    if (params.steps.containsKey("binRefinement") && params.steps.binRefinement.mode.compare) {
        binsToEvaluate 
            | map { sample, bins, method -> [sample, bins, method, Output.getOutput(sample, params.runid, "refinement/evaluate/checkm2/", params.modules.binning, "")]} 
            | pCheckM2Eval

        pCheckM2Eval.out.checkm 
            | combine(multiSampleLabels, by: SAMPLE_IDX) 
            | map { sample, checkm, method, group, isMultiSample, groupSize -> [sample, checkm, method, getNumberOfBinningTools(isMultiSample)] } 
            | map { sample, checkm, method, numberOfBinningTools -> tuple( groupKey(sample, numberOfBinningTools), checkm, method) } 
            | groupTuple(by: SAMPLE_IDX) 
            | pEvaluateBestResult

        pEvaluateBestResult.out.binner | set { bestBinner } 

        bestBinner | combine(binsToEvaluate 
            | map { sample, bins, tools -> [sample, tools.join('+'), bins]}, by: [SAMPLE_IDX, METHOD_IDX])
            | set {bins}

        bestBinner | combine(allNotBinned 
            | map { sample, notBinned, tools -> [sample, tools.join('+'), notBinned]}, by: [SAMPLE_IDX, METHOD_IDX])
            | set {notBinned}

        bestBinner | combine(allBinContigMapping 
            | map { sample, binContigMapping, tools -> [sample, tools.join('+'), binContigMapping]}, by: [SAMPLE_IDX, METHOD_IDX])
            | set {binContigMapping}
    } else {
        bins | map { sample, bins, tools -> [sample, tools.join('+'), bins]}
             | set {bins}

        binContigMapping | map { sample, binContigMapping, tools -> [sample, tools.join('+'), binContigMapping] }
            | set {binContigMapping}

        notBinned | map { sample, notBinned, tools -> [sample, tools.join('+'), notBinned]}
            | set {notBinned}
    }

    bins | combine(notBinned, by: [SAMPLE_IDX, METHOD_IDX]) 
         | combine(binContigMapping, by: [SAMPLE_IDX, METHOD_IDX])
         | pExportBestResult

    emit:
    bins = bins
    notBinned = notBinned
    binContigMapping = binContigMapping
}
