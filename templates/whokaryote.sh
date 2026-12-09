gunzip -c !{gff} > unzipped.gff

# Whokaryote cannot read gzipped fasta files.
CONTIGS="!{fasta}"
if [[ "${CONTIGS}" == *.gz ]]; then
  gunzip -c ${CONTIGS} > contigs.fasta
  CONTIGS=contigs.fasta
fi

EUKARYOTE_HEADER="!{binID}_eukaryote_contig_headers.tsv"
PROKARYOTE_HEADER="!{binID}_prokaryote_contig_headers.tsv"
ALL_HEADER="!{binID}_all_contig_headers.tsv"
HEADER_COLUMNS="SAMPLE\tBIN_ID\tCONTIG"

IS_EUKARYOTE=false

# Whokaryote returns exit code 1 if no contig satisfies the required minimum contig length.
# Any other error must not be hidden.
set +e
whokaryote.py --contigs ${CONTIGS} --threads !{task.cpus} --gff unzipped.gff --outdir output !{params.steps.annotation.whokaryote.additionalParams}
WHOKARYOTE_EXIT_CODE=$?
set -e

if [[ ${WHOKARYOTE_EXIT_CODE} -ne 0 ]]; then
  NUMBER_OF_LONG_CONTIGS=$(cat output/contigs*.fasta 2>/dev/null | grep -c "^>" || true)
  if [[ ${WHOKARYOTE_EXIT_CODE} -eq 1 && ${NUMBER_OF_LONG_CONTIGS} -eq 0 ]]; then
    echo "Could not find contigs longer then required min length"
    # No contig could be classified, so there is no eukaryotic contig.
    printf "${HEADER_COLUMNS}\n" > ${ALL_HEADER}
  else
    echo "Whokaryote failed with exit code ${WHOKARYOTE_EXIT_CODE}" >&2
    exit ${WHOKARYOTE_EXIT_CODE}
  fi
else

  # Add sample and bin id column
  addColumns() {
    local input_file="$1"
    local output_file="$2"

    if [ -s "$input_file" ]; then
      sed -e "1s/^/SAMPLE\tBIN_ID\t/" \
          -e "2,$ s/^/!{sample}\t!{binID}\t/" $input_file > $output_file
    fi
  }

  # Add missing column header
  for CONTIG_HEADERS in output/eukaryote_contig_headers.txt output/prokaryote_contig_headers.txt; do
    if [ -f "${CONTIG_HEADERS}" ]; then
      sed -i '1i CONTIG' ${CONTIG_HEADERS}
    fi
  done

  # Output tsv instead of csv
  sed -i 's/,/\t/g' output/featuretable.csv

  addColumns output/featuretable.csv !{binID}_featuretable.tsv
  addColumns output/featuretable_predictions_T.tsv !{binID}_featuretable_predictions_T.tsv
  addColumns output/eukaryote_contig_headers.txt ${EUKARYOTE_HEADER}
  addColumns output/prokaryote_contig_headers.txt ${PROKARYOTE_HEADER}

  # Header files only exist if at least one contig is classified as prokaryotic or eukaryotic.
  printf "${HEADER_COLUMNS}\n" > ${ALL_HEADER}
  for HEADER_FILE in ${PROKARYOTE_HEADER} ${EUKARYOTE_HEADER}; do
    if [ -s "${HEADER_FILE}" ]; then
      tail -n +2 ${HEADER_FILE} >> ${ALL_HEADER}
    fi
  done

  # In case Tiara is used
  if [ -f output/tiara_pred.txt ]; then
    addColumns output/tiara_pred.txt !{binID}_tiara_pred.tsv
  fi

  if [ -s "${EUKARYOTE_HEADER}" ]; then
    IS_EUKARYOTE=true
  fi
fi
