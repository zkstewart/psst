####

# Specify the SRA Toolkit location (the directory containing bin/prefetch)
SRATOOLSDIR=@@sratoolsDir@@

# Specify the SRA run accessions to download, one per subjob
ACCESSIONS=( @@accessions@@ )

# Specify the output directory; paired runs are written as <accession>_1.fq.gz and
# <accession>_2.fq.gz, and single-end runs as <accession>.fq.gz
OUTDIR=@@outputDir@@

# Specify computational parameters
CPUS=@@cpus@@

####

set -eo pipefail
shopt -s nullglob

# STEP 1: Find the accession for this array index (one accession per subjob)
INDEX=$(( ${PBS_ARRAY_INDEX:-1} - 1 )) # PBS_ARRAY_INDEX is unset if there is only one accession
if (( INDEX >= ${#ACCESSIONS[@]} )); then
    echo "Array index ${PBS_ARRAY_INDEX} exceeds the ${#ACCESSIONS[@]} accessions given"
    exit 1
fi
ACC=${ACCESSIONS[${INDEX}]}

# STEP 2: Skip accessions which have already been downloaded; the first (or only) read
# file is moved into place last, so its presence means the download finished
if [[ -f ${OUTDIR}/${ACC}_1.fq.gz || -f ${OUTDIR}/${ACC}.fq.gz ]]; then
    echo "${ACC} has already been downloaded to ${OUTDIR}; skipping"
    exit 0
fi
INCOMPLETE=${OUTDIR}/${ACC}.incomplete
rm -rf "${INCOMPLETE}" # left by a failed run
mkdir -p "${INCOMPLETE}"

# STEP 3: Download the run, without prefetch's default 20 GB size limit
"${SRATOOLSDIR}/bin/prefetch" --max-size u --output-directory "${INCOMPLETE}" "${ACC}"

# STEP 4: Extract its reads, one file per read of each spot (i.e., _1 and _2 for paired
# runs, and a single file for single-end runs), then remove the downloaded run
"${SRATOOLSDIR}/bin/fasterq-dump" --split-files --threads ${CPUS} \
    --temp "${INCOMPLETE}/tmp" --outdir "${INCOMPLETE}" "${INCOMPLETE}/${ACC}"
rm -rf "${INCOMPLETE}/${ACC}" "${INCOMPLETE}/tmp"
FASTQS=( "${INCOMPLETE}/${ACC}"*.fastq )
if (( ${#FASTQS[@]} == 0 )); then
    echo "fasterq-dump wrote no reads for ${ACC}"
    exit 1
fi

# STEP 5: Compress the reads, with pigz if available, otherwise with one gzip per file
# running in parallel
if command -v pigz > /dev/null; then
    pigz -p ${CPUS} "${FASTQS[@]}"
else
    PIDS=()
    for FASTQ in "${FASTQS[@]}"; do
        gzip "${FASTQ}" &
        PIDS+=( $! )
    done
    for PID in "${PIDS[@]}"; do
        wait ${PID} # fails the job if that gzip failed
    done
fi

# STEP 6: Give the reads their final names (.fastq.gz to .fq.gz), moving the first (or
# only) read file last
for (( i = ${#FASTQS[@]} - 1; i >= 0; i-- )); do
    FASTQ=${FASTQS[${i}]}
    FINAL=$(basename "${FASTQ}" .fastq).fq.gz
    mv "${FASTQ}.gz" "${OUTDIR}/${FINAL}"
done
rmdir "${INCOMPLETE}"
