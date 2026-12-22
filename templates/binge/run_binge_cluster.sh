####

# Specify the conda environment to activate, or leave empty to use the login environment;
# it must provide python with BINge's dependencies
CONDAENV=@@condaEnv@@

# Specify the program locations; leave GMAPDIR empty to find gmap on the PATH
BINGEDIR=@@bingeDir@@
GMAPDIR=@@gmapDir@@
MMSEQSDIR=@@mmseqsDir@@

# Specify the genomes to cluster against, as 'annotation.gff3,genome.fasta' or 'genome.fasta'
GENOMES=( @@genomes@@ )

# Specify the sequences to cluster, without using them as a reference: annotated genomes as
# 'annotation.gff3,genome.fasta', and transcripts as 'transcripts.fasta' or
# 'mrna.fasta,cds.fasta,protein.fasta'
ANNOTATED=( @@annotated@@ )
TRANSCRIPTS=( @@transcripts@@ )

# Specify the BINge working directory
OUTDIR=@@outputDir@@

# Specify whether annotations are microbial (i.e., without mRNA features), and the NCBI
# translation table number
MICROBIAL=@@microbial@@
TRANSLATION=@@translationTable@@

# Specify how to cluster sequences which do not align to a genome, and the proportion of
# votes needed to cluster sequences which do
CLUSTERER=@@clusterer@@ # mmseqs-cascade or mmseqs-linclust
IDENTITY=@@identity@@
VOTETHRESHOLD=@@voteThreshold@@

# Specify computational parameters
CPUS=@@cpus@@

####

if [[ -n ${CONDAENV} ]]; then
    conda activate ${CONDAENV}
fi
set -eo pipefail

# STEP 1: Record the inputs; BINge resumes a previous initialisation of OUTDIR, for which
# they must be identical
INPUTSFILE=${OUTDIR}/psst_inputs.txt
INPUTLINES=$(
    printf -- '-i %s\n' "${GENOMES[@]}"
    for i in "${ANNOTATED[@]}"; do echo "--ig ${i}"; done
    for i in "${TRANSCRIPTS[@]}"; do echo "--ix ${i}"; done
    echo "--microbial ${MICROBIAL}"
    echo "--translation ${TRANSLATION}"
)
if [[ -f ${INPUTSFILE} ]]; then
    if [[ $(cat "${INPUTSFILE}") != "${INPUTLINES}" ]]; then
        echo "${INPUTSFILE} differs from the inputs of this job; use another directory, or remove ${OUTDIR} to start again"
        exit 1
    fi
else
    mkdir -p "${OUTDIR}"
    echo "${INPUTLINES}" > "${INPUTSFILE}"
fi

# STEP 2: Initialise the directory, which extracts sequences and aligns them to each genome
GMAPARGS=()
[[ -n ${GMAPDIR} ]] && GMAPARGS+=( --gmapDir "${GMAPDIR}" )
INITARGS=( -i "${GENOMES[@]}" )
(( ${#ANNOTATED[@]} > 0 )) && INITARGS+=( --ig "${ANNOTATED[@]}" )
(( ${#TRANSCRIPTS[@]} > 0 )) && INITARGS+=( --ix "${TRANSCRIPTS[@]}" )
[[ ${MICROBIAL} == "true" ]] && INITARGS+=( --microbial )
python "${BINGEDIR}/BINge.py" initialise -d "${OUTDIR}" "${INITARGS[@]}" \
    --translation ${TRANSLATION} --threads ${CPUS} "${GMAPARGS[@]}"

# STEP 3: Cluster sequences; results are in ${OUTDIR}/analysis/most_recent, and each
# combination of IDENTITY and VOTETHRESHOLD has its own directory
python "${BINGEDIR}/BINge.py" cluster -d "${OUTDIR}" --threads ${CPUS} "${GMAPARGS[@]}" \
    --mmseqsDir "${MMSEQSDIR}" --clusterer ${CLUSTERER} \
    --identity ${IDENTITY} --clusterVoteThreshold ${VOTETHRESHOLD} --debug
