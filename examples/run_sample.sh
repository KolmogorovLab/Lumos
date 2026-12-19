#!/bin/bash
#Launch Lumos for one tumour-only ONT sample.
#Usage: ./run_sample.sh HeLa [extra nextflow args...]
set -euo pipefail

SAMPLE=${1:?usage: run_sample.sh <sample> [extra nextflow args]}
shift || true

LUMOS="${HOME}/projects/Lumos"
BASE="/data/KolmogorovLab/HPV_Dean_Collab"

READS_T="${BASE}/nano_basecalled/${SAMPLE}/${SAMPLE}.bam"
WORKDIR="${BASE}/nano_nf_runs/lumos_runs_v2/${SAMPLE}"

REF="${BASE}/refs/grch38_giab_allhpv.fna"
VNTR="${HOME}/projects/Severus/vntrs/human_GRCh38_no_alt_analysis_set.trf.bed"
PON="${HOME}/projects/Severus/pon/PoN_1000G_hg38_extended.tsv.gz"
CPG="${LUMOS}/annot/hg38_cpg_cleaned.bed"

module load nextflow/25.10.0

mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

#--platform is now required; it selects the minimap2 preset, the Clair3 and
#DeepSomatic models and the modkit mod codes. There is no default, because a
#wrong value yields wrong results rather than an error.
#
#Gone since the last panel run: --mode (now --skip, inverted), --cosmic (the
#gene list ships in the Wakhan image) and --clair3_model (bundled in Clair3
#v2.0.6). -profile slurm was never needed; the executor is set unconditionally.
nextflow run "${LUMOS}/tumorOnlyONT.nf" \
    --platform ont \
    --genome_name "${SAMPLE}" \
    --reads_tumor "${READS_T}" \
    --reference "${REF}" \
    --vntr "${VNTR}" \
    --sv_pon "${PON}" \
    --cpgs "${CPG}" \
    "$@"
