#!/usr/bin/env bash
#SBATCH --job-name=ctat_setup
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
# ctat-LR-fusion from source + CTAT genome lib (GRCh38 gencode v22) without the STAR index.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
ENV=$PROJ/envs/ctatlr
SW=$PROJ/software/ctat-lr-fusion
LIB=$PROJ/refs/ctat
mkdir -p "$SW" "$LIB"
if [[ ! -d $ENV ]]; then
  conda create -y -q -p "$ENV" -c conda-forge -c bioconda python=3.11 numpy pandas pysam requests pip \
    perl perl-perlio-gzip perl-set-intervaltree perl-db-file perl-uri perl-carp-assert perl-json-xs \
    bowtie2 seqtk minimap2 k8 samtools htslib make gcc gxx zlib
  conda run -p "$ENV" pip install -q igv-reports==1.11.0
fi
conda activate "$ENV"
if [[ ! -x $SW/CTAT-LR-fusion-v1.7.1/ctat-LR-fusion ]]; then
  curl -sL https://github.com/TrinityCTAT/CTAT-LR-fusion/releases/download/ctat-LR-fusion-v1.7.1/CTAT-LR-fusion-v1.7.1.FULL.tar.gz | tar -xz -C "$SW"
fi
# Set::IntervalTree comes from conda (the bundled plugin does not compile against conda perl)
(cd "$SW/CTAT-LR-fusion-v1.7.1" && make ctat-minimap2_only)
ls "$SW/CTAT-LR-fusion-v1.7.1/ctat-minimap2/" | head
if [[ ! -s $LIB/GRCh38_gencode_v22_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir/ref_genome.fa ]]; then
  curl -sL https://data.broadinstitute.org/Trinity/CTAT_RESOURCE_LIB/GRCh38_gencode_v22_CTAT_lib_Mar012021.plug-n-play.tar.gz \
    | tar -xz -C "$LIB" --exclude='*ref_genome.fa.star.idx*'
fi
GL=$LIB/GRCh38_gencode_v22_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir
du -sh "$GL"
samtools view -F 0x900 work/lines/H2009/rna.pb.bam | head -2000 | awk '{print "@"$1"\n"$10"\n+\n"$11}' > "$TMPDIR/t.fq"
"$SW/CTAT-LR-fusion-v1.7.1/ctat-LR-fusion" -T "$TMPDIR/t.fq" --genome_lib_dir "$GL" --prep_reference --prep_reference_only --CPU 8 -o "$TMPDIR/prep"
ls "$GL" | head -50
echo setup done
