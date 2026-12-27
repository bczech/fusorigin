#!/usr/bin/env bash
#SBATCH --job-name=ctat_prep
#SBATCH --partition=bem2-cpu-short
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err
set -eu
cd "$SLURM_SUBMIT_DIR"
source "$PROJ/software/miniforge3/etc/profile.d/conda.sh"
conda activate "$PROJ/envs/ctatlr"
GL=$PROJ/refs/ctat/GRCh38_gencode_v22_CTAT_lib_Mar012021.plug-n-play/ctat_genome_lib_build_dir
CT=$PROJ/software/ctat-lr-fusion/CTAT-LR-fusion-v1.7.1/ctat-LR-fusion
samtools fastq -F 0x900 work/lines/H2009/rna.pb.bam 2>/dev/null | awk "NR <= 8000" > "$TMPDIR/t.fq" || true
"$CT" -T "$TMPDIR/t.fq" --genome_lib_dir "$GL" --prep_reference --prep_reference_only --CPU 8 -o "$TMPDIR/prep"
ls -la "$GL" | grep -i -E "mm2|mmi|splice" 
echo prep done
