#!/usr/bin/env bash
set -euo pipefail
source $PROJ/software/miniforge3/etc/profile.d/conda.sh
conda create -y -q -p $PROJ/envs/svcall -c conda-forge -c bioconda sniffles severus samtools
conda activate $PROJ/envs/svcall
sniffles --version; severus --version || true
ls $CONDA_PREFIX/share | grep -i severus || true
find $CONDA_PREFIX -name "*trf.bed*" | head
