# Analysis scripts

Scripts behind the results and figures of the fusorigin manuscript. They are kept as they were run and are not part of the package.

The SLURM scripts ran on the WCSS cluster from one project directory with `refs/` (GENCODE GRCh38 primary assembly and v50 annotation; HGSVC3 SVs and UCSC genomicSuperDups in `refs/popsv/`) and conda environments under `$PROJ/envs`. The pipeline scripts were in `scripts/` and the simulation scripts in `sim/`, so paths inside them use those names.

- `pipeline/`: RNA alignment and fusion calls (pbfusion, CTAT-LR-fusion), DNA download and extraction around the calls, phasing, fusorigin on all lines (`48_fusorigin_all.sbatch`), Sniffles2 and Severus (`42_baseline.sbatch`) and the Minda ensemble sets (`44_minda_fetch.sbatch`). `03_phase_fusions.py` and `05_fusion_provenance.py` are the prototype of fusorigin; the data preparation scripts still call them, but their output is not used in the manuscript.
- `benchmark/`: summaries and comparisons with known fusions, SEQC2, Minda, the SV callers and ONT DNA.
- `truth/`: known fusions of SK-BR-3 and HCC1395 and SEQC2 high-confidence SVs of HCC1395, with the scripts that built them from the published tables.
- `simulation/`: simulated rearrangements (`run.sbatch`, `callers.sbatch`) and their evaluation (`eval_sim.py`, `sim_callers.py`).
- `figures/`: R/ggplot2 scripts for Figures 1 to 4.
