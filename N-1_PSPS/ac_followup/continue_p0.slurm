#!/bin/bash
# Continue AC Phase 0 (DC ARR phase 2, DC check only) for 24 more hours: worker w starts from its own
# 24-hour Phase 0 network of the pipeline run (results_pipeline/inst<k>/..._w<w>_p0.csv), with a new
# random stream (--seed 1). The ARR seed restarts at the centroid.
# Usage (from N-1_PSPS/ac_followup):  sbatch --export=ALL,INST=4 continue_p0.slurm
#SBATCH -A mth260052
#SBATCH -p shared
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=120G
#SBATCH -t 25:00:00
#SBATCH -J p0_cont
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

module purge 2>/dev/null
unset PYTHONPATH PYTHONHOME
source $HOME/psps-env/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

cd $SLURM_SUBMIT_DIR
mkdir -p logs
INST=${INST:-4}
echo "host $(hostname)  start $(date)  inst $INST"
python arr_ac.py --inst $INST --workers 64 --no_ac --seed 1 --total 86400 \
    --start "results_pipeline/inst${INST}/opt_arr_ac_inst${INST}_w{w}_p0.csv" \
    --out results_p0_48h/inst${INST}
echo "end $(date)"
