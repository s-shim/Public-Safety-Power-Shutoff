#!/bin/bash
# AC-secure ARR (phase 2 only, from the reinforced full network) for one PEG-1354 instance.
# Usage (from N-1_PSPS/ac_followup):   sbatch --export=ALL,INST=1 arr_ac.slurm
#                     shared best:     sbatch --export=ALL,INST=1,SHARE=--share arr_ac.slurm
#   from a repaired DC-ARR network, AC-OPF criterion:
#     sbatch --export=ALL,INST=4,EXTRA="--criterion opf --start results_repair/opt_repaired_arr_n1354_inst4_paper_w54.csv",TAG=_opf arr_ac.slurm
# 64 workers, 46 h search budget (+ at most one AC check ~15 min) inside the 48 h limit.
#SBATCH -A mth260052
#SBATCH -p shared
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=120G
#SBATCH -t 48:00:00
#SBATCH -J arr_ac
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

module purge 2>/dev/null
unset PYTHONPATH PYTHONHOME
source $HOME/psps-env/bin/activate
# one thread per worker process (numpy/scipy/numba would otherwise oversubscribe the cores)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

cd $SLURM_SUBMIT_DIR
INST=${INST:-1}
echo "host $(hostname)  start $(date)  inst $INST  $SHARE"
python arr_ac.py --inst $INST --workers 64 --total 165600 $SHARE $EXTRA \
    --out results_arr_ac/inst${INST}${SHARE:+_share}${TAG}
echo "end $(date)"
