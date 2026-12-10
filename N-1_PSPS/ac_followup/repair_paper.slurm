#!/bin/bash
# AC Phase 1 + AC Phase 2 from the paper's DC-ARR solutions (Phase 0 MILP -> Phase 1 -> Phase 2),
# one worker per paper worker: worker w repairs opt_arr_n1354_inst<k>_paper_w<w>.csv, then runs ARR
# phase 2 with the DC check and the AC-OPF check for the rest of the 24.5 h budget.
# Usage (from N-1_PSPS/ac_followup):  sbatch --export=ALL,INST=4 repair_paper.slurm
#SBATCH -A mth260052
#SBATCH -p shared
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=120G
#SBATCH -t 26:00:00
#SBATCH -J rep_ppr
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
python arr_ac.py --inst $INST --workers 64 --skip_p0 --total 88200 \
    --start "../solver/results_arr_k0/opt_arr_n1354_inst${INST}_paper_w{w}.csv" \
    --out results_from_paper/inst${INST}
echo "end $(date)"
