#!/bin/bash
# AC pipeline for one PEG-1354 instance, 64 independent workers:
#   AC Phase 0  DC ARR phase 2 from the AC-reinforced full network, DC check only      (24 h)
#   AC Phase 1  each worker repairs its own Phase 0 network (repair_ac.py, AC-OPF)      (~20 min)
#   AC Phase 2  ARR phase 2 from the repaired network, DC check then AC-OPF check       (until 48.5 h)
# Usage (from N-1_PSPS/ac_followup):  sbatch --export=ALL,INST=4 pipeline_ac.slurm
#SBATCH -A mth260052
#SBATCH -p shared
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=120G
#SBATCH -t 50:00:00
#SBATCH -J pipe_ac
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

module purge 2>/dev/null
unset PYTHONPATH PYTHONHOME
source $HOME/psps-env/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1

cd $SLURM_SUBMIT_DIR
mkdir -p logs
INST=${INST:-1}
echo "host $(hostname)  start $(date)  inst $INST"
python arr_ac.py --inst $INST --workers 64 --pipeline 86400 --total 174600 \
    --out results_pipeline/inst${INST}
echo "end $(date)"
