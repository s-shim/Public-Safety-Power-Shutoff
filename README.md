# Public Safety Power Shutoff with N−1 Security Constraints

Code, instances, solver logs and results for the paper

> F. Qiu, S. Shim, A. S. Xavier, "Public Safety Power Shutoff with N−1 Security Constraints,"
> *Electric Power Systems Research*, manuscript EPSR-D-26-07605 (revised version R1, December 2026).

**Branches.** The revised version (R1) is on the branch
[`revision-2026`](https://github.com/s-shim/Public-Safety-Power-Shutoff/tree/revision-2026);
the results reported in R1 correspond to commit `13a4721`. The branch `main` holds the code
of the original submission.

## Overview

The PSPS problem selects transmission lines to de-energize so as to minimize wildfire risk
while meeting a minimum demand requirement. The paper solves it in three phases:

* **Phase 0** — an exact mixed-integer program (cut formulation CUT and flow formulation FLOW)
  for the topological core: the energized reference network must stay connected after the
  outage of any contingency line (topological N−1 connectivity).
* **DC evaluation** — a DC power-flow check of the Phase 0 networks in the base case and
  after every single outage, with corrective re-dispatch.
* **Phases 1–2** — adaptive randomized rounding (ARR) repairs the Phase 0 network until it
  is N−1 secure under the DC model, and then lowers its risk.

## Repository layout

```
matpower/                 test systems (MATPOWER cases distributed with UnitCommitment.jl,
  case30/ case118/          matpower/case*/2017-02-01) and risk instances
  case300/ case1354pegase/    lines_<n>_inst<k>.csv     risk realizations (Instances 1–10; 11–13 for PEG-1354)
                              lines_<n>_{sw50,sw75,clu}_inst<k>.csv   sensitivity instances (IEEE-118/300)
                              limits_1354_adjusted.csv  MATPOWER rateA, lines 434 and 78 reinforced
                              limits_1354_ucjl.csv      UnitCommitment.jl ratings (2.5 x rateA)
N-1_PSPS/solver/          scripts and results (see the table below)
N-1_PSPS/heuristic/       earlier ARR implementation, kept for reference
```

## Paper tables and figures

All paths below are relative to `N-1_PSPS/solver/`.

| Paper | Script(s) | Results / logs |
|---|---|---|
| Table 1, Fig. 2 — FLOW vs CUT on IEEE-30/118/300 | `1_N-1_PSPS_PFlow_Solver_8_experiments_medium.py`, `2_N-1_PSPS_BCZ_TL_Solver_8_experiments_medium.py` | `log-medium/`, `result30/`, `result118/`, `result300/` |
| Tables 2, 5 — PEG-1354, default setting | `3_L_N-1_PSPS_PFlow_Solver_8_default.py` | `log-1354/default/`, `result1354/` |
| Tables 3, 4 — model size; gap and incumbent after 1/6/24/48 h | `parse_grblog.py` | logs of Table 2 |
| Table 10 — nine most frequent cut families (Instances 1, 8) | `4_L_N-1_PSPS_PFlow_Solver_8_CC2_difficult.py` | `log-1354/nineImportant/` |
| Table 11 — cuts in the first 24 h | `5_L_N-1_PSPS_PFlow_Solver_8_TLAGG.py` | `log-1354/oneDayStrong/` |
| Table 6 — cut families × intensity | `run_peg1354.py`, `gen_new_instances.py` (seed 2026) | `results_anvil/` (Instances 1, 8), `results_jet/` (Instances 11–13) |
| Table 7 — DC power-flow evaluation | `dc_check.py`, `dc_check_all.py`, `make_ucjl_limits.py` | `dc_results/full_network_adjusted/`, `dc_results/paper_adjusted/`, `dc_results/paper_ucjl/` |
| Table 8 — ARR capacity repair | `arr_cap.py` | start networks `arr_start/paper/`; logs `results_arr_k0/`; best networks `arr_best_k0/`; independent DC check `dc_results_arr_k0/` |
| Table 9 — sensitivity analysis | `gen_sensitivity_instances.py`, `run_sensitivity.py`, `summarize_sensitivity.py` | `results_sens/` |
| Fig. 3 — spanning vs. non-spanning networks | `6_L_N-1_PSPS_PFlow_Solver_8_Span.py` | `results_paper_xz/` (`*_paper.csv`, `*_span.csv`) |

Solution files `opt_*.csv` list the objective (`obj`), the bus variables `X[i]` and the line
variables `Z[l]`; the de-energized buses and lines of a network are those with value 0.

Folders `results_arr/`, `results_arr_s0/`, `results_arr_s1/`, `arr_best/` and
`dc_results_arr/` hold an earlier ARR run with a modified seed (start at
0.5 + 0.8(z⁰ − 0.5)); they are **not** used in the paper. Table 8 uses the original ARR
seed (start and reset at the centroid 0.5) in the `*_k0` folders.

## Requirements

* Python 3
* Phase 0 (MILP): GUROBI 11.0.2 with `gurobipy` (a license is required); the sensitivity
  runs used GUROBI 13.0.3
* DC evaluation and ARR: `numpy`, `scipy` (HiGHS LP solver), `pandas`, `networkx`;
  no commercial solver is needed

## Examples

Solve FLOW on PEG-1354 Instance 1 with all cut families at aggressive intensity
(Table 6 setting; 32 threads):

```
python run_peg1354.py --inst 1 --families all --level 2 --mipfocus 3 --gomorypasses 100
```

DC evaluation of a solution with the adjusted ratings (Table 7):

```
python dc_check.py --nbus 1354 --data ../../matpower/case1354pegase \
    --lines ../../matpower/case1354pegase/lines_1354_inst1.csv \
    --opt arr_start/paper/opt_n1354_inst1_paper.csv \
    --limits ../../matpower/case1354pegase/limits_1354_adjusted.csv --free
```

ARR repair as in Table 8 (64 independent workers, 85,000 s, original seed):

```
python arr_cap.py --inst 1 --start arr_start/paper/opt_n1354_inst1_paper.csv \
    --limits ../../matpower/case1354pegase/limits_1354_adjusted.csv \
    --workers 64 --independent --total 85000 --kappa 0 --kappa_reset 0 --out results_arr_k0
```

## Hardware

The experiments ran on Bridges-2 (Pittsburgh Supercomputing Center), Anvil (Purdue
University) and Jetstream2 (Indiana University) through ACCESS allocation MTH260052, and the
sensitivity runs on a desktop computer. Details are given in Section 5.1 of the paper.

## Contact

Sangho Shim, Robert Morris University — shim@rmu.edu
