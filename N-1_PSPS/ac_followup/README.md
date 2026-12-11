# Follow-up study: AC feasibility of PSPS networks (work in progress)

This folder (branch `followup-ac`) extends the DC N−1 security check of the paper
(Section 5.4) to an AC check, as a first step towards a follow-up study in which the search
starts from the full network and runs only the risk-reduction phase (Phase 2 of ARR) under an
AC-aware security test.

## AC security check ("DC dispatch + AC power flow")

For a network (energized buses and branches) and each state (base case, or one contingency
branch out):

1. **DC dispatch.** The DC model of the paper (UC.jl reactances, ratings, 0 ≤ g ≤ gmax, all
   energized demand served) chooses a dispatch that minimizes the largest unit utilization
   max g/gmax, so that generation is spread over all units. The dispatch is recomputed after
   each outage (corrective re-dispatch).
2. **AC power flow.** Newton–Raphson (pandapower) with that dispatch on the AC data of the
   MATPOWER case `case1354pegase` (R, X, line charging, taps, phase shifters, bus shunts,
   generator Q limits): loads at the UC.jl level (P = UC.jl load, which is 63.7 % of the
   MATPOWER load at every bus; Q scaled by the same factor; negative loads set to 0, as in the
   UC.jl data); capacitive bus shunts at 30 % (light load); all units of energized buses on for
   voltage control, Q limits enforced by PV→PQ switching (`qlim.py`); losses shared by the units
   in proportion to their headroom; voltage setpoints from a base-case AC-OPF
   (`vset_opf_base.csv`, computed with a 0.01 p.u. margin inside the voltage limits).
3. **Pass criterion.** The power flow converges, every rated branch is within its MVA rating
   and every energized bus is within its voltage limits (case data, mostly 0.9–1.1 p.u.).

One state takes about 0.6 s. `ac_check.ACChecker.check(on_bus, on_br, states, early_exit=True)`
evaluates the states in the given order and stops at the first failure, as in ARR (hardest
states first); the AC power flow is skipped when the DC dispatch already sheds load. For
example, the Phase 0 network of Instance 1 is rejected in 0.6 s.

## Results for the full network

| Setting | Base case | Contingencies passing (of 1,288) |
|---|---|---|
| Before AC reinforcement (`results/acpf_full_before_reinforcement.csv`; case voltage setpoints) | pass | 1,277 |
| After AC reinforcement (`results/acpf_full_after_reinforcement.csv`) | pass | **1,288** |

After reinforcement, the largest branch loading over all states is 99.8 % (line 434 after the
outage of line 76), voltages are within 0.957–1.098 p.u., and losses are 613–709 MW
(1.3–1.5 % of demand).

**Outage of line 76.** Before reinforcement, the AC power flow did not converge after the
outage of line 76 (also on the original MATPOWER case at full load), the same outage that
required reinforcing lines 434 and 78 in the DC study. An AC-OPF with full re-dispatch
(`acopf.py`, CasADi + Ipopt; validated on the original case, objective 74,069.35 as in
MATPOWER) confirmed that the state is infeasible: at most 291 MW (0.62 %) of demand cannot be
served, at buses 5317, 7770 and 8854, with voltages at their lower limit; once reactive support
is added there, line 434 reaches its rating. This is a network limit, not a dispatch issue.

**AC reinforcement** (`limits_1354_ac.csv`, `--condenser 5317:500`), on top of the DC
reinforcement of the paper:

* a synchronous condenser (±500 MVAr) at bus 5317;
* line 434 (220 kV): 948 → 1050 MVA;
* line 1067 (380 kV): 821 → 1019 MVA, the rating of its parallel circuit 1066;
* line 896 (220 kV): 319 → 338 MVA, the next rating used for 220 kV lines in the case.

With these changes the AC-OPF serves all demand after the outage of line 76, and the
full network passes the DC-dispatch + AC-power-flow check in the base case and after every
single outage in L_C.

## Files

* `ac_check.py` — reusable checker (`ACChecker`) with early exit
* `acpf_check.py` — command-line sweep over all contingencies (multiprocessing)
* `acopf.py` — AC-OPF (feasibility, maximum served demand with `--shed`, validation with `--matpower`)
* `qlim.py` — power flow with generator Q limits (PV→PQ switching)
* `load_case.py` — reader for MATPOWER `.m` files
* `case1354pegase.m` — MATPOWER case file (C. Josz, S. Fliscounakis, J. Maeght and P. Panciatici,
  arXiv:1603.01533)
* `limits_1354_ac.csv` — line ratings with the DC and AC reinforcements
* `vset_opf_base.csv` — voltage setpoints from the base-case AC-OPF

Reproduce the full-network check:

```
python acpf_check.py --dispatch minmax --keep_all_gens --shunt_scale 0.3 \
    --limits limits_1354_ac.csv --condenser 5317:500 --vset_file vset_opf_base.csv \
    --contingencies --procs 2 --out full_ac_final
```

Requirements: `numpy`, `scipy`, `pandas`, `pandapower`, `numba` (speed), `casadi` (AC-OPF; Ipopt is
bundled).

## ARR from the full network (phase 2 only)

`arr_ac.py` lowers the risk starting from the reinforced full network. A rounded candidate is
accepted only if it has lower risk and passes, in this order, (1) the topological N−1 test,
(2) the DC check of the paper (served demand ≥ D̲ in the base case and after every outage in L_C,
with the ratings of `limits_1354_ac.csv`), and (3) the AC check above. The DC and AC checks start
with the states that failed most recently and stop at the first failure, so most candidates are
rejected in seconds; a full check (about 100 s DC and 10 min AC on one core) is run only for a
candidate that will be accepted. ARR settings follow the paper: seed at the centroid 0.5,
decelerator 1/(1+e^{4·RMSD}), reset probability min(1, n/20)·RMSD, independent workers
(`--share` lets workers adopt the best network found by any worker).

Workspace test (instance 1, one core): the first acceptance (risk 11,007 → 10,967) took 97 s for
the DC check and 620 s for the AC check (1,286 states).

On Anvil (from this folder):

```
bash setup_anvil.sh                                   # once: AC packages + self-test
sbatch --export=ALL,INST=1 arr_ac.slurm               # 64 workers, 46 h search
sbatch --export=ALL,INST=1,SHARE=--share arr_ac.slurm # optional: shared best
```

Output in `results_arr_ac/inst<k>/`: `log_arr_ac_inst<k>.csv` (one row per acceptance: time,
worker, trial, risk, buses, lines, AC states checked), `opt_arr_ac_inst<k>_w<w>.csv` (each
worker's best network, same format as the paper's solutions) and `stats_inst<k>_w<w>.csv`
(counts of rejections by reason, every 10 min).

Note: the AC check serves all energized demand. Letting demand be shed down to D̲ freely lowers
the load and raises voltages above Vmax at the current setpoints (base case Vmax 1.122 p.u.), so
that variant (`ACChecker(dmin=...)`) is kept only as an option.

## Starting from the DC-ARR solution (repair, then ARR)

Finding (instance 4, DC-ARR network of worker 54, risk 4,080): the network is DC N-1 secure but **not
AC feasible even in the base case**. An AC-OPF that maximizes served demand (re-dispatch, voltages
and ratings enforced, shedding allowed) serves at most 41,595 MW < D̲ = 42,485 MW; losses are
1,109 MW and the binding limits are bus voltages at 0.9 p.u. (generation in the island is 56 GW).

AC criterion used here (`--criterion opf`): a state passes if an AC-OPF with corrective re-dispatch
and load shedding serves at least D̲ — the AC counterpart of the corrective DC model of the paper.
One AC-OPF takes about 1 s. The fixed-rule check of `ac_check.py` (DC dispatch + AC power flow at the
full-network voltage setpoints, `--criterion pf`) is much stricter on sparse networks: their base
case fails it even when the AC-OPF serves more than D̲, because the setpoints were tuned for the full
network.

`repair_ac.py` re-energizes the lines of the full network within radius r of the buses where the
AC-OPF sheds load (or of a failing outage), widening r when the same trouble repeats, drops newly
closed contingency lines that are bridges, and stops when the base case and every outage pass and
the DC check of the paper still holds. Instance 4: 170 lines closed, risk 4,080 → 4,893, all 698
states pass, DC secure, 16 min on one core (`results_repair/`). ARR phase 2 then lowers the risk
from there:

```
python repair_ac.py --inst 4 --start ../solver/results_arr_k0/opt_arr_n1354_inst4_paper_w54.csv
sbatch --export=ALL,INST=4,EXTRA="--criterion opf --start results_repair/opt_repaired_arr_n1354_inst4_paper_w54.csv",TAG=_opf arr_ac.slurm
```

## Pipeline: AC Phase 0 → AC Phase 1 → AC Phase 2 (per worker)

The Phase 0 flow MILP of the paper needs too much memory, so here every worker independently runs:

| Stage | What | Time |
|---|---|---|
| AC Phase 0 | DC ARR phase 2 from the AC-reinforced full network (topology + DC check) | 24 h |
| AC Phase 1 | `repair_ac.repair` of the worker's own Phase 0 network (AC-OPF criterion) | ~20 min |
| AC Phase 2 | ARR phase 2 from the repaired network: DC check, then AC-OPF check of every state | to 48.5 h |

Repairing every worker's network separately keeps 64 different starting points for AC Phase 2, which
makes it less likely that the search stalls in one local optimum.

```
sbatch --export=ALL,INST=4 pipeline_ac.slurm      # 64 cores, 50 h limit
python status_pipeline.py 4 6 3                   # best / median / worst risk per stage
```

Output in `results_pipeline/inst<k>/`: `log_arr_ac_inst<k>.csv` (column `stage`: 0, 1, 2; for stage 1,
`ac_states` = 1 if the repair succeeded), `opt_arr_ac_inst<k>_w<w>_p0/_p1/_p2.csv` (each worker's network
after each stage), `repair_inst<k>_w<w>.log`, `stats_inst<k>_w<w>_p0/_p2.csv`.

Workspace test (instance 4, 2 workers, Phase 0 shortened to 120 s from the DC-ARR network): both
repairs succeeded (risk 4,077 → 4,945 and 4,080 → 4,893, 702 and 698 states, ~17 min); each worker then
had one AC Phase 2 acceptance within ~17 min (4,941 and 4,888).

## From the paper's DC-ARR solutions (MILP Phase 0 → DC Phase 1 → DC Phase 2), then AC

`repair_paper.slurm`: worker w repairs the paper's solution `opt_arr_n1354_inst<k>_paper_w<w>.csv`
(AC Phase 1), then runs AC Phase 2 (DC check + AC-OPF check) until 24.5 h. Same stages as the pipeline
without AC Phase 0, so the two starts (MILP vs full network) can be compared stage by stage.

```
for k in 4 6 3; do sbatch --export=ALL,INST=$k repair_paper.slurm; done
python status_pipeline.py results_from_paper 4 6 3
```

## AC Phase 0 for 48 hours (continuation)

`continue_p0.slurm` runs AC Phase 0 for 24 more hours, worker w starting from its own 24-hour Phase 0
network of the pipeline run (new random stream, ARR seed restarted at the centroid). `compare_p0.py`
compares AC Phase 0 after 24 h and 48 h with the paper's DC-ARR Phase 1 (first secure network) and
Phase 2.

```
for k in 4 6 3; do sbatch --export=ALL,INST=$k continue_p0.slurm; done
python compare_p0.py 4 6 3
```
Note: a worker's 48-h value is its best over the continuation; a worker without an acceptance in the
continuation keeps no row there, so the 24-h values remain the reference for it.
