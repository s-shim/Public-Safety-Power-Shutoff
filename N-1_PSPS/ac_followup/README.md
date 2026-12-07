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

## Next step

Phase 2 of ARR starting from the full network: randomized rounding de-energizes lines to lower the
risk, and a candidate is accepted only if it passes the DC check and then the AC check above, with
the states that failed most often checked first and early exit.
