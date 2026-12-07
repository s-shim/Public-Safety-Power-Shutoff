#!/bin/bash
# One-time: add the AC packages to the existing venv used for the paper runs.
module purge 2>/dev/null; unset PYTHONPATH PYTHONHOME
source $HOME/psps-env/bin/activate
pip install pandapower numba casadi networkx scipy pandas
mkdir -p logs
# quick self-test: full network, base case + line 76 outage (should print True)
python -c "
import numpy as np, ac_check as a
c = a.ACChecker(); print(c.check(np.ones(c.nb, bool), np.ones(c.nl, bool), states=[None, 76])[0])"
