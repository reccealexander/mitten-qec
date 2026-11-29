# Mitten codes under realistic neutral-atom conditions

Research on the mitten qLDPC codes of *High-rate qLDPC processors* (arXiv:2607.28795)
under neutral-atom effects that the paper's noise model omits: dephasing of idle atoms
during transport-limited syndrome extraction, heralded erasures, and atom loss.

**Current status:** circuit simulation, noise models, Relay-BP and herald-aware
decoding, integration with the paper's own staged ("telescoping") decoder, and the
experiment and analysis drivers are implemented. A neural decoder is the next step and
is not part of this repository.

## Main results

All results are circuit-level Stim simulations of memory experiments (5 rounds unless
stated, all logicals of the memory basis tracked, per-round block logical error rates).

**Exact reproduction of the published detector error model.** Circuits built from the
published check matrices and hook-free schedules reproduce the authors' DEM for
[[150,30,10]] mechanism by mechanism (76,245 mechanisms, identical probabilities).

### Transport idling

With two-AOD transport (8.83 ms per cycle) and T₂ = 1.5 s, the logical error rate of
[[150,30,10]] rises 3.2× at p = 0.3% and 5.6× at p = 0.2% (Relay-BP; 3.4× and 7.2× with
an extra 1 ms of readout per check round). Cs-class coherence (T₂ = 12.6 s) gives 1.31× at
p = 0.3% (95% CI 1.04–1.65).

![Idling penalty on [[150,30,10]] with Relay-BP](results/exp1_idle.png)

### Idling as a shift of the physical error rate

LER_idle(p) ≈ LER(p + κ·q_cycle), where q_cycle is the per-cycle dephasing probability of
a data atom. κ depends on the decoder: 0.18 for Relay-BP and 0.24 for the paper's
telescoping decoder on [[150,30,10]]. A sweep of T₂ shows the rule holds for
q_cycle ≳ 0.15% and overestimates the shift below. Redistributing the same transport time
across the schedule changes the logical error rate by less than 5% unless it is
concentrated before a single pulse, and the penalty ratio is stable across 3, 5 and 10
rounds.

![Coherence sweep, hardware map, schedule redistribution and round count (Relay-BP)](results/fig_step2.png)

Extrapolating the rule to p = 0.1% and allowing at most a 0.01-percentage-point shift, the
eight mitten codes would need T₂ ≈ 7.5–20 s with two-AOD transport. This is a
conservative upper bound, not a direct simulation.

### Transfer to [[300,60,14]] with the paper's decoder

κ is fitted on [[150,30,10]] (left), frozen, and used to predict the idling penalty on
[[300,60,14]] from that code's own idle-free curve (right); the simulations with idling on
[[300,60,14]] enter neither fit. κ lands within 20% of the value fitted directly on
[[300,60,14]] (0.242 vs 0.203), but that code's steep curve turns this into an
over-prediction of the penalty by a factor 1.3–1.6 at the three held-out points
(p = 0.40%, 0.45% and 0.50%). The measured penalties on [[300,60,14]] are 6–15×, against
4.6–6.2× on [[150,30,10]]. Bands are 68%
and include the uncertainty of κ and of both idle-free fits; curves are drawn only where
the shifted fit stays inside the measured range.

![Transfer of the idling penalty from [[150,30,10]] to [[300,60,14]], telescoping decoder](results/fig_transfer_telescoping.png)

**Where the paper's decoder fails.** At p ≥ 0.45% on [[300,60,14]], essentially every
logical failure is a shot that no decoder stage resolves within its time budget, and the
share of shots reaching the CPU stages grows from 4% to 44% between p = 0.45% and 0.6%.
A longer offline integer-programming solve (120 s per shot) on 293 such shots certified
none and recovered the correct logical class for two.

### Heralded erasures and atom loss

Using erasure heralds lowers the logical error rate 24× (95% CI 17–36) when half of the
two-qubit gate error is converted to erasures, and by more than 130× (95% confidence; zero
failures in 40,000 shots) at 90% conversion. For data-atom loss, heralding at the end of
the cycle versus immediately is statistically unresolved under the simplified loss model
used here.

![Erasure conversion and atom loss, decoded with and without heralds (Relay-BP)](results/exp2_heralds.png)

These are research simulations with simplifying assumptions. In particular, the idle model
is Markovian Pauli dephasing at a fixed T₂ (no T₁, transport heating or stray light), the
loss model assumes perfect heralds and replacement at the end of the cycle, and Relay-BP
absolute error rates are worse than the paper's decoder (ratios between noise models are
the robust quantities).

## Contents

- `naqec/`: Stim circuits and noise models (`circuits.py`), DEM-to-matrix conversion and
  Relay-BP / BP+OSD decoding (`decode.py`), parallel Monte Carlo runs (`experiment.py`),
  herald-aware prior reweighting (`herald.py`), and the telescoping-decoder runner with
  time-budgeted batches (`telescope_run.py`).
- `scripts/`: experiment drivers (`exp1_idle.py`, `exp2_heralds.py`, `exp3_transfer.py`,
  `exp4_relay.py`, `zcheck_decoupled.py`, `nc_redecode.py`) and analysis
  (`analyze.py`, `idle_budget.py`, `idle_extrapolate.py`, `step2_analysis.py`,
  `transfer_analysis.py`, `headline_ratios.py`).
- `results/`: numerical records, tables and the figures above.
- `external/yarn`: pinned upstream toolkit submodule providing the code matrices,
  schedules and the telescoping decoder.

## Setup

Use Python 3.13, matching the original experiment environment. After cloning:

```bash
git submodule update --init external/yarn
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/idle_budget.py
```

Run scripts from the repository root. Full Monte Carlo sweeps can take hours:

```bash
python scripts/exp1_idle.py
python scripts/exp2_heralds.py
python scripts/analyze.py
python scripts/exp4_relay.py t2sweep profiles rounds && python scripts/step2_analysis.py
python scripts/transfer_analysis.py relay
```

Some drivers skip scenarios already present in their output JSONL files. Preserve or move
the supplied results before running a fresh sweep.

### Telescoping-decoder experiments

These need a separate installation of `external/yarn/telescoping-decoder` and its
dependencies (follow that package's README), an NVIDIA GPU for the BP stages, and your own
Gurobi licence kept outside Git (the scripts look for `~/gurobi.lic`).

```bash
export NAQEC_GPU=1 NAQEC_CHUNK=8000 NAQEC_S4_SUB=60 NAQEC_S4_FULL=120
for plan in fit150 code300 code300b rounds150; do
  python scripts/exp3_transfer.py $plan 100 3600
done
NAQEC_CHUNK=2000 python scripts/exp3_transfer.py code300hi 100 7200
NAQEC_CHUNK=2000 python scripts/exp3_transfer.py code300c 100 7200
python scripts/transfer_analysis.py telescoping   # fit kappa, freeze it, predict [[300,60,14]]
```

Each point runs in its own process with a hard timeout and stops at 100 failures or its
time limit. Shots that no stage resolves are saved so they can be re-decoded offline with
`scripts/nc_redecode.py`.

## Upstream attribution

The yarn toolkit is maintained at <https://github.com/a7b/yarn> and accompanies
*High-rate qLDPC processors* (arXiv:2607.28795). It is referenced as a submodule; its
authorship and MIT license remain in that upstream repository. No license for the
original project code is assigned here.
