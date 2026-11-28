# Mitten codes under realistic neutral-atom conditions

Research on mitten qLDPC codes with transport/readout idling, heralded erasures,
and atom loss, toward a herald-aware neural decoder.

**Current status:** circuit simulation, classical decoder baselines, experiment
scripts, and numerical results are implemented. The neural decoder is a planned
next step; this repository does not yet contain a trained neural model or training
pipeline.

## Contents

- `naqec/`: Stim circuits, noise models, Relay-BP/BP+OSD decoding, herald-aware
  priors, and optional telescoping-decoder integration.
- `scripts/`: experiment drivers and analysis.
- `results/`: numerical records, tables, and PNG figures from local experiments.
- `REPORT.md`: initial experiment notes; some interpretations were subsequently
  refined in `report/report.tex`.
- `report/report.tex`: revised report source; `report/report_v1.tex` is an earlier draft.
- `external/yarn`: pinned upstream toolkit submodule providing code matrices,
  schedules, and the optional telescoping decoder.

These are research simulations with simplifying assumptions. In particular, the
loss model assumes perfect heralds and replacement, and the effective-error-rate
extrapolation is not a direct measurement at low error rates. Consult the reports
for decoder, confidence-interval, and hardware-model limitations.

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
```

Some drivers skip scenarios already present in their output JSONL files. Preserve
or move the supplied results before running a fresh sweep.

The optional telescoping experiments need a separate installation of
`external/yarn/telescoping-decoder` and its dependencies; follow that package's
README. Gurobi requires your own license, kept outside Git (the current scripts
look for `~/gurobi.lic`). GPU stages are enabled with `NAQEC_GPU=1`.

Generated PDFs, build logs, downloaded papers, environments, and machine-specific
transfer automation are excluded from version control. Analysis scripts can
regenerate figure PDFs needed to compile the LaTeX report.

## Neural-decoder direction

The intended next step is to use detector and herald bits as neural-decoder
inputs, benchmark against herald-aware Relay-BP, and evaluate logical failure
rates and latency across realistic noise settings. No neural-decoder performance
claim is made by the current code.

## Upstream attribution

The yarn toolkit is maintained at <https://github.com/a7b/yarn> and accompanies
*High-rate qLDPC processors* (arXiv:2607.28795). It is referenced as a submodule;
its authorship and MIT license remain in that upstream repository. No license
for the original project code is assigned here.
