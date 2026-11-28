"""Effective-p rule for idling, calibrated on [[150,30,10]] and applied to all codes.

Experiment 1 shows that, at both p = 0.2% and 0.3%, idling shifts the logical
error curve like an additive increase of the gate error:
    LER_idle(p) ~= LER_paper(p + dp),   dp = kappa * q_cycle,
where q_cycle is the per-cycle Z-flip probability of a data atom. kappa is
fitted here from the experiment-1 records (all mitten codes share the same
local structure: check weight 9, data degree 6, 24 layers per cycle, so the
same kappa is assumed for every code; that transfer is untested).
"""
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
rows = [json.loads(x) for x in (ROOT / "results" / "exp1_idle.jsonl").read_text().splitlines()]
paper = sorted((r["noise"]["p2"], r["ler_round"]) for r in rows if r["label"] == "paper" and r["basis"] == "X")
lp, ll = np.log([p for p, _ in paper]), np.log([l for _, l in paper])


def p_eff(ler):
    """Invert the paper-model curve by piecewise log-log interpolation."""
    return float(np.exp(np.interp(np.log(ler), ll, lp)))


def q_cycle(t_ms, t2_s):
    return (1 - math.exp(-t_ms / 1e3 / t2_s)) / 2


T_LAYER_MS = 8.83 / 24
scen_t = {"rb_transport": (8.83, 1.5), "rb_readout": (8.83 + 2.0, 1.5), "cs_readout": (8.83 + 2.0, 12.6)}
print("Calibration on [[150,30,10]] (X basis):")
print(f"{'scenario':<14}{'p':>7}{'p_eff':>9}{'dp':>9}{'q_cycle':>10}{'kappa':>8}")
kappas = []
for r in sorted(rows, key=lambda r: (r["label"], r["noise"]["p2"])):
    if r["basis"] != "X" or r["label"] not in scen_t:
        continue
    p = r["noise"]["p2"]
    dp = p_eff(r["ler_round"]) - p_eff(dict(paper)[p])
    q = q_cycle(*scen_t[r["label"]])
    k = dp / q
    if r["label"].startswith("rb"):
        kappas.append(k)  # Cs shifts are too small to calibrate on
    print(f"{r['label']:<14}{p:>7.2%}{p_eff(r['ler_round']):>9.3%}{dp:>9.3%}{q:>10.3%}{k:>8.3f}")
kappa = float(np.mean(kappas))
print(f"\nkappa (mean of Rb points) = {kappa:.3f}  (~1/{1 / kappa:.1f}; a data atom sees 6 CNOTs per cycle)\n")

TABLE_XI = {
    "[[150,30,10]]": (8.83, 5.49), "[[200,40,12]]": (10.79, 7.41), "[[300,60,14]]": (10.98, 7.22),
    "[[500,100,16]]": (16.15, 10.61), "[[540,108,18]]": (18.41, 11.74), "[[630,126,<=20]]": (19.00, 11.47),
    "[[780,156,<=22]]": (23.24, 14.90), "[[975,195,<=24]]": (22.70, 14.60),
}
P = 0.001
print(f"Effective gate error at the paper's p = {P:.1%}, transport-only idling (add ~0.01-0.015% for 2x1 ms readout):")
print(f"{'code':<18}{'2-AOD ms':>9}{'Rb 1.5 s':>10}{'Cs 12.6 s':>11}{'4-AOD ms':>10}{'Rb 1.5 s':>10}{'Cs 12.6 s':>11}"
      f"{'T2 for dp<=0.01% (2-AOD / 4-AOD)':>36}")
for code, (t2a, t4a) in TABLE_XI.items():
    cells = []
    for t in (t2a, t4a):
        cells.append(f"{t:>9.2f}" if t == t2a else f"{t:>10.2f}")
        for t2 in (1.5, 12.6):
            cells.append(f"{P + kappa * q_cycle(t, t2):>10.3%}" if t2 == 1.5 else f"{P + kappa * q_cycle(t, t2):>11.3%}")
    # dp <= 1e-4  <=>  q_cycle <= 1e-4 / kappa  <=>  T2 >= t / (-ln(1 - 2e-4/kappa))
    need = [t / 1e3 / (-math.log(1 - 2e-4 / kappa)) for t in (t2a, t4a)]
    print(f"{code:<18}" + "".join(cells) + f"{need[0]:>24.1f} s / {need[1]:.1f} s")
