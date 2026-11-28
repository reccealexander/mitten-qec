"""Headline ratios with confidence intervals, plus a run-configuration table.

Ratios of per-round logical error rates get 68% and 95% intervals from a
parametric bootstrap of both binomial counts. Zero-failure points are reported
as one-sided Clopper-Pearson upper bounds. Output: results/headline_ratios.md
"""
import json
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parent.parent / "results"
RNG = np.random.default_rng(1128)
NB = 20000


def recs(name):
    p = RES / name
    return [json.loads(x) for x in p.read_text().splitlines()] if p.exists() else []


def pr(f, r):
    return 1 - (1 - f) ** (1 / r)


def boot(r):
    s, f = r["shots"], r["fails"]
    k = RNG.binomial(s, f / s, NB) if f else np.zeros(NB)
    return pr(np.maximum(k, 0.5) / s, r["rounds"])


def ratio(num, den):
    x = boot(num) / boot(den)
    c = num["ler_round"] / den["ler_round"]
    return c, np.percentile(x, [16, 84]), np.percentile(x, [2.5, 97.5])


def cp_upper(n, conf):
    return 1 - (1 - conf) ** (1 / n)  # one-sided Clopper-Pearson for k = 0


def find(rows, **kw):
    out = [r for r in rows if all((r.get(k) if k != "p" else (r["noise"]["p2"] if "noise" in r else r["p"])) == v for k, v in kw.items())]
    assert len(out) == 1, (kw, len(out))
    return out[0]


lines = ["# Headline ratios (per-round logical error rate, [[150,30,10]], X basis, 5 rounds)", ""]
lines += ["| Comparison | Numerator (fails/shots) | Denominator (fails/shots) | Ratio | 68% CI | 95% CI |", "|---|---|---|---|---|---|"]
e1, e2, zc = recs("exp1_idle.jsonl"), recs("exp2_heralds.jsonl"), recs("zcheck_decoupled.jsonl")
comps = []
for p in (0.002, 0.003):
    for lab, name in (("rb_transport", "Rb T2=1.5 s transport idling"), ("rb_readout", "Rb T2=1.5 s + 1 ms readout"),
                      ("cs_readout", "Cs T2=12.6 s + 1 ms readout")):
        comps.append((f"Relay-BP, p={p:.1%}: {name} / no idling", find(e1, label=lab, basis="X", p=p),
                      find(e1, label="paper", basis="X", p=p)))
for basis, p in (("X", 0.003), ("X", 0.002), ("Z", 0.003)):
    comps.append((f"Relay-BP, {basis}-check-only decoding, p={p:.1%}: Rb + readout / no idling",
                  find(zc, label="rb_readout", basis=basis, p=p), find(zc, label="paper", basis=basis, p=p)))
comps += [
    ("Erasure f=0.5: herald-unaware / herald-aware (same erasure model)",
     find(e2, label="erase_f0.5", mode="unaware"), find(e2, label="erase_f0.5", mode="aware")),
    ("Loss 0.5%/cycle: herald-unaware / herald-aware (end-of-cycle herald)",
     find(e2, label="loss_cycle", mode="unaware"), find(e2, label="loss_cycle", mode="aware")),
    ("Loss 0.5%/cycle, aware: end-of-cycle herald / immediate herald",
     find(e2, label="loss_cycle", mode="aware"), find(e2, label="loss_layer", mode="aware")),
]
for name, a, b in comps:
    for r in (a, b):
        r.setdefault("rounds", 5)
    c, ci68, ci95 = ratio(a, b)
    lines.append(f"| {name} | {a['fails']}/{a['shots']} | {b['fails']}/{b['shots']} | {c:.2f} | "
                 f"{ci68[0]:.2f}-{ci68[1]:.2f} | {ci95[0]:.2f}-{ci95[1]:.2f} |")

z = find(e2, label="erase_f0.9", mode="aware")
u = find(e2, label="erase_f0.9", mode="unaware")
n = z["shots"]
lines += ["", "## Zero-failure point", "",
          f"Erasure f=0.9, herald-aware: 0 failures in {n} shots (5 rounds).",
          "",
          "| Confidence | Upper bound per shot | Upper bound per round | Implied herald gain (unaware / bound) |",
          "|---|---|---|---|"]
for conf in (0.68, 0.95):
    ub = cp_upper(n, conf)
    lines.append(f"| {conf:.0%} one-sided Clopper-Pearson | {ub:.2e} | {pr(ub, 5):.2e} | > {u['ler_round'] / pr(ub, 5):.0f} |")

lines += ["", "# Run configurations", "",
          "| File | Label | Decoder | Basis | p | Rounds | Shots | Fails | Per-round LER | 68% CI | Seed |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
for fname in ("exp1_idle.jsonl", "exp2_heralds.jsonl", "zcheck_decoupled.jsonl", "exp3_transfer.jsonl",
              "exp3_transfer_spark.jsonl", "exp4_hardware.jsonl"):
    for r in recs(fname):
        dec = r.get("decoder", "relay-bp" + ("" if "mode" not in r else f" ({r['mode']})"))
        p = r["noise"]["p2"] if "noise" in r else r["p"]
        lines.append(f"| {fname} | {r['label']} | {dec} | {r['basis']} | {p:.4%} | {r.get('rounds', 5)} | {r['shots']} | "
                     f"{r['fails']} | {r['ler_round']:.3e} | {r['ler_round_lo']:.2e}-{r['ler_round_hi']:.2e} | "
                     f"{r.get('seed0', 'not recorded')} |")
(RES / "headline_ratios.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines[:30]))
