"""Step 2 analysis (Relay-BP, [[150,30,10]], X basis, p = 0.3%).

(a) Effective-p shift vs per-cycle dephasing q_cycle across the T2 sweep
    (tests linearity of dp = kappa * q_cycle).
(b) Hardware map: dp over (T_SE, T2), marking the simulated line and the
    mitten codes' 2-/4-AOD cycle times. In the pure-dephasing model T_SE and T2
    enter only through T_SE/T2, so the simulated T2 sweep at T_SE = 8.83 ms
    covers each contour exactly once; everything else on the map is the same
    contour read at a different cycle time.
(c) Sensitivity to how the cycle time is distributed over the 24 layers.
(d) Round-count dependence of the per-round rate and of the penalty ratio.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from transfer_analysis import fit_curve, curve, invert, per_round, RNG  # noqa: E402

RES = Path(__file__).resolve().parent.parent / "results"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
T_SE, P0, NB = 8.83, 0.003, 2000


def recs(name):
    return [json.loads(x) for x in (RES / name).read_text().splitlines()]


e1, e4 = recs("exp1_idle.jsonl"), recs("exp4_relay.jsonl")
paper = sorted((r["noise"]["p2"], r) for r in e1 if r["label"] == "paper" and r["basis"] == "X")
uniform = next(r for r in e1 if r["label"] == "rb_transport" and r["basis"] == "X" and r["noise"]["p2"] == P0)
ref0 = next(r for _, r in paper if _ == P0)


def q_of(t2_s, t_ms=T_SE):
    return (1 - math.exp(-t_ms / 1e3 / t2_s)) / 2


def draw(r):
    k = RNG.binomial(r["shots"], r["fails"] / r["shots"])
    return per_round(max(k, 0.5) / r["shots"], r["rounds"])


def dp_dist(r):
    out = []
    for _ in range(NB):
        coef = fit_curve(np.array([p for p, _ in paper]), np.array([draw(x) for _, x in paper]))
        pe, _edge = invert(coef, draw(r), P0 * 0.5, P0 * 3)
        out.append(pe - P0)
    coef = fit_curve(np.array([p for p, _ in paper]), np.array([x["ler_round"] for _, x in paper]))
    pe, edge = invert(coef, r["ler_round"], P0 * 0.5, P0 * 3)
    return pe - P0, np.percentile(out, [16, 84]), pe > max(p for p, _ in paper)


sweep = [(1.5, uniform)] + [(float(r["label"].split("=")[1][:-1]), r) for r in e4 if r["plan"] == "t2sweep"]
sweep.sort()
rows = []
print("(a) T2 sweep at p=0.3%, T_SE=8.83 ms (Relay-BP)")
for t2, r in sweep:
    q = q_of(t2)
    dp, ci, beyond = dp_dist(r)
    rows.append((t2, q, dp, ci, beyond, r))
    print(f"  T2={t2:>5}s q={q:.4%} LER/round={r['ler_round']:.3e} ratio={r['ler_round']/ref0['ler_round']:.2f} "
          f"dp={dp:.4%} [{ci[0]:.4%},{ci[1]:.4%}] kappa={dp/q:.3f}" + ("  (beyond sampled paper curve)" if beyond else ""))
qs = np.array([x[1] for x in rows]); dps = np.array([x[2] for x in rows])
kappa_fit = float((qs @ dps) / (qs @ qs))  # least squares through the origin
print(f"  kappa (through-origin fit over sweep) = {kappa_fit:.3f}")

prof = {r["label"].split("=")[1]: r for r in e4 if r["plan"] == "profiles"}
print("(c) schedule profiles, T2=1.5 s (ratio to uniform)")
pr_rows = []
for k in ("front", "back", "d5_heavy", "d14_heavy"):
    r = prof[k]
    x = np.array([draw(r) / draw(uniform) for _ in range(NB)])
    pr_rows.append((k, r["ler_round"] / uniform["ler_round"], np.percentile(x, [16, 84]), np.percentile(x, [2.5, 97.5])))
    print(f"  {k:<10} {pr_rows[-1][1]:.2f}  68% {pr_rows[-1][2][0]:.2f}-{pr_rows[-1][2][1]:.2f}  95% {pr_rows[-1][3][0]:.2f}-{pr_rows[-1][3][1]:.2f}")

rd = {(r["label"], r["rounds"]): r for r in e4 if r["plan"] == "rounds"}
rd[("paper", 5)], rd[("T2=1.5s", 5)] = ref0, uniform
print("(d) round count")
rd_rows = []
for n in (3, 5, 10):
    a, b = rd[("T2=1.5s", n)], rd[("paper", n)]
    x = np.array([draw(a) / draw(b) for _ in range(NB)])
    rd_rows.append((n, b, a, a["ler_round"] / b["ler_round"], np.percentile(x, [16, 84])))
    print(f"  r={n:<3} paper {b['ler_round']:.3e}  idle {a['ler_round']:.3e}  ratio {rd_rows[-1][3]:.2f} "
          f"[{rd_rows[-1][4][0]:.2f},{rd_rows[-1][4][1]:.2f}]  (shot LER paper {b['ler_shot']:.3e})")

json.dump(dict(kappa_sweep=kappa_fit,
               sweep=[dict(T2=t2, q=q, dp=dp, dp_lo=ci[0], dp_hi=ci[1], beyond=bool(be), ler=r["ler_round"])
                      for t2, q, dp, ci, be, r in rows],
               profiles=[dict(profile=k, ratio=c, lo68=a[0], hi68=a[1], lo95=b[0], hi95=b[1]) for k, c, a, b in pr_rows],
               rounds=[dict(rounds=n, paper=b["ler_round"], idle=a["ler_round"], ratio=c, lo=ci[0], hi=ci[1])
                       for n, b, a, c, ci in rd_rows]),
          open(RES / "step2_relay.json", "w"), indent=1)

# ---------------- figure
fig, ax = plt.subplots(2, 2, figsize=(11, 8.2), dpi=160)
for a in ax.flat:
    a.grid(True, color=GRID, lw=0.8)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
# (a)
a = ax[0, 0]
y = dps * 100; lo = (dps - np.array([x[3][0] for x in rows])) * 100; hi = (np.array([x[3][1] for x in rows]) - dps) * 100
a.errorbar(qs * 100, y, yerr=[lo, hi], color=SERIES[1], marker="o", ms=8, mec="white", mew=2, lw=0, elinewidth=2,
           label="simulated (T_SE = 8.83 ms, T2 = 0.75-12.6 s)")
qq = np.linspace(0, qs.max() * 1.05, 50)
a.plot(qq * 100, kappa_fit * qq * 100, color=SERIES[0], lw=1.5, label=f"Δp = κ q, κ = {kappa_fit:.3f} (fit through origin)")
for t2, q, dp, ci, be, r in rows:
    a.annotate(f"{t2:g} s", (q * 100, dp * 100), xytext=(6, -10), textcoords="offset points", fontsize=7, color=INK2)
a.set_xlabel("per-cycle dephasing of a data atom, q_cycle (%)", color=INK)
a.set_ylabel("effective physical-error shift Δp (percentage points)", color=INK)
a.set_title("(a) shift vs dephasing, p = 0.3%, Relay-BP", fontsize=9, loc="left", color=INK)
a.legend(frameon=False, fontsize=7.5, loc="upper left")
# (b)
a = ax[0, 1]
T = np.linspace(2, 26, 200); T2 = np.logspace(np.log10(0.5), np.log10(30), 200)
TT, TT2 = np.meshgrid(T, T2)
DP = kappa_fit * (1 - np.exp(-TT / 1e3 / TT2)) / 2 * 100
cs = a.contour(TT, TT2, DP, levels=[0.005, 0.01, 0.02, 0.05, 0.1], colors=INK2, linewidths=1)
a.clabel(cs, fmt=lambda v: f"Δp={v:g}%", fontsize=7)
a.set_yscale("log")
a.plot([T_SE] * len(rows), [x[0] for x in rows], ls="none", marker="o", ms=7, color=SERIES[1], mec="white", mew=1.5,
       label="simulated points")
codes2 = [8.83, 10.79, 10.98, 16.15, 18.41, 19.00, 23.24, 22.70]
codes4 = [5.49, 7.41, 7.22, 10.61, 11.74, 11.47, 14.90, 14.60]
for xs, col, lab in ((codes2, SERIES[0], "mitten codes, 2-AOD"), (codes4, SERIES[2], "mitten codes, 4-AOD")):
    a.vlines(xs, 0.5, 30, colors=col, lw=0.8, alpha=0.6)
    a.plot([], [], color=col, lw=1, label=lab)
for t2v, lab in ((1.5, "Rb 1.5 s"), (12.6, "Cs 12.6 s")):
    a.axhline(t2v, color=SERIES[3], lw=1, ls=(0, (3, 3)))
    a.text(25.5, t2v * 1.06, lab, fontsize=7, color=INK2, ha="right")
a.set_xlabel("SE cycle time T_SE (ms)", color=INK)
a.set_ylabel("T2 (s)", color=INK)
a.set_title("(b) hardware map: Δp = κ q(T_SE/T2), κ from (a)", fontsize=9, loc="left", color=INK)
a.legend(frameon=False, fontsize=7, loc="lower right")
# (c)
a = ax[1, 0]
names = {"front": "all before\n1st pulse", "back": "all before\nlast pulse", "d5_heavy": "D5 moves\n3x longer",
         "d14_heavy": "D1-D4 moves\n3x longer"}
for i, (k, c, ci68, ci95) in enumerate(pr_rows):
    a.errorbar([i], [c], yerr=[[c - ci95[0]], [ci95[1] - c]], color=SERIES[0], lw=1, capsize=0)
    a.errorbar([i], [c], yerr=[[c - ci68[0]], [ci68[1] - c]], color=SERIES[0], marker="o", ms=8, mec="white", mew=2, lw=3)
a.axhline(1, color=INK2, lw=1, ls=(0, (3, 3)))
a.set_xticks(range(len(pr_rows)), [names[k] for k, *_ in pr_rows], fontsize=7.5)
a.set_ylabel("LER/round relative to uniform distribution", color=INK)
a.set_title("(c) redistributing the same 8.83 ms (T2 = 1.5 s); bars 68% / 95%", fontsize=9, loc="left", color=INK)
# (d)
a = ax[1, 1]
ns = [x[0] for x in rd_rows]
a.plot(ns, [x[1]["ler_round"] for x in rd_rows], color=SERIES[0], marker="o", ms=8, mec="white", mew=2, lw=2,
       label="no idling")
a.plot(ns, [x[2]["ler_round"] for x in rd_rows], color=SERIES[1], marker="o", ms=8, mec="white", mew=2, lw=2,
       label="T2 = 1.5 s idling")
for n, b, i_, c, ci in rd_rows:
    a.annotate(f"ratio {c:.2f}", (n, i_["ler_round"]), xytext=(4, 6), textcoords="offset points", fontsize=7, color=INK2)
a.set_yscale("log")
a.set_xticks(ns)
a.set_xlabel("SE rounds per memory experiment", color=INK)
a.set_ylabel("block logical error rate per SE round", color=INK)
a.set_title("(d) round count, p = 0.3% (Relay-BP)", fontsize=9, loc="left", color=INK)
a.legend(frameon=False, fontsize=7.5)
fig.tight_layout()
fig.savefig(RES / "fig_step2.png"); fig.savefig(RES / "fig_step2.pdf")
print("figure: results/fig_step2.{png,pdf}")
