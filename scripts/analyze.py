"""Tables and figures for experiments 1 and 2."""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]  # categorical slots 1-4 (fixed order)
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def load(name):
    p = RES / name
    return [json.loads(x) for x in p.read_text().splitlines()] if p.exists() else []


def style(ax):
    ax.grid(True, which="major", color=GRID, lw=0.8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelcolor=INK2)


def p_eff(paper_pts, ler):
    """Paper-model p giving the same per-round LER (log-log interpolation)."""
    pts = sorted((r["noise"]["p2"], r["ler_round"]) for r in paper_pts if r["fails"] > 0)
    if len(pts) < 2:
        return float("nan"), float("nan")
    lp, ll = np.log([p for p, _ in pts]), np.log([l for _, l in pts])
    slope, icpt = np.polyfit(lp, ll, 1)  # LER ~ p^slope
    return float(np.exp((np.log(ler) - icpt) / slope)), slope


def exp1():
    rows = load("exp1_idle.jsonl")
    if not rows:
        return
    names = {"paper": "Paper model (no idling)", "rb_transport": "Rb T2=1.5 s, transport idling",
             "rb_readout": "Rb T2=1.5 s, + 1 ms readout/round", "cs_readout": "Cs T2=12.6 s, + 1 ms readout/round"}
    paperX = [r for r in rows if r["label"] == "paper" and r["basis"] == "X"]
    fit = p_eff(paperX, 1e-3) if len([r for r in paperX if r["fails"]]) >= 2 else None
    print("## Experiment 1 - idling\n")
    print("| scenario | basis | p | shots | fails (nonconv) | per-round LER [68% CI] | ratio vs paper | p_eff |")
    print("|---|---|---|---|---|---|---|---|")
    base = {(r["noise"]["p2"], r["basis"]): r["ler_round"] for r in rows if r["label"] == "paper"}
    for r in sorted(rows, key=lambda r: (r["basis"], r["noise"]["p2"], list(names).index(r["label"]))):
        p, b = r["noise"]["p2"], r["basis"]
        ratio = r["ler_round"] / base[(p, b)] if (p, b) in base and base[(p, b)] > 0 else float("nan")
        pe = p_eff(paperX, r["ler_round"])[0] if (fit and b == "X" and r["fails"]) else float("nan")
        print(f"| {names[r['label']]} | {b} | {p:.2%} | {r['shots']} | {r['fails']} ({r['nonconv']}) | "
              f"{r['ler_round']:.2e} [{r['ler_round_lo']:.1e}, {r['ler_round_hi']:.1e}] | {ratio:.2f} | "
              f"{pe:.3%} |")
    if fit:
        print(f"\nPaper-model fit: per-round LER ~ p^{fit[1]:.1f} over the sampled range.\n")

    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=160)
    style(ax)
    for i, (lab, name) in enumerate(names.items()):
        pts = sorted((r["noise"]["p2"], r) for r in rows if r["label"] == lab and r["basis"] == "X" and r["fails"])
        if not pts:
            continue
        x = np.array([p for p, _ in pts]) * 100
        y = np.array([r["ler_round"] for _, r in pts])
        lo = y - np.array([r["ler_round_lo"] for _, r in pts])
        hi = np.array([r["ler_round_hi"] for _, r in pts]) - y
        ax.errorbar(x, y, yerr=[lo, hi], color=SERIES[i], lw=2, marker="o", ms=8, capsize=0,
                    mec="white", mew=2, label=name)
    ax.set_yscale("log")
    ax.set_xlabel("physical error rate p (%)", color=INK)
    ax.set_ylabel("block logical error rate per SE round", color=INK)
    ax.set_title("[[150,30,10]] mitten code, X-basis memory, 2-AOD timing (8.83 ms/cycle)",
                 color=INK, fontsize=9, loc="left")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(RES / "exp1_idle.png")
    fig.savefig(RES / "exp1_idle.pdf")


def exp2():
    rows = load("exp2_heralds.jsonl")
    if not rows:
        return
    print("## Experiment 2 - heralded erasures and atom loss\n")
    print("| scenario | decoder | shots | fails (nonconv) | per-round LER [68% CI] |")
    print("|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['label']} | {r['mode']} | {r['shots']} | {r['fails']} ({r['nonconv']}) | "
              f"{r['ler_round']:.2e} [{r['ler_round_lo']:.1e}, {r['ler_round_hi']:.1e}] |")
    fig, ax = plt.subplots(figsize=(6.4, 4.0), dpi=160)
    style(ax)
    labels = list(dict.fromkeys(r["label"] for r in rows))
    modes = {"plain": (SERIES[0], "standard decoder (no heralds)"), "unaware": (SERIES[1], "herald-unaware"),
             "aware": (SERIES[2], "herald-aware")}
    seen = set()
    for r in rows:
        x = labels.index(r["label"]) + {"plain": 0, "unaware": -0.12, "aware": 0.12}[r["mode"]]
        col, name = modes[r["mode"]]
        lab = None if r["mode"] in seen else name
        if r["fails"] == 0:  # no failures: draw the 68% upper limit as a downward marker
            ax.plot([x], [r["ler_round_hi"]], marker="v", ms=9, color=col, mec="white", mew=1.5, ls="none", label=lab)
            ax.annotate("0 fails\n(upper limit)", (x, r["ler_round_hi"]), xytext=(8, -4),
                        textcoords="offset points", fontsize=7, color=INK2)
        else:
            y = r["ler_round"]
            ax.errorbar([x], [y], yerr=[[y - r["ler_round_lo"]], [r["ler_round_hi"] - y]], color=col,
                        marker="o", ms=8, mec="white", mew=2, lw=2, label=lab)
        seen.add(r["mode"])
    noloss = [r for r in load("exp1_idle.jsonl") if r["label"] == "paper" and r["basis"] == "X"
              and r["noise"]["p2"] == 0.002]
    if noloss and any(l.startswith("loss") for l in labels):
        xs = [i for i, l in enumerate(labels) if l.startswith("loss")]
        ax.hlines(noloss[0]["ler_round"], min(xs) - 0.3, max(xs) + 0.3, colors=INK2, linestyles=(0, (3, 3)), lw=1)
        ax.annotate("no loss, p=0.2%", (max(xs) + 0.3, noloss[0]["ler_round"]), xytext=(-2, -11),
                    textcoords="offset points", fontsize=7, color=INK2, ha="right")
    pretty = {"erase_f0": "no erasure\nconversion", "erase_f0.5": "50% of 2q error\n→ erasures",
              "erase_f0.9": "90% of 2q error\n→ erasures", "loss_cycle": "0.5% loss/cycle,\nheralded at cycle end",
              "loss_layer": "0.5% loss/cycle,\nheralded at once"}
    ax.set_xticks(range(len(labels)), [pretty.get(l, l) for l in labels], fontsize=7)
    ax.set_yscale("log")
    ax.set_ylabel("block logical error rate per SE round", color=INK)
    ax.set_title("[[150,30,10]], X-basis memory, 5 rounds", color=INK, fontsize=9, loc="left")
    ax.legend(frameon=False, fontsize=8, labelcolor=INK)
    fig.tight_layout()
    fig.savefig(RES / "exp2_heralds.png")
    fig.savefig(RES / "exp2_heralds.pdf")


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2"]
    if "1" in which:
        exp1()
    if "2" in which:
        exp2()
