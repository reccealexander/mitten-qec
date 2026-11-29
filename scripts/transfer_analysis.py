"""Step 1 analysis: fit kappa on [[150,30,10]], freeze it, predict the [[300,60,14]] idling penalty.

Rule under test:  LER_idle(p) = LER_paper(p + kappa * q_cycle),
q_cycle = (1 - exp(-T_SE / T2)) / 2  (per-cycle dephasing of a data atom).

For each decoder, the idle-free curve of each code is a quadratic fit of
log(LER_round) vs log(p) to that code's own idle-free points. kappa is fitted on
[[150,30,10]] only (mean over its idle points), then frozen and applied to
[[300,60,14]] with that code's own cycle time. Uncertainty: parametric bootstrap
over every binomial count (Jeffreys draw when a point has zero failures).
Only the full (GPU-stage) telescoping configuration is used, so one decoder
configuration enters the fit. Usage: transfer_analysis.py [decoder]   decoder in {telescoping, relay}
"""
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
T_SE_MS = {"[[150,30,10]]": 8.83, "[[300,60,14]]": 10.98}
T2_S = 1.5
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
RNG = np.random.default_rng(20261128)
NBOOT = 2000


def q_cycle(code):
    return (1 - math.exp(-T_SE_MS[code] / 1e3 / T2_S)) / 2


def load_points(decoder):
    """{(code, label, p): [shots, fails, rounds]} pooled over repeated runs."""
    pts = defaultdict(lambda: [0, 0, None])
    if decoder == "relay":
        files, keep = ["exp1_idle.jsonl"], lambda r: r["basis"] == "X" and r["label"] in ("paper", "rb_transport")
    else:
        files, keep = ["exp3_transfer.jsonl", "exp3_transfer_gpu.jsonl"], \
            lambda r: r.get("decoder", "") == "telescoping-gpu" and r["rounds"] == 5 and \
            (r["label"] in ("paper", "rb_transport") or (r["label"] == "T2=1.5s"))
    for f in files:
        p = RES / f
        if not p.exists():
            continue
        for line in p.read_text().splitlines():
            r = json.loads(line)
            if not keep(r) or r.get("code", "[[150,30,10]]") not in T_SE_MS:
                continue
            nm = r["noise"]
            if r["label"] == "T2=1.5s" and nm.get("layer_time_weights") is not None:
                continue
            label = "paper" if r["label"] == "paper" else "idle"
            k = (r.get("code", "[[150,30,10]]"), label, nm["p2"])
            pts[k][0] += r["shots"]; pts[k][1] += r["fails"]; pts[k][2] = r["rounds"]
    return dict(pts)


def per_round(f, r):
    return 1 - (1 - np.clip(f, 0, 1 - 1e-12)) ** (1 / r)


def draw(shots, fails, rounds, boot):
    if not boot:
        f = fails / shots if fails else 0.5 / shots
    elif fails == 0:
        f = RNG.beta(0.5, shots + 0.5)
    else:
        f = RNG.binomial(shots, fails / shots) / shots
        f = max(f, 0.5 / shots)
    return per_round(f, rounds)


def fit_curve(ps, lers):
    lp, ll = np.log(ps), np.log(lers)
    deg = 2 if len(ps) >= 4 else 1
    return np.polyfit(lp, ll, deg)


def curve(coef, p):
    return np.exp(np.polyval(coef, np.log(p)))


def invert(coef, ler, lo, hi):
    grid = np.linspace(np.log(lo), np.log(hi), 4000)
    vals = np.polyval(coef, grid)
    i = np.argmin(np.abs(vals - math.log(ler)))
    return float(np.exp(grid[i])), (i == 0 or i == len(grid) - 1)


def one_realisation(pts, boot):
    out = {}
    for code in T_SE_MS:
        pp = sorted(p for (c, l, p) in pts if c == code and l == "paper")
        if len(pp) < 2:
            continue
        lers = [draw(*pts[(code, "paper", p)], boot) for p in pp]
        out[code] = dict(coef=fit_curve(np.array(pp), np.array(lers)), prange=(min(pp), max(pp)))
    c150 = "[[150,30,10]]"
    if c150 not in out:
        return None
    kap = []
    for (c, l, p) in pts:
        if c == c150 and l == "idle":
            ler = draw(*pts[(c, l, p)], boot)
            pe, _ = invert(out[c150]["coef"], ler, p * 0.5, p * 3)
            kap.append((pe - p) / q_cycle(c150))
    if not kap:
        return None
    out["kappa"] = float(np.mean(kap))
    c300 = "[[300,60,14]]"
    if c300 in out:  # direct fit on the larger code, reported only as a check of the transfer
        k3 = []
        for (c, l, p) in pts:
            if c == c300 and l == "idle":
                ler = draw(*pts[(c, l, p)], boot)
                pe, _ = invert(out[c300]["coef"], ler, p * 0.5, p * 3)
                k3.append((pe - p) / q_cycle(c300))
        if k3:
            out["kappa300"] = float(np.mean(k3))
    return out


def main(decoder):
    pts = load_points(decoder)
    if not pts:
        print("no data for", decoder); return
    base = one_realisation(pts, boot=False)
    boots = [b for b in (one_realisation(pts, boot=True) for _ in range(NBOOT)) if b]
    kap = np.array([b["kappa"] for b in boots])
    print(f"decoder={decoder}: kappa = {base['kappa']:.3f}  (68%: {np.percentile(kap,16):.3f}-{np.percentile(kap,84):.3f})")
    k3 = np.array([b["kappa300"] for b in boots if "kappa300" in b])
    if "kappa300" in base:
        print(f"  check: kappa fitted directly on [[300,60,14]] = {base['kappa300']:.3f} "
              f"(68%: {np.percentile(k3,16):.3f}-{np.percentile(k3,84):.3f}) — not used for the prediction")

    c300 = "[[300,60,14]]"
    rows = []
    for (c, l, p) in sorted(pts):
        s, f, r = pts[(c, l, p)]
        meas = per_round(f / s, r) if f else float("nan")
        lo = per_round(max(0, _wilson(f, s)[0]), r); hi = per_round(_wilson(f, s)[1], r)
        rec = dict(code=c, label=l, p=p, shots=s, fails=f, ler=meas, lo=lo, hi=hi)
        if c == c300 and l == "idle" and c300 in base:
            pred = [curve(b[c300]["coef"], p + b["kappa"] * q_cycle(c300)) for b in boots if c300 in b]
            paper_b = [curve(b[c300]["coef"], p) for b in boots if c300 in b]
            ratio_pred = np.array(pred) / np.array(paper_b)
            rec.update(pred=float(np.median(pred)), pred_lo=float(np.percentile(pred, 16)),
                       pred_hi=float(np.percentile(pred, 84)),
                       ratio_pred=float(np.median(ratio_pred)),
                       ratio_pred_lo=float(np.percentile(ratio_pred, 16)),
                       ratio_pred_hi=float(np.percentile(ratio_pred, 84)),
                       ratio_meas=meas / float(curve(base[c300]["coef"], p)),
                       extrapolated=(p + base["kappa"] * q_cycle(c300)) > base[c300]["prange"][1])
        rows.append(rec)
    for r in rows:
        line = f"{r['code']} {r['label']:<5} p={r['p']:.4%} {r['fails']}/{r['shots']} LER/round {r['ler']:.3e} [{r['lo']:.2e},{r['hi']:.2e}]"
        if "pred" in r:
            line += (f" | predicted {r['pred']:.3e} [{r['pred_lo']:.2e},{r['pred_hi']:.2e}]"
                     f" ratio meas {r['ratio_meas']:.2f} vs pred {r['ratio_pred']:.2f} [{r['ratio_pred_lo']:.2f},{r['ratio_pred_hi']:.2f}]"
                     + (" (prediction extrapolates paper curve)" if r["extrapolated"] else ""))
        print(line)
    (RES / f"transfer_{decoder}.json").write_text(json.dumps(dict(kappa=base["kappa"],
        kappa_lo=float(np.percentile(kap, 16)), kappa_hi=float(np.percentile(kap, 84)),
        kappa300=base.get("kappa300"), kappa300_lo=float(np.percentile(k3, 16)) if len(k3) else None,
        kappa300_hi=float(np.percentile(k3, 84)) if len(k3) else None, rows=rows), indent=1))
    plot(decoder, pts, base, boots, rows)


def _wilson(k, n, z=1.0):
    if n == 0:
        return 0.0, 1.0
    p = k / n; den = 1 + z * z / n; c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / den, (c + h) / den


def plot(decoder, pts, base, boots, rows):
    """Left: kappa fitted on [[150,30,10]] (idle-free fit shifted by kappa*q, 68% band).
    Right: the same kappa frozen and applied to the [[300,60,14]] idle-free fit, against held-out
    direct simulations with idling. Bands resample every binomial count (so they carry the
    uncertainty of kappa and of each code's idle-free fit); the shifted fit is drawn only where
    it stays inside the measured idle-free range (no extrapolation)."""
    codes = [c for c in T_SE_MS if c in base]
    fig, axes = plt.subplots(1, len(codes), figsize=(5.6 * len(codes), 4.4), dpi=160, squeeze=False, sharey=True)
    ymin, ymax = np.inf, -np.inf
    for ax, code in zip(axes[0], codes):
        ax.grid(True, color=GRID, lw=0.8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        pr = base[code]["prange"]
        kq = base["kappa"] * q_cycle(code)
        # Idle-free fit: solid over the measured range, dashed where extrapolated below it.
        grid = np.linspace(pr[0], pr[1], 200)
        ax.plot(grid * 100, curve(base[code]["coef"], grid), color=SERIES[0], lw=1.2, alpha=0.7,
                label="idle-free fit (quadratic in log–log)")
        ext = np.linspace(pr[0] - kq, pr[0], 40)
        ax.plot(ext * 100, curve(base[code]["coef"], ext), color=SERIES[0], lw=1.2, alpha=0.7, ls=(0, (2, 2)))
        # Shifted fit = idling curve: fitted (left) or predicted with frozen kappa (right).
        fitted = code == "[[150,30,10]]"
        lab = ("fitted idling curve: idle-free fit shifted by κ·q (68% band)" if fitted
               else "predicted idling curve: frozen κ (68% band)")
        # Drawn only where p + kappa*q stays inside the measured idle-free range (no extrapolation).
        gp = np.linspace(pr[0] - kq, pr[1] - kq, 100)
        preds = np.array([curve(b[code]["coef"], gp + b["kappa"] * q_cycle(code)) for b in boots if code in b])
        band_lo, band_hi = np.percentile(preds, 16, 0), np.percentile(preds, 84, 0)
        ax.fill_between(gp * 100, band_lo, band_hi, color=SERIES[2], alpha=0.25, lw=0, label=lab)
        ax.plot(gp * 100, np.median(preds, 0), color=SERIES[2], lw=2)
        ymin, ymax = min(ymin, band_lo.min()), max(ymax, band_hi.max())
        for lab_, col, name in (("paper", SERIES[0], "no idling (simulated)"), ("idle", SERIES[1], "Rb T₂ = 1.5 s idling (simulated)")):
            rr = [r for r in rows if r["code"] == code and r["label"] == lab_ and r["fails"] > 0]
            if rr:
                x = np.array([r["p"] for r in rr]) * 100; y = np.array([r["ler"] for r in rr])
                ax.errorbar(x, y, yerr=[y - np.array([r["lo"] for r in rr]), np.array([r["hi"] for r in rr]) - y],
                            color=col, marker="o", ms=5, mec="white", mew=1, lw=0, elinewidth=1.6, capsize=3,
                            label=name, zorder=5)
                ymin, ymax = min(ymin, min(r["lo"] for r in rr)), max(ymax, max(r["hi"] for r in rr))
        for r in rows:
            if r["code"] == code and r["label"] == "idle" and "pred" in r:
                ax.annotate(f"simulated / predicted = {r['ler'] / r['pred']:.2f}", (r["p"] * 100, r["ler"]),
                            xytext=(9, -13), textcoords="offset points", fontsize=7.5, color=INK2)
        ax.set_yscale("log")
        ax.set_xlabel("physical error rate p (%)", color=INK)
        t = f"{code}, T_SE = {T_SE_MS[code]} ms (2-AOD), Δp = κ·q = {kq * 100:.3f} pp\n"
        t += (f"κ fitted here: {base['kappa']:.3f}" if fitted else "κ frozen from [[150,30,10]]" + (
            f"; fitted directly on this code as a check: {base['kappa300']:.3f}" if "kappa300" in base else ""))
        ax.set_title(t, fontsize=8.5, loc="left", color=INK)
        ax.legend(frameon=False, fontsize=7, loc="lower right")
    axes[0][0].set_ylabel("block logical error rate per SE round", color=INK)
    for ax in axes[0]:
        ax.set_ylim(ymin / 2.5, ymax * 2.5)
    fig.suptitle(f"decoder: {decoder} — bands: parametric bootstrap over all binomial counts (κ and both idle-free fits);"
                 " 68% Wilson error bars, mostly smaller than the markers", fontsize=7.5, x=0.01, ha="left", color=INK2)
    fig.tight_layout()
    fig.savefig(RES / f"fig_transfer_{decoder}.png"); fig.savefig(RES / f"fig_transfer_{decoder}.pdf")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "telescoping")
