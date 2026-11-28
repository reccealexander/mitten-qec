"""Experiment 2: herald-aware vs herald-unaware decoding on [[150,30,10]].

A. Erasure conversion (Yb-171 metastable qubits): two-qubit gate error
   p2 = 0.4% (other locations p = 0.1%), a fraction f of it converted into
   immediately heralded erasures. f = 0.5 is roughly the demonstrated value
   (Ma et al., Nature 622, 279 (2023)); f = 0.9 is the regime erasure-conversion
   proposals target.
B. Data-atom loss: the paper's model at p = 0.2% plus 0.5% loss per data atom
   per SE cycle (uniform over the 24 layers), detected either at the end of the
   cycle (location known, timing not) or immediately.
"""
import json
import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from naqec.circuits import NoiseModel  # noqa: E402
from naqec.experiment import run_point  # noqa: E402

CODE, ROUNDS = "[[150,30,10]]", 5
OUT = Path(__file__).resolve().parent.parent / "results" / "exp2_heralds.jsonl"
LOSS_LAYER = 0.005 / 24

PLAN = [
    # (label, noise kwargs, decoder mode)
    ("erase_f0", dict(p=0.001, p2=0.004), "plain"),
    ("erase_f0.5", dict(p=0.001, p2=0.004, erasure_frac=0.5), "aware"),
    ("erase_f0.5", dict(p=0.001, p2=0.004, erasure_frac=0.5), "unaware"),
    ("erase_f0.9", dict(p=0.001, p2=0.004, erasure_frac=0.9), "aware"),
    ("erase_f0.9", dict(p=0.001, p2=0.004, erasure_frac=0.9), "unaware"),
    ("loss_cycle", dict(p=0.002, p_loss_layer=LOSS_LAYER), "aware"),
    ("loss_cycle", dict(p=0.002, p_loss_layer=LOSS_LAYER), "unaware"),
    ("loss_layer", dict(p=0.002, p_loss_layer=LOSS_LAYER, loss_herald="layer"), "aware"),
]

if __name__ == "__main__":
    done = set()
    if OUT.exists():
        for line in OUT.read_text().splitlines():
            r = json.loads(line)
            done.add((r["label"], r["mode"]))
    for label, kw, mode in PLAN:
        if (label, mode) in done:
            continue
        kw = dict(kw)
        nm = NoiseModel.paper(kw.pop("p"), **kw)
        r = run_point(CODE, ROUNDS, nm, "X", label=label, mode=mode, max_shots=40_000,
                      max_errors=120, out=OUT, time_limit_s=1500, seed0=zlib.crc32(repr((label, mode)).encode()) % 1000)
        print(f"{label:<11} {mode:<8}: {r['fails']}/{r['shots']} fail (nonconv {r['nonconv']}), "
              f"per-round LER {r['ler_round']:.3e} [{r['ler_round_lo']:.2e},{r['ler_round_hi']:.2e}] "
              f"{r['seconds']:.0f}s", flush=True)
