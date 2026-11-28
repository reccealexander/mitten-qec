"""Experiment 4 (step 2): coherence sweep, schedule-time redistribution, and round count.

All on [[150,30,10]], X basis, telescoping decoder (CPU), at one operating point P0.
In a pure-dephasing idle model the cycle time T and T2 enter only through T/T2,
so the T x T2 grid reduces to a sweep of the per-cycle dephasing q_cycle; the
sweep below uses the 2-AOD cycle time (8.83 ms) and varies T2.
Usage: exp4_hardware.py PLAN [P0]
"""
import json
import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from naqec.circuits import NoiseModel  # noqa: E402
from naqec.telescope_run import run_point_T  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "results" / "exp4_hardware.jsonl"
CODE, T_SE_MS = "[[150,30,10]]", 8.83
P0 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.004
T_LAYER = T_SE_MS * 1e3 / 24

# Relative transport time before each of the 12 layers of a check round.
# Layers 0-5 move check blocks between D1-D4; layers 6-11 move them onto D5.
PROFILES = {
    "uniform": None,
    "front": (12,) + (0,) * 11,             # all transport before the first pulse of each round
    "back": (0,) * 11 + (12,),              # all transport before the last pulse
    "d5_heavy": (1,) * 6 + (3,) * 6,        # moves onto D5 take 3x longer
    "d14_heavy": (3,) * 6 + (1,) * 6,
}

PLANS = {
    "t2sweep": [(f"T2={t2}s", dict(t_layer_us=T_LAYER, T2_us=t2 * 1e6), 5) for t2 in (0.75, 3.0, 6.0, 12.6)],
    "profiles": [(f"profile={k}", dict(t_layer_us=T_LAYER, T2_us=1.5e6, layer_time_weights=w), 5)
                 for k, w in PROFILES.items() if k != "uniform"],
    "rounds": [(lab, kw, r) for r in (3, 10) for lab, kw in
               (("paper", {}), ("T2=1.5s", dict(t_layer_us=T_LAYER, T2_us=1.5e6)))],
}

if __name__ == "__main__":
    plan = sys.argv[1]
    done = set()
    if OUT.exists():
        for line in OUT.read_text().splitlines():
            r = json.loads(line)
            done.add((r["label"], r["noise"]["p2"], r["rounds"]))
    for label, kw, rounds in PLANS[plan]:
        if (label, P0, rounds) in done:
            continue
        r = run_point_T(CODE, rounds, NoiseModel.paper(P0, **kw), "X", label=label, out=OUT,
                        max_shots=400_000, max_errors=60, time_limit_s=2700, chunk=1000,
                        seed0=zlib.crc32(repr((label, P0, rounds)).encode()) % 1000, extra=dict(plan=plan))
        print(f"{plan:<8} {label:<18} p={P0} r={rounds}: {r['fails']}/{r['shots']} per-round "
              f"{r['ler_round']:.3e} [{r['ler_round_lo']:.2e},{r['ler_round_hi']:.2e}] "
              f"stages {r['stages']} {r['seconds']:.0f}s", flush=True)
