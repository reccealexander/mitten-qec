"""Experiment 4 (step 2) with Relay-BP: coherence sweep, schedule-time redistribution, round count.

[[150,30,10]], X basis, p = 0.3%, 2-AOD cycle time (8.83 ms). Reference points at
5 rounds (no idling; T2 = 1.5 s uniform) come from experiment 1 (same decoder,
same circuits). In the pure-dephasing model T_SE and T2 enter only via T_SE/T2,
so the T2 sweep at fixed T_SE spans the same q_cycle values as a T_SE sweep.
Usage: exp4_relay.py PLAN [PLAN ...]
"""
import json
import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from naqec.circuits import NoiseModel  # noqa: E402
from naqec.experiment import run_point  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "results" / "exp4_relay.jsonl"
CODE, P0, T_SE_MS = "[[150,30,10]]", 0.003, 8.83
T_LAYER = T_SE_MS * 1e3 / 24
PROFILES = {  # relative transport time before each of the 12 layers of a check round
    "front": (12,) + (0,) * 11,
    "back": (0,) * 11 + (12,),
    "d5_heavy": (1,) * 6 + (3,) * 6,   # layers 6-11 move check blocks onto D5
    "d14_heavy": (3,) * 6 + (1,) * 6,
}
PLANS = {
    "t2sweep": [(f"T2={t2}s", dict(t_layer_us=T_LAYER, T2_us=t2 * 1e6), 5) for t2 in (0.75, 3.0, 6.0, 12.6)],
    "profiles": [(f"profile={k}", dict(t_layer_us=T_LAYER, T2_us=1.5e6, layer_time_weights=w), 5)
                 for k, w in PROFILES.items()],
    "rounds": [(lab, kw, r) for r in (3, 10) for lab, kw in
               (("paper", {}), ("T2=1.5s", dict(t_layer_us=T_LAYER, T2_us=1.5e6)))],
}

if __name__ == "__main__":
    done = set()
    if OUT.exists():
        for line in OUT.read_text().splitlines():
            r = json.loads(line)
            done.add((r["label"], r["rounds"]))
    for plan in sys.argv[1:]:
        for label, kw, rounds in PLANS[plan]:
            if (label, rounds) in done:
                continue
            seed = zlib.crc32(repr((plan, label, rounds)).encode()) % 1000
            r = run_point(CODE, rounds, NoiseModel.paper(P0, **kw), "X", label=label, max_shots=40_000,
                          max_errors=150, out=OUT, time_limit_s=1500, seed0=seed)
            # record plan and seed alongside the point
            lines = OUT.read_text().splitlines()
            rec = json.loads(lines[-1]); rec.update(plan=plan, seed0=seed, decoder="relay-bp")
            lines[-1] = json.dumps(rec); OUT.write_text("\n".join(lines) + "\n")
            print(f"{plan:<8} {label:<18} r={rounds}: {r['fails']}/{r['shots']} (nonconv {r['nonconv']}) "
                  f"per-round {r['ler_round']:.3e} [{r['ler_round_lo']:.2e},{r['ler_round_hi']:.2e}] "
                  f"{r['seconds']:.0f}s", flush=True)
