"""Experiment 1: mitten [[150,30,10]] memory with neutral-atom idling added.

Timing: 2-AOD transport time from Table XI (8.83 ms per SE cycle) split evenly
over the 24 entangling layers. Coherence: Rb hyperfine T2 = 1.5 s (Bluvstein et
al., arXiv:2112.03923) and Cs hyperfine T2 = 12.6 s (Manetsch et al.,
arXiv:2403.12021). Readout: 1 ms of data idling per check round when enabled
(the paper's cycle times exclude measurement).
"""
import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from naqec.circuits import NoiseModel  # noqa: E402
from naqec.experiment import run_point  # noqa: E402

CODE, ROUNDS = "[[150,30,10]]", 5
T_LAYER_US = 8.83e3 / 24
SCEN = {
    "paper": dict(),
    "rb_transport": dict(t_layer_us=T_LAYER_US, T2_us=1.5e6),
    "rb_readout": dict(t_layer_us=T_LAYER_US, t_meas_us=1000.0, T2_us=1.5e6),
    "cs_readout": dict(t_layer_us=T_LAYER_US, t_meas_us=1000.0, T2_us=12.6e6),
}
OUT = Path(__file__).resolve().parent.parent / "results" / "exp1_idle.jsonl"

PLAN = (
    [(s, 0.003, "X") for s in SCEN]
    + [(s, 0.003, "Z") for s in ("paper", "rb_readout")]
    + [(s, 0.002, "X") for s in SCEN]
    + [("paper", p, "X") for p in (0.0025, 0.0035, 0.004)]
)

if __name__ == "__main__":
    done = set()
    if OUT.exists():
        import json
        for line in OUT.read_text().splitlines():
            r = json.loads(line)
            done.add((r["label"], r["noise"]["p2"], r["basis"]))
    for scen, p, basis in PLAN:
        if (scen, p, basis) in done:
            continue
        nm = NoiseModel.paper(p, **SCEN[scen])
        r = run_point(CODE, ROUNDS, nm, basis, label=scen, max_shots=40_000, max_errors=150,
                      out=OUT, time_limit_s=1500, seed0=zlib.crc32(repr((scen, p, basis)).encode()) % 1000)
        print(f"{scen:<13} p={p:.4f} {basis}: {r['fails']}/{r['shots']} fail "
              f"(nonconv {r['nonconv']}), per-round LER {r['ler_round']:.3e} "
              f"[{r['ler_round_lo']:.2e},{r['ler_round_hi']:.2e}] {r['seconds']:.0f}s", flush=True)
