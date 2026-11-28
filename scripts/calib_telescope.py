import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from naqec.circuits import NoiseModel
from naqec.telescope_run import run_point_T
OUT = Path(__file__).resolve().parent.parent / "results" / "calib_telescope.jsonl"
for code, p in [("[[150,30,10]]", 0.004), ("[[150,30,10]]", 0.005), ("[[300,60,14]]", 0.005), ("[[300,60,14]]", 0.006)]:
    r = run_point_T(code, 5, NoiseModel.paper(p), "X", label="paper", out=OUT, max_shots=40000,
                    max_errors=40, time_limit_s=150)
    print(f"{code} p={p}: {r['fails']}/{r['shots']} per-round {r['ler_round']:.2e} {r['stages']} {r['seconds']:.0f}s", flush=True)
