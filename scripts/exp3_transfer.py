"""Experiment 3 (step 1): idling penalty with the telescoping decoder and transfer to [[300,60,14]].

Usage: exp3_transfer.py PLAN   where PLAN is one of the keys below.
Idle condition = Rb hyperfine T2 = 1.5 s, transport-only idling with the
paper's 2-AOD SE-cycle time (Table XI) spread uniformly over the 24 layers.
"""
import json
import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from naqec.circuits import NoiseModel  # noqa: E402
from naqec.telescope_run import HARD_KILL_PAD_S, run_point_T  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "results" / "exp3_transfer.jsonl"
T_SE_MS = {"[[150,30,10]]": 8.83, "[[300,60,14]]": 10.98}


def idle(code, t2_s=1.5, weights=None):
    return dict(t_layer_us=T_SE_MS[code] * 1e3 / 24, T2_us=t2_s * 1e6, layer_time_weights=weights)


PLANS = {
    # (code, p, label, noise kwargs, rounds)
    "fit150": [("[[150,30,10]]", p, "paper", {}, 5) for p in (0.003, 0.0035, 0.004, 0.0045, 0.005)]
              + [("[[150,30,10]]", p, "rb_transport", idle("[[150,30,10]]"), 5) for p in (0.003, 0.004)],
    # CPU-feasible subset (no GPU): p <= 0.35%, where >95% of shots are accepted by the first CPU stage.
    "fit150_cpu": [("[[150,30,10]]", p, "rb_transport", idle("[[150,30,10]]"), 5) for p in (0.003, 0.00275)]
                  + [("[[150,30,10]]", p, "paper", {}, 5) for p in (0.003, 0.00325, 0.0035)],
    "rounds150": [("[[150,30,10]]", 0.004, lab, kw, r) for r in (3, 10)
                  for lab, kw in (("paper", {}), ("rb_transport", idle("[[150,30,10]]")))],
    "code300": [("[[300,60,14]]", p, "paper", {}, 5) for p in (0.0045, 0.005, 0.0055, 0.006, 0.0065)]
               + [("[[300,60,14]]", p, "rb_transport", idle("[[300,60,14]]"), 5) for p in (0.0045, 0.005)],
    "code300b": [("[[300,60,14]]", 0.004, "rb_transport", idle("[[300,60,14]]"), 5)],
    "code300hi": [("[[300,60,14]]", 0.006, "paper", {}, 5)],
    # Second held-out transfer point: behaves like idle-free p ~ 0.59%, inside the measured range.
    "code300c": [("[[300,60,14]]", 0.005, "rb_transport", idle("[[300,60,14]]"), 5)],
}

def run_one(plan, i, max_err, tlim):
    code, p, label, kw, rounds = PLANS[plan][i]
    r = run_point_T(code, rounds, NoiseModel.paper(p, **kw), "X", label=label, out=OUT,
                    max_shots=400_000, max_errors=max_err, time_limit_s=tlim, chunk=1000,
                    seed0=zlib.crc32(repr((code, p, label, rounds)).encode()) % 1000)
    print(f"{code} {label:<13} p={p:.4f}: {r['fails']}/{r['shots']} per-round {r['ler_round']:.3e} "
          f"[{r['ler_round_lo']:.2e},{r['ler_round_hi']:.2e}] stages {r['stages']} {r['seconds']:.0f}s",
          flush=True)


if __name__ == "__main__":
    import os
    import signal
    import subprocess
    plan = sys.argv[1]
    max_err = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    tlim = float(sys.argv[3]) if len(sys.argv) > 3 else 2400
    if "--one" in sys.argv:  # child: run a single point
        run_one(plan, int(sys.argv[sys.argv.index("--one") + 1]), max_err, tlim)
        sys.exit(0)
    done = set()
    if OUT.exists():
        for line in OUT.read_text().splitlines():
            r = json.loads(line)
            done.add((r["code"], r["noise"]["p2"], r["label"], r["rounds"]))
    # Parent: each point in its own process group with a hard timeout, so a hung
    # decoder pool cannot block the rest of the queue.
    for i, (code, p, label, kw, rounds) in enumerate(PLANS[plan]):
        if (code, p, label, rounds) in done:
            continue
        proc = subprocess.Popen([sys.executable, "-u", __file__, plan, str(max_err), str(tlim), "--one", str(i)],
                                start_new_session=True)
        try:
            proc.wait(timeout=tlim + HARD_KILL_PAD_S)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            print(f"{code} {label:<13} p={p:.4f}: TIMED OUT after {tlim + HARD_KILL_PAD_S:.0f}s, killed", flush=True)
        else:
            try:
                os.killpg(proc.pid, signal.SIGKILL)  # reap any leftover decoder workers
            except ProcessLookupError:
                pass
