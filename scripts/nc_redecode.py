"""Re-decode the telescoping decoder's uncertified (NC) shots with a long-budget IP.

The telescoping decoder scores an NC shot against the all-zero correction. Here
each saved NC shot is solved as the most-likely-error integer program on the
full DEM of its circuit:  min sum_j w_j x_j  s.t.  H x = s (mod 2),
w_j = log((1-p_j)/p_j), with Gurobi (all threads, TIME_LIMIT_S per shot). If the
solver proves optimality the shot is "ip_optimal"; if it times out with an
incumbent it is "ip_incumbent" (best found, not certified); otherwise
"unsolved" and it stays scored against the zero correction.
Usage: nc_redecode.py NC_DIR OUT_JSONL [time_limit_s]
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from naqec.circuits import NoiseModel, load_code, memory_circuit  # noqa: E402
from naqec.decode import dem_to_matrices  # noqa: E402
from exp3_transfer import PLANS  # noqa: E402

TAG = re.compile(r"(?P<label>.+)_(?P<code>\d+-\d+-\d+)_p(?P<p>[0-9.e-]+)_r(?P<r>\d+)_s(?P<seed>\d+)_c(?P<chunk>\d+)\.npz")


def noise_kwargs(code, p, label, rounds):
    for plan in PLANS.values():
        for c, pp, lab, kw, r in plan:
            if c == code and abs(pp - p) < 1e-12 and lab == label and r == rounds:
                return kw
    raise KeyError((code, p, label, rounds))


_cache = {}


def matrices(code, p, label, rounds):
    key = (code, p, label, rounds)
    if key not in _cache:
        circ = memory_circuit(load_code(code), rounds, NoiseModel.paper(p, **noise_kwargs(*key)), "X")
        m = dem_to_matrices(circ.detector_error_model())
        _cache[key] = (m.H.tocsr(), m.L.tocsr(), np.log((1 - m.priors) / m.priors))
    return _cache[key]


def solve(H, w, syndrome, time_limit):
    import gurobipy as gp
    from gurobipy import GRB
    m_rows, n = H.shape
    with gp.Env(params={"OutputFlag": 0}) as env, gp.Model(env=env) as mdl:
        x = mdl.addMVar(n, vtype=GRB.BINARY)
        k = mdl.addMVar(m_rows, vtype=GRB.INTEGER, lb=0, ub=np.asarray(H.sum(1)).ravel() // 2 + 1)
        mdl.addConstr(H @ x - 2 * k == syndrome.astype(float))
        mdl.setObjective(w @ x, GRB.MINIMIZE)
        mdl.Params.TimeLimit = time_limit
        mdl.Params.MIPFocus = 1
        mdl.optimize()
        status = {GRB.OPTIMAL: "ip_optimal", GRB.TIME_LIMIT: "time_limit"}.get(mdl.Status, f"status_{mdl.Status}")
        if mdl.SolCount == 0:
            return None, "unsolved", None
        gap = mdl.MIPGap if mdl.IsMIP else 0.0
        return np.round(x.X).astype(np.uint8), ("ip_optimal" if status == "ip_optimal" else "ip_incumbent"), gap


if __name__ == "__main__":
    nc_dir, out = Path(sys.argv[1]), Path(sys.argv[2])
    tlim = float(sys.argv[3]) if len(sys.argv) > 3 else 1800
    done = set()
    if out.exists():
        done = {(json.loads(l)["file"], json.loads(l)["row"]) for l in out.read_text().splitlines()}
    for f in sorted(nc_dir.glob("*.npz")):
        mt = TAG.match(f.name)
        if not mt:
            continue
        code = "[[" + mt["code"].replace("-", ",") + "]]"
        p, label, rounds = float(mt["p"]), mt["label"], int(mt["r"])
        d = np.load(f)
        H, L, w = matrices(code, p, label, rounds)
        for row in range(d["det"].shape[0]):
            if (f.name, row) in done:
                continue
            t0 = time.time()
            x, status, gap = solve(H, w, d["det"][row], tlim)
            fail = bool(d["obs"][row].any()) if x is None else bool(((L @ x) % 2 != d["obs"][row]).any())
            rec = dict(file=f.name, row=row, code=code, p=p, label=label, rounds=rounds,
                       shot_index=int(d["shot_index"][row]), status=status, gap=gap, fail=fail,
                       seconds=round(time.time() - t0, 1), time_limit=tlim)
            with open(out, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            print(f"{f.name} row {row}: {status} gap={gap} fail={fail} {rec['seconds']}s", flush=True)
