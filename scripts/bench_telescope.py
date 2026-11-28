"""Benchmark the yarn telescoping decoder (CPU-only: S3 + Gurobi S4) on our circuits."""
import os, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from telescoping_decoder import TelescopeConfig, TelescopingDecoder
from naqec.circuits import NoiseModel, load_code, memory_circuit

def run(code, p, idle, shots, rounds=5, basis="X"):
    kw = dict(t_layer_us=float(sys.argv[5]) * 1e3 / 24, T2_us=1.5e6) if idle else {}
    circ = memory_circuit(load_code(code), rounds, NoiseModel.paper(p, **kw), basis)
    cfg = TelescopeConfig()
    cfg.s1.enabled = cfg.s2.enabled = False
    cfg.s4.license_file = os.path.expanduser("~/gurobi.lic")
    t = time.time()
    dec = TelescopingDecoder.from_stim_circuit(circ, init_basis=basis, config=cfg)
    tb = time.time() - t
    det, obs = circ.compile_detector_sampler(seed=7).sample(shots, separate_observables=True)
    t = time.time()
    with dec:
        res = dec.decode(det.astype(np.uint8), true_obs=obs.astype(np.uint8))
    dt = time.time() - t
    print(f"{code} p={p} idle={idle}: build {tb:.0f}s, decode {dt:.0f}s ({shots/dt:.1f} shots/s), "
          f"LE {int(res.le.sum())}/{shots}, stages {res.counts_by_stage()}", flush=True)

if __name__ == "__main__":
    run(sys.argv[1], float(sys.argv[2]), sys.argv[3] == "1", int(sys.argv[4]))
