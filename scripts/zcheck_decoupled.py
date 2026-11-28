"""Is the idling penalty physical or a joint-decoding artefact?  usage: zcheck_decoupled.py [X|Z] [p]

Z-basis memory observables are flipped only by X-type data errors, which are
seen only by Z-check detectors. Pure dephasing adds only Z errors. Here we
decode Z-basis memory with the DEM restricted to Z-check detectors (columns
projected, merged), with and without Rb idling, and compare with the joint
decoding of experiment 1.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from naqec.circuits import NoiseModel, load_code, memory_circuit  # noqa: E402
from naqec.decode import per_round, wilson  # noqa: E402
from naqec.experiment import RELAY_OPTS  # noqa: E402

import multiprocessing as mp  # noqa: E402

CODE, ROUNDS = "[[150,30,10]]", 5
BASIS = sys.argv[1] if len(sys.argv) > 1 else "Z"
P = float(sys.argv[2]) if len(sys.argv) > 2 else 0.003
TAG = 0 if BASIS == "X" else 1  # detectors of the checks that see this basis' logical errors
T_LAYER_US = 8.83e3 / 24
SCEN = {"paper": dict(), "rb_readout": dict(t_layer_us=T_LAYER_US, t_meas_us=1000.0, T2_us=1.5e6)}
_W = {}


def restricted(circ):
    dem = circ.detector_error_model()
    coords = circ.get_detector_coordinates()
    keep = np.array([coords[i][2] == TAG for i in range(circ.num_detectors)])
    remap = -np.ones(circ.num_detectors, int)
    remap[keep] = np.arange(keep.sum())
    merged = {}
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = inst.args_copy()[0]
        dets = tuple(sorted(remap[t.val] for t in inst.targets_copy()
                            if t.is_relative_detector_id() and keep[t.val]))
        obs = tuple(sorted(t.val for t in inst.targets_copy() if t.is_logical_observable_id()))
        if not dets and not obs:
            continue
        q = merged.get((dets, obs), 0.0)
        merged[(dets, obs)] = q * (1 - p) + p * (1 - q)
    hr, hc, lr, lc, pri = [], [], [], [], []
    for j, ((d, o), p) in enumerate(merged.items()):
        hr += d; hc += [j] * len(d); lr += o; lc += [j] * len(o); pri.append(p)
    H = sp.csr_matrix((np.ones(len(hr), np.uint8), (hr, hc)), shape=(int(keep.sum()), len(pri)))
    L = sp.csc_matrix((np.ones(len(lr), np.uint8), (lr, lc)), shape=(circ.num_observables, len(pri)))
    return keep, H, L, np.clip(np.array(pri), 1e-12, 0.5 - 1e-6)


def _init(scen):
    import relay_bp
    circ = memory_circuit(load_code(CODE), ROUNDS, NoiseModel.paper(P, **SCEN[scen]), BASIS)
    keep, H, L, pri = restricted(circ)
    _W.update(circ=circ, keep=keep, L=L, dec=relay_bp.RelayDecoderF32(H, error_priors=pri, **RELAY_OPTS))


def _work(seed):
    det, obs = _W["circ"].compile_detector_sampler(seed=seed).sample(20, separate_observables=True)
    res = _W["dec"].decode_detailed_batch(np.ascontiguousarray(det[:, _W["keep"]].astype(np.uint8)))
    E = np.array([r.decoding for r in res], np.uint8)
    pred = (_W["L"] @ E.T % 2).T.astype(bool)
    return 20, int((pred != obs).any(1).sum())


if __name__ == "__main__":
    out = Path(__file__).resolve().parent.parent / "results" / "zcheck_decoupled.jsonl"
    for scen in SCEN:
        t0, shots, fails = time.time(), 0, 0
        with mp.get_context("spawn").Pool(10, initializer=_init, initargs=(scen,)) as pool:
            for s, f in pool.imap_unordered(_work, range(10**9)):
                shots += s; fails += f
                if fails >= 150 or shots >= 40000 or time.time() - t0 > 900:
                    pool.terminate()
                    break
        lo, hi = wilson(fails, shots)
        rec = dict(label=scen, basis=BASIS, decoding=f"{BASIS}-check detectors only", p=P, shots=shots, fails=fails,
                   ler_round=per_round(fails / shots, ROUNDS), ler_round_lo=per_round(lo, ROUNDS),
                   ler_round_hi=per_round(hi, ROUNDS), seconds=time.time() - t0)
        with open(out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        print(f"{scen:<11} {BASIS}, {BASIS}-check-only decoding p={P}: {fails}/{shots}, per-round LER {rec['ler_round']:.3e} "
              f"[{rec['ler_round_lo']:.2e},{rec['ler_round_hi']:.2e}] {rec['seconds']:.0f}s", flush=True)
