"""Parallel memory-experiment runner: sample with Stim, decode with Relay-BP.

Each worker process builds the circuit and decoder once, then repeatedly
samples and decodes chunks. Results are appended as JSON lines.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

from .circuits import NoiseModel, load_code, memory_circuit
from .decode import dem_to_matrices, per_round, wilson

RELAY_OPTS = dict(gamma0=0.1, pre_iter=80, num_sets=100, set_max_iter=60,
                  gamma_dist_interval=(-0.24, 0.66), stop_nconv=1)

_W = {}


def _init(code_name, rounds, nm_dict, basis, mode="plain"):
    import relay_bp
    code = load_code(code_name)
    circ = memory_circuit(code, rounds, NoiseModel(**nm_dict), basis)
    _W["circ"], _W["mode"] = circ, mode
    if mode in ("aware", "unaware"):
        from .herald import HeraldDecoder
        _W["hdec"] = HeraldDecoder(circ, RELAY_OPTS, aware=(mode == "aware"))
        return
    m = dem_to_matrices(circ.detector_error_model())
    _W["m"] = m
    _W["dec"] = relay_bp.RelayDecoderF32(m.H.astype(np.uint8).tocsr(), error_priors=m.priors, **RELAY_OPTS)


def _work(args):
    seed, shots = args
    circ = _W["circ"]
    det, obs = circ.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
    if _W["mode"] in ("aware", "unaware"):
        pred, conv, _ = _W["hdec"].decode(det)
        fail = (pred != obs).any(1)
        return shots, int(fail.sum()), int((~conv).sum()), int((fail & ~conv).sum())
    m, dec = _W["m"], _W["dec"]
    res = dec.decode_detailed_batch(det.astype(np.uint8))
    E = np.array([r.decoding for r in res], dtype=np.uint8)
    conv = np.array([r.success for r in res])
    pred = (m.L @ E.T % 2).T.astype(bool)
    fail = (pred != obs).any(1)
    return shots, int(fail.sum()), int((~conv).sum()), int((fail & ~conv).sum())


def run_point(code_name: str, rounds: int, nm: NoiseModel, basis: str, *, label: str,
              max_shots: int, max_errors: int, out: Path, chunk: int = 20,
              procs: int | None = None, seed0: int = 0, time_limit_s: float = 1e9,
              mode: str = "plain") -> dict:
    procs = procs or os.cpu_count()
    t0 = time.time()
    shots = fails = nonconv = fail_nonconv = 0
    ctx = mp.get_context("spawn")
    with ctx.Pool(procs, initializer=_init, initargs=(code_name, rounds, asdict(nm), basis, mode)) as pool:
        jobs = ((seed0 * 10_000_000 + i, chunk) for i in range(10**9))
        for s, f, nc, fnc in pool.imap_unordered(_work, jobs):
            shots += s; fails += f; nonconv += nc; fail_nonconv += fnc
            if shots >= max_shots or fails >= max_errors or time.time() - t0 > time_limit_s:
                pool.terminate()
                break
    lo, hi = wilson(fails, shots)
    rec = dict(label=label, mode=mode, code=code_name, rounds=rounds, basis=basis, noise=asdict(nm),
               shots=shots, fails=fails, nonconv=nonconv, fail_nonconv=fail_nonconv,
               ler_shot=fails / shots, ler_shot_lo=lo, ler_shot_hi=hi,
               ler_round=per_round(fails / shots, rounds),
               ler_round_lo=per_round(lo, rounds), ler_round_hi=per_round(hi, rounds),
               seconds=time.time() - t0)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    return rec
