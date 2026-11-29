"""Memory experiments decoded with the yarn telescoping decoder (S3 + Gurobi S4 on CPU; S1/S2 on GPU with NAQEC_GPU=1).

The decoder parallelises its CPU stages internally, so shots are sampled in
chunks and passed to ``decode`` one chunk at a time. Stage acceptance counts
are recorded so that fallback usage (S3B, S3C, S4, uncertified) can be reported.
"""
from __future__ import annotations

import json
import os
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

from .circuits import NoiseModel, load_code, memory_circuit
from .decode import per_round, wilson

try:  # Optional local progress checkpoints (observational; not part of the published code).
    from .checkpoint import DecoderCheckpoints
except ModuleNotFoundError as exc:
    if exc.name != f"{__package__}.checkpoint":
        raise
    DecoderCheckpoints = None


def use_gpu() -> bool:
    """GPU stages S1/S2 only when NAQEC_GPU=1 (e.g. on the DGX Spark)."""
    return os.environ.get("NAQEC_GPU") == "1"


def make_config():
    from telescoping_decoder import TelescopeConfig
    cfg = TelescopeConfig()
    if not use_gpu():
        cfg.s1.enabled = cfg.s2.enabled = False      # CPU-only: S3 + S4
    cfg.s4.license_file = os.path.expanduser("~/gurobi.lic")
    # Optional shorter online IP budget; uncertified shots are re-decoded offline (scripts/nc_redecode.py).
    if os.environ.get("NAQEC_S4_SUB"):
        cfg.s4.time_limit_subdem_s = float(os.environ["NAQEC_S4_SUB"])
    if os.environ.get("NAQEC_S4_FULL"):
        cfg.s4.full_time_limit_s = float(os.environ["NAQEC_S4_FULL"])
    return cfg


# Callers that run each point in a child process hard-kill it at time_limit_s + HARD_KILL_PAD_S
# (scripts/exp3_transfer.py). A chunk is not started if, judging by the last chunk's duration,
# it would still be running at that deadline (minus GUARD_MARGIN_S), since it would be lost.
HARD_KILL_PAD_S = 1800
GUARD_MARGIN_S = 60


def run_point_T(code_name: str, rounds: int, nm: NoiseModel, basis: str, *, label: str, out: Path,
                max_shots: int, max_errors: int, time_limit_s: float, chunk: int = 4000,
                seed0: int = 0, extra: dict | None = None) -> dict:
    from telescoping_decoder import TelescopingDecoder
    t_entry = time.time()  # includes decoder setup, to track the caller's hard-kill clock more closely
    deadline_s = time_limit_s + HARD_KILL_PAD_S - GUARD_MARGIN_S
    last_chunk_s = 0.0
    chunk = min(int(os.environ.get("NAQEC_CHUNK", chunk)), 20000)
    circ = memory_circuit(load_code(code_name), rounds, nm, basis)
    dec = TelescopingDecoder.from_stim_circuit(circ, init_basis=basis, config=make_config())
    t0 = time.time()
    shots = fails = n_nc = fails_nc = 0
    stages: dict[str, int] = {}
    i = 0
    with dec:
        while shots < max_shots and fails < max_errors and time.time() - t0 < time_limit_s:
            if time.time() - t_entry + last_chunk_s > deadline_s:
                print(f"[run_point_T] not starting chunk {i}: last chunk took {last_chunk_s:.0f}s, "
                      f"would pass the {time_limit_s + HARD_KILL_PAD_S:.0f}s hard-kill deadline", flush=True)
                break
            t_chunk = time.time()
            n = min(chunk, max_shots - shots)
            det, obs = circ.compile_detector_sampler(seed=seed0 * 100_000 + i).sample(n, separate_observables=True)
            checkpoints = DecoderCheckpoints().install() if DecoderCheckpoints else None
            try:
                res = dec.decode(det.astype(np.uint8), true_obs=obs.astype(np.uint8),
                                 shot_ids=np.arange(shots, shots + n, dtype=np.uint64))
            finally:
                if checkpoints:
                    checkpoints.close()
            # Save uncertified (NC) shots so they can be re-decoded offline with a longer IP budget.
            nc = np.flatnonzero(res.stage == 0)
            if nc.size:
                nc_dir = out.parent / "nc_shots"
                nc_dir.mkdir(exist_ok=True)
                tag = f"{label}_{code_name.strip('[]').replace(',', '-')}_p{nm.p2}_r{rounds}_s{seed0}_c{i}"
                np.savez_compressed(nc_dir / f"{tag}.npz", det=det[nc].astype(np.uint8),
                                    obs=obs[nc].astype(np.uint8), shot_index=shots + nc)
                n_nc += int(nc.size)
                fails_nc += int(res.le[nc].sum())
            shots += n
            fails += int(res.le.sum())
            for k, v in res.counts_by_stage().items():
                stages[k] = stages.get(k, 0) + int(v)
            i += 1
            last_chunk_s = time.time() - t_chunk
            # Cumulative progress record after every chunk, so a killed point still leaves data.
            prog = dict(label=label, code=code_name, rounds=rounds, basis=basis, p2=nm.p2, shots=shots,
                        fails=fails, stages=stages, seconds=time.time() - t0, seed0=seed0, chunk=chunk,
                        decoder="telescoping-gpu" if use_gpu() else "telescoping-cpu",
                        noise=asdict(nm), **(extra or {}))
            with open(out.with_suffix(".progress.jsonl"), "a") as fh:
                fh.write(json.dumps(prog) + "\n")
    lo, hi = wilson(fails, shots)
    rec = dict(label=label, decoder="telescoping-gpu" if use_gpu() else "telescoping-cpu", code=code_name, rounds=rounds, basis=basis,
               noise=asdict(nm), shots=shots, fails=fails, stages=stages,
               ler_shot=fails / shots, ler_shot_lo=lo, ler_shot_hi=hi,
               ler_round=per_round(fails / shots, rounds), ler_round_lo=per_round(lo, rounds),
               ler_round_hi=per_round(hi, rounds), seconds=time.time() - t0, seed0=seed0, chunk=chunk,
               n_nc=n_nc, fails_nc=fails_nc,
               s4_limits_s=(make_config().s4.time_limit_subdem_s, make_config().s4.full_time_limit_s),
               **(extra or {}))
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    return rec
