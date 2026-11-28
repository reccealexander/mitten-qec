"""Decoding a Stim DEM with Relay-BP (IBM relay-bp) or BP+OSD (ldpc).

The yarn telescoping decoder needs CUDA and Gurobi, so this project uses CPU
decoders instead. Absolute logical error rates are therefore somewhat worse
than the paper's; every comparison in this project uses the same decoder on
both sides, so ratios between noise models are what matter.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import stim


@dataclass
class DemMatrices:
    H: sp.csc_matrix  # detectors x mechanisms
    L: sp.csc_matrix  # observables x mechanisms
    priors: np.ndarray


def dem_to_matrices(dem: stim.DetectorErrorModel) -> DemMatrices:
    """One column per distinct (detectors, observables) symptom; merged priors."""
    merged: dict[tuple, float] = {}
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = inst.args_copy()[0]
        dets, obs = set(), set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= {t.val}
        if not dets and not obs:
            continue
        key = (tuple(sorted(dets)), tuple(sorted(obs)))
        q = merged.get(key, 0.0)
        merged[key] = q * (1 - p) + p * (1 - q)
    hr, hc, lr, lc, pri = [], [], [], [], []
    for col, ((dets, obs), p) in enumerate(merged.items()):
        hr += dets; hc += [col] * len(dets)
        lr += obs; lc += [col] * len(obs)
        pri.append(p)
    m = len(pri)
    H = sp.csc_matrix((np.ones(len(hr), np.uint8), (hr, hc)), shape=(dem.num_detectors, m))
    L = sp.csc_matrix((np.ones(len(lr), np.uint8), (lr, lc)), shape=(dem.num_observables, m))
    return DemMatrices(H, L, np.clip(np.array(pri), 1e-12, 0.5 - 1e-6))


class Decoder:
    """Wraps Relay-BP or BP+OSD; ``decode(dets) -> predicted observable flips``."""

    def __init__(self, mats: DemMatrices, kind: str = "relay", **kw):
        self.mats, self.kind = mats, kind
        if kind == "relay":
            import relay_bp
            opts = dict(gamma0=0.1, pre_iter=80, num_sets=60, set_max_iter=60,
                        gamma_dist_interval=(-0.24, 0.66), stop_nconv=5)
            opts.update(kw)
            dec = relay_bp.RelayDecoderF32(mats.H.astype(np.uint8), error_priors=mats.priors, **opts)
            self._runner = relay_bp.ObservableDecoderRunner(dec, mats.L.astype(np.uint8))
        elif kind == "bposd":
            from ldpc import BpOsdDecoder
            opts = dict(max_iter=200, bp_method="minimum_sum", ms_scaling_factor=0.625,
                        osd_method="osd_cs", osd_order=7)
            opts.update(kw)
            self._bposd = BpOsdDecoder(mats.H, error_channel=list(mats.priors), **opts)
        else:
            raise ValueError(kind)

    def decode(self, dets: np.ndarray, parallel: bool = False) -> np.ndarray:
        dets = np.ascontiguousarray(dets, dtype=np.uint8)
        if self.kind == "relay":
            return np.asarray(self._runner.decode_observables_batch(dets, parallel=parallel), dtype=np.uint8)
        L = self.mats.L
        out = np.zeros((dets.shape[0], L.shape[0]), np.uint8)
        for s in range(dets.shape[0]):
            e = self._bposd.decode(dets[s])
            out[s] = (L @ e) % 2
        return out


def wilson(k: int, n: int, z: float = 1.0) -> tuple[float, float]:
    """Wilson interval (z=1 -> ~68%)."""
    if n == 0:
        return 0.0, 1.0
    p = k / n
    den = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - h) / den, (c + h) / den


def per_round(p_shot: float, rounds: int) -> float:
    return 1 - (1 - p_shot) ** (1 / rounds) if p_shot < 1 else 1.0
