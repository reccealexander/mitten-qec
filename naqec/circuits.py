"""Stim memory circuits for the mitten codes, built from the yarn schedule files.

The circuit follows `hook_free_SE_cycle_schedule.json`: each syndrome-extraction
(SE) cycle is an X-check round (12 layers) followed by a Z-check round (12
layers). A layer is one global entangling pulse; between layers the AODs move
the check blocks, which is where neutral-atom wall-clock time goes. Noise is
split into two parts:

* gate noise (the paper's uniform circuit-level depolarizing model), and
* time-dependent noise (idling while atoms are moved / imaged), which the
  paper omits and which this project adds.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import stim

CODES_DIR = Path(__file__).resolve().parent.parent / "external" / "yarn" / "processor_codes" / "mitten"


@dataclass
class MittenCode:
    name: str
    n: int
    k: int
    d: int
    Hx: np.ndarray
    Hz: np.ndarray
    Lx: np.ndarray
    Lz: np.ndarray
    x_layers: list[list[tuple[int, int]]]  # per layer: list of (check row, data col)
    z_layers: list[list[tuple[int, int]]]
    schedule: dict = field(repr=False)


def load_code(name: str) -> MittenCode:
    d = CODES_DIR / name
    Hx, Hz = np.load(d / "Hx.npy").astype(np.uint8), np.load(d / "Hz.npy").astype(np.uint8)
    Lx, Lz = np.load(d / "Lx.npy").astype(np.uint8), np.load(d / "Lz.npy").astype(np.uint8)
    sched = json.loads((d / "hook_free_SE_cycle_schedule.json").read_text())

    def layers(key, H):
        out = []
        for layer in sched[key]["layers"]:
            gates = [tuple(g) for mv in layer["moves"] for g in mv["cz_gates"]]
            out.append(gates)
        # Sanity: the schedule must touch every nonzero of H exactly once.
        hit = np.zeros_like(H, dtype=np.int64)
        for gates in out:
            for i, j in gates:
                hit[i, j] += 1
        assert np.array_equal(hit, H.astype(np.int64)), f"{key} schedule does not match H"
        return out

    c = sched["code"]
    return MittenCode(name, c["n"], c["k"], c["d"], Hx, Hz, Lx, Lz,
                      layers("X_layers", Hx), layers("Z_layers", Hz), sched)


@dataclass
class NoiseModel:
    """Circuit-level noise.

    Gate part: DEPOLARIZE2(p2) after every two-qubit gate, DEPOLARIZE1(p1)
    after single-qubit gates, DEPOLARIZE1(p_init) after every reset and
    DEPOLARIZE1(p_premeas) before every measurement, plus optional classical
    flips p_reset / p_meas. ``NoiseModel.paper(p)`` is the mitten paper's
    model (arXiv:2607.28795 App. I.4): p2 = p_init = p_premeas = p, no flips,
    no data preparation error, no idling.

    Time part: every atom (data and check) idles for ``t_layer_us`` per
    entangling layer (the AOD move that precedes the pulse) and data atoms idle
    for ``t_meas_us`` per check round while the check atoms are imaged and
    re-initialised. Idling is the Pauli twirl of amplitude + phase damping:
    p_x = p_y = (1 - exp(-t/T1))/4, p_z = (1 - exp(-t/T2))/2 - p_x.

    Heralded part (experiment 2): a fraction ``erasure_frac`` of the two-qubit
    gate error is converted into heralded erasures (Yb-171 style erasure
    conversion): DEPOLARIZE2(p2 (1-f)) plus HERALDED_ERASE(p2 f / 2) on each
    of the two atoms, heralded immediately. Separately, each data atom is lost
    with probability ``p_loss_layer`` per entangling layer and the loss is
    detected only at the end of the SE cycle (one herald detector per data atom
    per cycle, the XOR of that cycle's erasure heralds), so the decoder knows
    which atom but not when within the cycle. A loss is approximated as a fully
    depolarising erasure; the atom is assumed replaced at the end of the cycle.
    Herald detectors carry coordinate tag 2 (gate erasure) or 3 (data loss).
    """
    p2: float = 1e-3
    p1: float = 1e-3
    p_meas: float = 0.0
    p_reset: float = 0.0
    p_init: float = 1e-3
    p_premeas: float = 1e-3
    data_prep_noise: bool = False
    t_layer_us: float = 0.0
    t_meas_us: float = 0.0
    T1_us: float = math.inf
    T2_us: float = math.inf
    native: str = "cx"  # "cx" (abstract CNOTs) or "cz" (CZ + Hadamards, neutral-atom native)
    erasure_frac: float = 0.0
    p_loss_layer: float = 0.0
    loss_herald: str = "cycle"  # "cycle": detected at end of SE cycle; "layer": detected immediately
    # Relative transport time before each of the 12 layers of a check round (normalised to mean 1),
    # used to test sensitivity to how the cycle time is distributed. None = uniform.
    layer_time_weights: tuple | None = None

    @staticmethod
    def paper(p: float, **kw) -> "NoiseModel":
        return NoiseModel(**{**dict(p2=p, p1=p, p_init=p, p_premeas=p), **kw})

    def idle_probs(self, t_us: float) -> tuple[float, float, float]:
        if t_us <= 0:
            return 0.0, 0.0, 0.0
        px = (1 - math.exp(-t_us / self.T1_us)) / 4 if math.isfinite(self.T1_us) else 0.0
        pz_total = (1 - math.exp(-t_us / self.T2_us)) / 2 if math.isfinite(self.T2_us) else 0.0
        pz = max(pz_total - px, 0.0)
        return px, px, pz


def _idle(c: stim.Circuit, qubits, nm: NoiseModel, t_us: float) -> None:
    px, py, pz = nm.idle_probs(t_us)
    if px + py + pz > 0 and len(qubits):
        c.append("PAULI_CHANNEL_1", list(qubits), [px, py, pz])


def _reset(c: stim.Circuit, qubits, basis: str, nm: NoiseModel, noisy: bool = True) -> None:
    c.append("RX" if basis == "X" else "R", qubits)
    if not noisy:
        return
    if nm.p_reset:
        c.append("Z_ERROR" if basis == "X" else "X_ERROR", qubits, nm.p_reset)
    if nm.p_init:
        c.append("DEPOLARIZE1", qubits, nm.p_init)


def _measure(c: stim.Circuit, qubits, basis: str, nm: NoiseModel) -> None:
    if nm.p_premeas:
        c.append("DEPOLARIZE1", qubits, nm.p_premeas)
    c.append("MX" if basis == "X" else "M", qubits, nm.p_meas)


def memory_circuit(code: MittenCode, rounds: int, nm: NoiseModel, basis: str = "X") -> stim.Circuit:
    """``rounds`` SE cycles of a memory experiment in ``basis`` ('X' or 'Z').

    All k logical observables of the chosen basis are tracked.
    """
    n, mx, mz = code.n, code.Hx.shape[0], code.Hz.shape[0]
    data = list(range(n))
    xa = [n + i for i in range(mx)]
    za = [n + mx + i for i in range(mz)]
    allq = data + xa + za
    c = stim.Circuit()

    # Data preparation.
    _reset(c, data, basis, nm, noisy=nm.data_prep_noise)

    meas_count = 0
    last_x = last_z = None  # measurement record index of the first ancilla in the previous round

    def herald(qubits, prob):
        """HERALDED_ERASE on ``qubits``; returns their measurement-record indices."""
        nonlocal meas_count
        c.append("HERALDED_ERASE", list(qubits), prob)
        recs = list(range(meas_count, meas_count + len(qubits)))
        meas_count += len(qubits)
        return recs

    def herald_detector(recs, coords):
        c.append("DETECTOR", [stim.target_rec(x - meas_count) for x in recs], coords)

    loss_recs: dict[int, list[int]] = {}

    def check_round(anc, layers, kind):
        nonlocal meas_count
        # Check atoms are prepared in |+> in both rounds (CZ-native picture);
        # with CX gates, Z-check ancillas are prepared in |0> instead.
        anc_basis = "X" if (nm.native == "cz" or kind == "X") else "Z"
        _reset(c, anc, anc_basis, nm)
        if nm.native == "cz" and kind == "X":
            c.append("H", data)
            c.append("DEPOLARIZE1", data, nm.p1)
        w = np.ones(len(layers)) if nm.layer_time_weights is None else np.asarray(nm.layer_time_weights, float)
        w = w * len(layers) / w.sum()
        for li, gates in enumerate(layers):
            _idle(c, allq, nm, nm.t_layer_us * w[li])
            targets = []
            for i, j in gates:
                a = anc[i]
                if nm.native == "cz":
                    targets += [a, j]
                elif kind == "X":
                    targets += [a, j]  # CNOT check -> data
                else:
                    targets += [j, a]  # CNOT data -> check
            gate = "CZ" if nm.native == "cz" else "CX"
            c.append(gate, targets)
            c.append("DEPOLARIZE2", targets, nm.p2 * (1 - nm.erasure_frac))
            if nm.erasure_frac > 0:
                recs = herald(targets, nm.p2 * nm.erasure_frac / 2)
                for q, x in zip(targets, recs):
                    herald_detector([x], [q, cur_round, 2])
            if nm.p_loss_layer > 0:
                for q, x in zip(data, herald(data, nm.p_loss_layer)):
                    if nm.loss_herald == "layer":
                        herald_detector([x], [q, cur_round, 3])
                    else:
                        loss_recs.setdefault(q, []).append(x)
            c.append("TICK")
        if nm.native == "cz" and kind == "X":
            c.append("H", data)
            c.append("DEPOLARIZE1", data, nm.p1)
        _measure(c, anc, anc_basis, nm)
        _idle(c, data, nm, nm.t_meas_us)
        start = meas_count
        meas_count += len(anc)
        return start

    cur_round = 0
    for r in range(rounds):
        cur_round = r
        sx = check_round(xa, code.x_layers, "X")
        for i in range(mx):
            recs = [stim.target_rec(sx + i - meas_count)]
            if last_x is not None:
                recs.append(stim.target_rec(last_x + i - meas_count))
            if last_x is not None or basis == "X":
                c.append("DETECTOR", recs, [i, r, 0])
        last_x = sx
        sz = check_round(za, code.z_layers, "Z")
        for i in range(mz):
            recs = [stim.target_rec(sz + i - meas_count)]
            if last_z is not None:
                recs.append(stim.target_rec(last_z + i - meas_count))
            if last_z is not None or basis == "Z":
                c.append("DETECTOR", recs, [i, r, 1])
        last_z = sz
        for q in sorted(loss_recs):
            herald_detector(loss_recs[q], [q, r, 3])
        loss_recs.clear()

    # Final transversal data readout.
    _measure(c, data, basis, nm)
    sd = meas_count
    meas_count += n
    H, L, last = (code.Hx, code.Lx, last_x) if basis == "X" else (code.Hz, code.Lz, last_z)
    for i in range(H.shape[0]):
        recs = [stim.target_rec(sd + j - meas_count) for j in np.flatnonzero(H[i])]
        recs.append(stim.target_rec(last + i - meas_count))
        c.append("DETECTOR", recs, [i, rounds, 0 if basis == "X" else 1])
    for o in range(L.shape[0]):
        recs = [stim.target_rec(sd + j - meas_count) for j in np.flatnonzero(L[o])]
        c.append("OBSERVABLE_INCLUDE", recs, o)
    return c
