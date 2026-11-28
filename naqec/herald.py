"""Herald-aware decoding of circuits with heralded erasures / detected atom loss.

Herald detectors (coordinate tag 2 or 3, see ``NoiseModel``) are split off
from the syndrome detectors. Every DEM column that contains a herald h is an
outcome of that erasure; given the shot's fired heralds,

* aware:   P(column | h fired) = p_col / P(h fired) and 0 if h did not fire;
           all other columns keep their prior,
* unaware: the heralds are ignored (marginalised), i.e. the plain DEM prior.

The syndrome part is decoded with Relay-BP in both cases.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import stim

from .decode import dem_to_matrices

HERALD_TAGS = (2, 3)


class HeraldDecoder:
    def __init__(self, circuit: stim.Circuit, relay_opts: dict, aware: bool):
        import relay_bp
        self._relay = relay_bp
        self.opts, self.aware = relay_opts, aware
        dem = circuit.detector_error_model(approximate_disjoint_errors=True)
        coords = circuit.get_detector_coordinates()
        nd = circuit.num_detectors
        is_herald = np.array([coords[i][2] in HERALD_TAGS for i in range(nd)])
        self.herald_idx = np.flatnonzero(is_herald)
        self.syn_idx = np.flatnonzero(~is_herald)
        m = dem_to_matrices(dem)
        Hh = m.H[self.herald_idx, :].tocsc()   # heralds x columns
        Hs = m.H[self.syn_idx, :].tocsc()      # syndrome x columns
        hcount = np.diff(Hh.indptr)
        assert hcount.max(initial=0) <= 1, "a mechanism touches more than one herald"
        col_herald = np.full(m.H.shape[1], -1)
        cols = np.flatnonzero(hcount == 1)
        col_herald[cols] = Hh.indices[Hh.indptr[cols]]
        # P(h fired) = sum of priors of every column containing h (incl. herald-only ones).
        p_h = np.zeros(len(self.herald_idx))
        np.add.at(p_h, col_herald[cols], m.priors[cols])
        # Keep only columns with a syndrome or observable effect.
        keep = (np.diff(Hs.indptr) > 0) | (np.diff(m.L.tocsc().indptr) > 0)
        self.H = Hs[:, keep].astype(np.uint8).tocsr()
        self.L = m.L.tocsc()[:, keep]
        self.base = m.priors[keep].copy()
        self.col_herald = col_herald[keep]
        self.cond = np.where(self.col_herald >= 0,
                             self.base / np.maximum(p_h[np.maximum(self.col_herald, 0)], 1e-300), 0.0)
        self.cond = np.clip(self.cond, 0, 0.5 - 1e-6)
        if aware:
            nh_prior = np.where(self.col_herald >= 0, 1e-12, self.base)
            self._dec_none = self._make(nh_prior)
        else:
            self._dec_none = self._make(self.base)

    def _make(self, priors):
        return self._relay.RelayDecoderF32(self.H, error_priors=np.clip(priors, 1e-12, 0.5 - 1e-6), **self.opts)

    def decode(self, dets: np.ndarray):
        """Returns (predicted observables, converged flags, herald counts)."""
        dets = dets.astype(np.uint8)
        syn = np.ascontiguousarray(dets[:, self.syn_idx])
        her = dets[:, self.herald_idx].astype(bool)
        n = dets.shape[0]
        E = np.zeros((n, self.H.shape[1]), np.uint8)
        conv = np.zeros(n, bool)
        if not self.aware or not her.any():
            res = self._dec_none.decode_detailed_batch(syn)
            for s, r in enumerate(res):
                E[s], conv[s] = r.decoding, r.success
        else:
            plain = ~her.any(1)
            if plain.any():
                res = self._dec_none.decode_detailed_batch(syn[plain])
                for s, r in zip(np.flatnonzero(plain), res):
                    E[s], conv[s] = r.decoding, r.success
            for s in np.flatnonzero(~plain):
                fired = np.zeros(len(self.herald_idx) + 1, bool)
                fired[np.flatnonzero(her[s])] = True
                ch = self.col_herald
                pri = np.where(ch < 0, self.base, np.where(fired[ch], self.cond, 1e-12))
                r = self._make(pri).decode_detailed(syn[s])
                E[s], conv[s] = r.decoding, r.success
        pred = (self.L @ E.T % 2).T.astype(bool)
        return pred, conv, her.sum(1)
