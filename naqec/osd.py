"""Ordered-statistics decoding (OSD) as a fallback for non-converged Relay-BP shots.

Columns are scanned from most to least likely error (by Relay-BP posterior
log-ratio). An incremental GF(2) basis of the scanned columns is kept in
echelon form (bit-packed, keyed by highest set row). The OSD-0 solution is the
unique representation of the syndrome in the first independent columns that
span it. The combination sweep (OSD-CS) then also tries flipping each of the
first ``cs_order`` dependent columns, and pairs among the first
``cs_pairs`` of them, keeping the candidate of lowest prior weight
sum_i log((1-p_i)/p_i). Every output reproduces the syndrome exactly.
"""
from __future__ import annotations

import numba as nb
import numpy as np
import scipy.sparse as sp


@nb.njit(cache=True)
def _highest(v):
    for w in range(v.shape[0] - 1, -1, -1):
        x = v[w]
        if x != 0:
            b = 63
            while ((x >> np.uint64(b)) & np.uint64(1)) == 0:
                b -= 1
            return w * 64 + b
    return -1


@nb.njit(cache=True)
def _osd(indptr, indices, m, order, syndrome_rows, weights, cs_order, cs_pairs, max_scan):
    W = (m + 63) // 64
    B = np.zeros((m, W), np.uint64)          # reduced basis vectors
    C = np.zeros((m, W), np.uint64)          # their combinations over pivot ids
    lead_to_k = -np.ones(m, np.int64)
    pivot_col = -np.ones(m, np.int64)
    rank = 0
    # syndrome vector
    s = np.zeros(W, np.uint64)
    for r in syndrome_rows:
        s[r >> 6] ^= np.uint64(1) << np.uint64(r & 63)
    s_comb = np.zeros(W, np.uint64)
    s_done = False
    dep_cols = -np.ones(cs_order, np.int64)
    dep_comb = np.zeros((cs_order, W), np.uint64)
    ndep = 0
    v = np.zeros(W, np.uint64)
    c = np.zeros(W, np.uint64)
    scanned = 0
    for idx in range(order.shape[0]):
        j = order[idx]
        scanned += 1
        v[:] = 0
        c[:] = 0
        for t in range(indptr[j], indptr[j + 1]):
            r = indices[t]
            v[r >> 6] ^= np.uint64(1) << np.uint64(r & 63)
        while True:
            h = _highest(v)
            if h < 0:
                break
            k = lead_to_k[h]
            if k < 0:
                break
            for w in range(W):
                v[w] ^= B[k, w]
                c[w] ^= C[k, w]
        h = _highest(v)
        if h >= 0:  # independent: new pivot
            k = rank
            rank += 1
            for w in range(W):
                B[k, w] = v[w]
                C[k, w] = c[w]
            C[k, k >> 6] ^= np.uint64(1) << np.uint64(k & 63)
            lead_to_k[h] = k
            pivot_col[k] = j
            if not s_done:
                # try to finish reducing the syndrome
                while True:
                    hs = _highest(s)
                    if hs < 0:
                        s_done = True
                        break
                    ks = lead_to_k[hs]
                    if ks < 0:
                        break
                    for w in range(W):
                        s[w] ^= B[ks, w]
                        s_comb[w] ^= C[ks, w]
        elif ndep < cs_order:  # dependent: col_j = sum of pivots in c
            dep_cols[ndep] = j
            for w in range(W):
                dep_comb[ndep, w] = c[w]
            ndep += 1
        if s_done and (ndep >= cs_order or scanned >= max_scan):
            break
    # base solution
    best = s_comb.copy()
    best_extra = (-1, -1)

    def cost(comb, e1, e2):
        tot = 0.0
        for k in range(rank):
            if (comb[k >> 6] >> np.uint64(k & 63)) & np.uint64(1):
                tot += weights[pivot_col[k]]
        if e1 >= 0:
            tot += weights[e1]
        if e2 >= 0:
            tot += weights[e2]
        return tot

    best_cost = cost(best, -1, -1)
    tmp = np.zeros(W, np.uint64)
    for a in range(ndep):
        for w in range(W):
            tmp[w] = s_comb[w] ^ dep_comb[a, w]
        cc = cost(tmp, dep_cols[a], -1)
        if cc < best_cost:
            best_cost, best, best_extra = cc, tmp.copy(), (dep_cols[a], -1)
    for a in range(min(ndep, cs_pairs)):
        for b in range(a + 1, min(ndep, cs_pairs)):
            for w in range(W):
                tmp[w] = s_comb[w] ^ dep_comb[a, w] ^ dep_comb[b, w]
            cc = cost(tmp, dep_cols[a], dep_cols[b])
            if cc < best_cost:
                best_cost, best, best_extra = cc, tmp.copy(), (dep_cols[a], dep_cols[b])
    out = []
    for k in range(rank):
        if (best[k >> 6] >> np.uint64(k & 63)) & np.uint64(1):
            out.append(pivot_col[k])
    if best_extra[0] >= 0:
        out.append(best_extra[0])
    if best_extra[1] >= 0:
        out.append(best_extra[1])
    return np.array(out, np.int64), s_done


class OSD:
    def __init__(self, H: sp.spmatrix, priors: np.ndarray, cs_order: int = 60, cs_pairs: int = 20,
                 max_scan: int = 10**9):
        Hc = sp.csc_matrix(H)
        Hc.sort_indices()
        self.indptr, self.indices = Hc.indptr.astype(np.int64), Hc.indices.astype(np.int64)
        self.m, self.n = H.shape
        self.weights = np.log((1 - priors) / priors)
        self.cs_order, self.cs_pairs, self.max_scan = cs_order, cs_pairs, max_scan

    def decode(self, syndrome: np.ndarray, posterior_llr: np.ndarray) -> np.ndarray:
        order = np.argsort(posterior_llr, kind="stable").astype(np.int64)  # most likely error first
        rows = np.flatnonzero(syndrome).astype(np.int64)
        cols, ok = _osd(self.indptr, self.indices, self.m, order, rows, self.weights,
                        self.cs_order, self.cs_pairs, self.max_scan)
        e = np.zeros(self.n, np.uint8)
        e[cols] ^= 1
        return e
