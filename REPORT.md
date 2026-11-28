# Mitten qLDPC codes under realistic neutral-atom noise

Projects #1 (idling during transport and readout) and #2 (erasure/loss heralds), run 2026-11-27.
Code: `naqec/` (library), `scripts/` (experiments), `results/` (raw JSONL, logs, figures).

## Summary

1. **The paper's simulations can be reproduced exactly.** I built my Stim circuits from the yarn repo's
   check matrices and hook-free schedules. For [[150,30,10]] they produce exactly the authors' detector
   error model (DEM): all 76,245 error mechanisms match, with identical probabilities.
2. **Idling is not negligible for Rb.** All rates below are per-round logical error rates (LER), X basis.
   - *Setup:* [[150,30,10]], the paper's 2-AOD transport timing (8.83 ms per cycle), Rb hyperfine qubits at T₂ = 1.5 s.
   - *Size of the effect:* idling raises the LER 3.2× at p = 0.3% and 5.6× at p = 0.2%. With 1 ms of readout
     per check round it is 3.4× and 7.2×.
   - *How it scales:* the penalty grows as p falls.
   - *With Cs (T₂ = 12.6 s):* the penalty is only 1.3×.
3. **Idling acts like adding a fixed amount to p.** At both p = 0.2% and p = 0.3%:
   - *The rule:* LER_idle(p) ≈ LER_paper(p + Δp), with Δp ≈ 0.17 × (per-cycle dephasing probability of a
     data atom). That works out to about 1/6 of it, and each data atom has 6 CNOTs per cycle.
   - *Extrapolated to the paper's p = 0.1%,* this is an extrapolation, not a measurement:
     - with 2-AOD timing, Rb idling makes the codes behave like p ≈ 0.15% ([[150,30,10]]) to 0.23% (the largest codes);
     - keeping Δp ≤ 0.01% needs T₂ ≈ 7.5–20 s with 2-AOD or 4.6–13 s with 4-AOD.
4. **The penalty is physical where it should be, and an artifact where it shouldn't.**
   - *X basis:* decoding with only the X-check detectors gives the same idling penalty (3.7× at 0.3%,
     8.1× at 0.2%). It is physical.
   - *Z basis:* joint decoding showed a 2.2× penalty, but it disappears with Z-only decoding (1.07×).
     Pure dephasing can't flip Z logicals; the extra noise was only hurting BP convergence on the joint graph.
5. **Telling the decoder about heralds gives large gains.** Two-qubit gate error is 0.4%. When 50% of it is
   heralded erasure (roughly what Yb has demonstrated), the herald-aware decoder is 24× better than one that
   ignores the heralds. At 90% erasure it is more than 390× better: 0 failures in 40,000 shots.
6. **Data-atom loss mostly matters through knowing which atom was lost.**
   - *Setup:* 0.5% loss per data atom per cycle, on top of the paper's model at p = 0.2%.
   - *Without heralds:* the LER is 5.6× the no-loss value.
   - *With heralds:* 1.8×, whether the loss is heralded at the end of the cycle or immediately; the
     confidence intervals overlap.
   - *Implication:* a loss-detection step once per cycle captures almost all of the benefit.

## Method

- **Circuits** (`naqec/circuits.py`). Built from `processor_codes/mitten/*/hook_free_SE_cycle_schedule.json`.
  Each cycle is an X-check round (12 layers), then a Z-check round (12 layers). All 30 logical observables
  are tracked, so an error on any one counts as a block failure. 5 rounds per run; results are reported as
  per-round LER, 1 − (1 − LER_shot)^(1/5).
- **Baseline noise** (paper App. I.4):
  - DEPOLARIZE2(p) after every CNOT;
  - DEPOLARIZE1(p) after every reset and before every measurement;
  - no data-preparation error and no idling.

  The `NoiseModel.paper(p)` DEM matches the paper's bundled `.dem` exactly.
- **Idling.** Data atoms (and ancillas while in use) dephase throughout the cycle:
  - Pauli twirl p_z = (1 − e^(−t/T₂))/2, with T₁ = ∞;
  - the transport time from Table XI is spread evenly over the 24 layers;
  - optionally, data atoms also idle for 1 ms per check round during readout. Table XI excludes readout time.
- **Coherence values.**
  - Rb hyperfine, T₂ = 1.5 s with XY16: Bluvstein et al., arXiv:2112.03923.
  - Cs, T₂ = 12.6 s across 6,100 atoms: Manetsch et al., arXiv:2403.12021.
- **Decoder.** IBM `relay-bp` 0.3.0 (Relay-BP, 100 sets × 60 iterations, γ ∈ [−0.24, 0.66]) on the full
  circuit-level DEM. The paper's telescoping decoder needs CUDA and Gurobi, which aren't available here.
- **Heralds** (`naqec/herald.py`).
  - Erasures and losses are Stim `HERALDED_ERASE` operations, and each herald is exposed as a detector.
  - *Herald-aware decoding:* for each shot, a DEM column that belongs to herald h gets prior p_col / P(h)
    if h fired and ≈ 0 if it didn't. All other columns keep their priors. The syndrome is then decoded with Relay-BP.
  - *Herald-unaware decoding:* the heralds are marginalized out.
  - *Loss heralded at the end of the cycle:* one herald detector per data atom per cycle, formed as the XOR of
    that atom's 24 per-layer erasures. The decoder therefore knows which atom was lost, but not in which layer.

## Results

### Experiment 1: idling ([[150,30,10]], 2-AOD timing)

![exp1](results/exp1_idle.png)

| Scenario | p | X-basis LER/round | vs. paper | effective p |
|---|---|---|---|---|
| Paper model | 0.20% | 1.55e-4 [1.3, 1.9] | 1 | — |
| Rb T₂=1.5 s, transport idling | 0.20% | 8.76e-4 [8.0, 9.5] | 5.6 | 0.253% |
| Rb T₂=1.5 s, + 1 ms readout/round | 0.20% | 1.12e-3 [1.0, 1.2] | 7.2 | 0.262% |
| Cs T₂=12.6 s, + 1 ms readout/round | 0.20% | 1.95e-4 [1.7, 2.3] | 1.26 | 0.206% |
| Paper model | 0.30% | 2.96e-3 [2.7, 3.2] | 1 | — |
| Rb T₂=1.5 s, transport idling | 0.30% | 9.38e-3 [8.6, 10.2] | 3.2 | 0.350% |
| Rb T₂=1.5 s, + 1 ms readout/round | 0.30% | 1.01e-2 [9.4, 11.0] | 3.4 | 0.355% |
| Cs T₂=12.6 s, + 1 ms readout/round | 0.30% | 3.89e-3 [3.6, 4.2] | 1.31 | 0.311% |

Brackets are 68% Wilson intervals, in the same units as the central value. Additional paper-model points:
7.98e-4 at p = 0.25%, 9.44e-3 at 0.35%, 1.79e-2 at 0.40%. The local slope is LER ∝ p^7.

**Decoder-artifact check** (`scripts/zcheck_decoupled.py`). Each basis is decoded using only the detectors
of the checks that see that basis's logical errors:

| Basis | p | Paper | Rb + readout | Ratio (decoupled) | Ratio (joint) |
|---|---|---|---|---|---|
| X | 0.30% | 2.91e-3 | 1.07e-2 | 3.7 | 3.4 |
| X | 0.20% | 2.20e-4 | 1.77e-3 | 8.1 | 7.2 |
| Z | 0.30% | 2.43e-3 | 2.61e-3 | 1.07 | 2.2 |

**Extrapolation to all codes** (`scripts/idle_extrapolate.py`; κ = 0.169, calibrated on the Rb points above).
This assumes κ carries over to the other codes; that has not been tested.

| Code | 2-AOD ms | p_eff @ p=0.1%, Rb 1.5 s | p_eff, Cs 12.6 s | 4-AOD ms | p_eff, Rb | T₂ for Δp ≤ 0.01% (2-AOD / 4-AOD) |
|---|---|---|---|---|---|---|
| [[150,30,10]] | 8.83 | 0.150% | 0.106% | 5.49 | 0.131% | 7.5 s / 4.6 s |
| [[200,40,12]] | 10.79 | 0.161% | 0.107% | 7.41 | 0.142% | 9.1 s / 6.3 s |
| [[300,60,14]] | 10.98 | 0.162% | 0.107% | 7.22 | 0.141% | 9.3 s / 6.1 s |
| [[500,100,16]] | 16.15 | 0.191% | 0.111% | 10.61 | 0.160% | 13.7 s / 9.0 s |
| [[540,108,18]] | 18.41 | 0.203% | 0.112% | 11.74 | 0.166% | 15.6 s / 9.9 s |
| [[630,126,≤20]] | 19.00 | 0.206% | 0.113% | 11.47 | 0.164% | 16.1 s / 9.7 s |
| [[780,156,≤22]] | 23.24 | 0.230% | 0.116% | 14.90 | 0.184% | 19.7 s / 12.6 s |
| [[975,195,≤24]] | 22.70 | 0.227% | 0.115% | 14.60 | 0.182% | 19.2 s / 12.3 s |

Interpretation: the paper's headline [[300,60,14]] result (about 10⁻¹¹ per round at p = 0.1%) assumes no
idling. On Rb at T₂ = 1.5 s with today's AODs, that code would behave like p ≈ 0.16%. With a local slope of
p^7–p^9, that means roughly 30–80× higher LER. The larger codes are hit harder,
because their slower cycles roughly double their effective p.

### Experiment 2: heralded erasures and atom loss ([[150,30,10]], X basis)

![exp2](results/exp2_heralds.png)

| Scenario | Decoder | LER/round | Herald gain |
|---|---|---|---|
| p₂ = 0.4%, no erasure conversion | standard | 1.95e-2 | — |
| p₂ = 0.4%, 50% → erasures | unaware | 6.26e-3 | |
| | aware | 2.60e-4 | **24×** |
| p₂ = 0.4%, 90% → erasures | unaware | 1.97e-3 | |
| | aware | < 5.0e-6 (0 / 40,000 shots) | **> 390×** |
| p = 0.2% + 0.5% data loss/cycle, heralded at cycle end | unaware | 8.63e-4 | |
| | aware | 2.82e-4 | **3.1×** |
| same, heralded immediately | aware | 2.37e-4 | 1.2× over cycle-end (CIs overlap) |
| reference: p = 0.2%, no loss | standard | 1.55e-4 | |

In the erasure scenarios, the other noise locations stay at p = 0.1%. Herald-aware decoding is also faster:
BP converges more often once it knows where the erasures are.

## Caveats

- **Decoder strength.** Relay-BP with no OSD or integer-programming fallback. Almost every failure is a shot
  where BP didn't converge, so absolute LERs are worse than the paper's telescoping decoder would give.
  Ratios between noise models (same decoder on both sides) are more reliable, and the X-only cross-check
  agrees with them.
- **One code, 5 rounds, p ≥ 0.2%.** p = 0.1% is out of Monte Carlo reach on this machine. The rule that
  converts dephasing into an effective p is calibrated at p = 0.2–0.3% on [[150,30,10]] only. Applying it to
  other codes assumes κ carries over. That is plausible, because all mitten codes have check weight 9, data
  degree 6 and 24 layers per cycle, but it has not been checked.
- **Idling model.** Markovian Pauli dephasing at a fixed T₂, with T₁ ignored. It also assumes dynamical
  decoupling achieves the static-array T₂ during QEC operation. It omits transport heating, motional
  dephasing of moved ancillas, and light shifts or scattering from Rydberg and imaging light on idle atoms.
  All of these make real hardware worse.
- **Erasure model.**
  - Heralds are perfect: no false positives or misses.
  - A `HERALDED_ERASE` applies the identity with probability 1/4, so erasures carry less Pauli noise than an
    equal amount of depolarizing error. Part of the unaware-vs-standard gap comes from this, not from the heralds.
- **Loss model is optimistic.** A lost atom is treated as a depolarizing erasure that is perfectly replaced
  at the end of the cycle. In reality, a missing atom turns its remaining gates into no-ops, which makes the
  checks it touches random until it is replaced (Perrin et al.; Baranes et al.). The real cost of loss is
  therefore higher.
- **Herald-aware decoding is offline.** Herald-aware decoding builds a new Relay-BP decoder for every shot
  that has heralds. That's fine for a study, but it is not a real-time decoder.

## Relevance to neural decoders (next step for #2)

- **The baseline to beat** is now herald-aware Relay-BP. It needs a per-shot rebuild, which is a latency
  problem, and it still fails mostly by BP non-convergence.
- **The fit for a Cascade-style CNN:** a decoder that takes herald bits as an extra input channel would avoid
  the per-shot rebuild. It could also learn the "missing atom makes checks random" effect that the
  prior-reweighting approach above cannot represent.
- **Training data:** `memory_circuit(..., NoiseModel(erasure_frac=..., p_loss_layer=..., loss_herald=...))`
  already produces detector and herald bits through Stim.
- **Prior work:** neural loss decoders exist for surface codes (STGNN, arXiv:2604.14269). Loss decoding for
  qLDPC codes has been done with non-neural methods (gross code, arXiv:2610.38283). I did not find a neural,
  herald-aware decoder for qLDPC or mitten codes.

## Reproduce

```bash
cd ~/qec && source .venv/bin/activate          # native arm64 Python 3.13; stim 1.16, relay-bp 0.3.0
python scripts/idle_budget.py                  # analytic per-cycle idle budget, all codes
python scripts/exp1_idle.py                    # ~3.5 h on 10 cores
python scripts/exp2_heralds.py                 # ~3 h
python scripts/zcheck_decoupled.py Z 0.003; python scripts/zcheck_decoupled.py X 0.003; python scripts/zcheck_decoupled.py X 0.002
python scripts/idle_extrapolate.py && python scripts/analyze.py   # tables + figures
```

The yarn toolkit (MIT) is sparse-cloned in `external/yarn` (without movies or assets). The paper PDF and its
extracted text are in `references/mitten_pdf/`.
