# Mitten qLDPC codes under realistic neutral-atom noise

Projects #1 (idling during transport and readout) and #2 (erasure/loss heralds), started 2026-11-27.
Code: `naqec/` (library), `scripts/` (experiments), `results/` (raw JSONL, figures, tables).

Unless stated otherwise, results below are **directly simulated** with Relay-BP. Statements marked
*extrapolated* rely on a fitted rule applied outside the simulated range.

## Summary

1. **Exact reproduction of the published detector error model.** Stim circuits built from the yarn repo's
   check matrices and hook-free schedules reproduce the authors' detector error model (DEM) for
   [[150,30,10]]: all 76,245 error mechanisms match, with identical probabilities. This validates the
   circuits and noise model. It is not a re-run of the paper's logical-error-rate results, which used
   their telescoping decoder.
2. **Idling is not negligible for Rb.** All rates are per-round logical error rates (LER), X basis.
   - *Setup:* [[150,30,10]], the paper's 2-AOD transport timing (8.83 ms per cycle), Rb hyperfine qubits at T₂ = 1.5 s.
   - *Size of the effect:* idling raises the LER 3.2× at p = 0.3% and 5.6× at p = 0.2%. With 1 ms of readout
     per check round it is 3.4× and 7.2×. The penalty grows as p falls.
   - *With Cs (T₂ = 12.6 s):* 1.31× at p = 0.3% (95% CI 1.04–1.65), and not resolved from 1 at p = 0.2%
     (1.26, 95% CI 0.78–2.05).
   - Confidence intervals for every ratio are in the table below and in `results/headline_ratios.md`.
3. **Idling acts like adding a fixed amount to p, when dephasing is large enough.**
   - *The rule:* LER_idle(p) ≈ LER_paper(p + Δp), with Δp ≈ κ q_cycle, κ ≈ 0.17–0.19, where q_cycle is the
     per-cycle dephasing probability of a data atom. Each data atom has 6 CNOTs per cycle, so κ ≈ 1/6.
   - *Where it holds:* simulated at p = 0.2–0.3%, it holds for q_cycle ≳ 0.15% (T₂ ≤ 3 s at the 2-AOD cycle
     time). Below that it overestimates the shift (see the coherence sweep).
   - *Extrapolated* to the paper's p = 0.1% and applied to all eight codes with their 2-AOD cycle times, Rb
     idling makes the codes behave like p ≈ 0.15% ([[150,30,10]]) to 0.23% (the largest codes).
   - *Extrapolated hardware requirement:* under three assumptions (the linear rule extrapolated to p = 0.1%,
     2-AOD transport timing, and at most a 0.01-percentage-point shift in effective error), the codes would
     need T₂ ≈ 7.5–20 s. Because the rule overestimates the shift at small dephasing, these values are
     conservative upper bounds, not estimates.
4. **The penalty is physical where it should be, and an artifact where it shouldn't.**
   - *X basis:* decoding with only the X-check detectors gives the same idling penalty (3.7× at 0.3%,
     8.1× at 0.2%). It is physical.
   - *Z basis:* joint decoding showed a 2.2× penalty, but it drops to 1.07× (95% CI 0.85–1.35) with Z-only
     decoding. Pure dephasing can't flip Z logicals; the extra noise was only hurting BP convergence on the
     joint graph.
5. **Herald-aware decoding (secondary benchmark).** This compares the *same* erasure model decoded with and
   without herald information. At two-qubit gate error p₂ = 0.4%:
   - with 50% of that error converted to heralded erasures (roughly what Yb has demonstrated), the
     herald-aware decoder is 24× better (95% CI 17–36);
   - with 90% converted, the aware decoder had 0 failures in 40,000 shots. That bounds its per-round LER at
     1.5e-5 with 95% confidence (one-sided Clopper–Pearson), a gain of more than 130× (more than 340× at 68%).
6. **Data-atom loss: the heralding-timing comparison is unresolved.**
   - *Setup:* 0.5% loss per data atom per cycle, on top of the paper's model at p = 0.2%.
   - *Without heralds:* the LER is 5.6× the no-loss value. *With heralds:* 1.8×.
   - End-of-cycle versus immediate heralding gives a ratio of 1.19 (95% CI 0.71–2.22): statistically
     unresolved under this loss model.
   - The model does not remove the gates a missing atom would no longer perform, so it cannot establish that
     end-of-cycle loss detection is sufficient on hardware.
7. **Hardware dependence** (coherence sweep, schedule distribution, memory length; see below).
   - The idling penalty at p = 0.3% falls from 7.0× at T₂ = 0.75 s to 1.0× at T₂ = 12.6 s.
   - Redistributing the same cycle time across the schedule changes the result by under 5%, unless all of
     it is concentrated at one point (0.71×).
   - Absolute per-round rates from Relay-BP depend on the number of rounds; penalty ratios do not.

## Method

- **Circuits** (`naqec/circuits.py`). Built from `processor_codes/mitten/*/hook_free_SE_cycle_schedule.json`.
  Each cycle is an X-check round (12 layers), then a Z-check round (12 layers). All 30 logical observables
  are tracked, so an error on any one counts as a block failure. 5 rounds per run unless stated; results are
  reported as per-round LER, 1 − (1 − LER_shot)^(1/rounds).
- **Baseline noise** (paper App. I.4):
  - DEPOLARIZE2(p) after every CNOT;
  - DEPOLARIZE1(p) after every reset and before every measurement;
  - no data-preparation error and no idling.

  The `NoiseModel.paper(p)` DEM matches the paper's bundled `.dem` exactly, mechanism by mechanism.
- **Idling.** Data atoms (and ancillas while in use) dephase throughout the cycle:
  - Pauli twirl p_z = (1 − e^(−t/T₂))/2, with T₁ = ∞;
  - the transport time from Table XI is spread evenly over the 24 layers unless stated;
  - optionally, data atoms also idle for 1 ms per check round during readout. Table XI excludes readout time.
- **Coherence values.**
  - Rb hyperfine, T₂ = 1.5 s with XY16: Bluvstein et al., arXiv:2112.03923.
  - Cs, T₂ = 12.6 s across 6,100 atoms: Manetsch et al., arXiv:2403.12021.
- **Decoder.** IBM `relay-bp` 0.3.0 (Relay-BP, 100 sets × 60 iterations, γ ∈ [−0.24, 0.66]) on the full
  circuit-level DEM, for every result in this report. The paper's telescoping decoder is being run separately
  (see "In progress").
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

**Extrapolation to all codes** (*extrapolated*; `scripts/idle_extrapolate.py`; κ = 0.169, calibrated on the
Rb points above). This assumes κ carries over to the other codes, and uses the linear rule outside its
validated range, so the T₂ column is a conservative upper bound.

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

Interpretation (*extrapolated*): the paper's headline [[300,60,14]] result (about 10⁻¹¹ per round at
p = 0.1%) assumes no idling. On Rb at T₂ = 1.5 s with today's AODs, the linear rule says that code would
behave like p ≈ 0.16%, which with a local slope of p^7–p^9 means roughly 30–80× higher LER. The slower large
codes roughly double their effective p. These statements depend on the rule holding at p = 0.1%.

### Hardware dependence: coherence, schedule and memory length

![step2](results/fig_step2.png)

All on [[150,30,10]], X basis, p = 0.3%, Relay-BP (`scripts/exp4_relay.py`, `scripts/step2_analysis.py`).

- **Coherence sweep.** In a pure-dephasing model, cycle time and T₂ enter only through T_SE/T₂, so sweeping
  T₂ at fixed cycle time covers the same q_cycle values as sweeping cycle time. Panel (b) is drawn from the
  fitted rule; only its orange points are simulated.

  | T₂ | 0.75 s | 1.5 s | 3 s | 6 s | 12.6 s |
  |---|---|---|---|---|---|
  | LER ratio vs. no idling | 6.99 | 3.16 | 1.76 | 1.19 | 1.02 |
  | Δp (percentage points) | 0.106 | 0.056 | 0.025 | 0.007 [0.002, 0.011] | 0.000 ± 0.004 |
  | Δp / q_cycle | 0.18 | 0.19 | 0.17 | 0.09 | ≈ 0 |

  For T₂ ≤ 3 s the rule holds. At 6 s the shift is about half the linear prediction, and at 12.6 s it is
  zero within error: small amounts of dephasing are absorbed more than proportionally.
- **Schedule distribution.** The yarn repository gives only total transport time per cycle, so the same
  8.83 ms was redistributed across the 24 layers (T₂ = 1.5 s). Making the moves onto one data block three
  times longer changed the LER by under 5% (ratios 0.99 and 1.05; 95% CIs include 1). Concentrating all of
  it before a single pulse per round lowered it to 0.71× uniform (95% CI 0.56–0.89), whether before the first
  or the last pulse. Uniform spreading is accurate to about 30% and errs on the pessimistic side.
- **Memory length.** Per-round rates from Relay-BP depend on the number of rounds: without idling,
  1.66e-3, 2.96e-3 and 6.56e-3 at 3, 5 and 10 rounds. The growth is too steep to be a boundary effect alone;
  nearly all failures are BP non-convergence, which worsens as the decoding problem grows. The idling penalty
  ratio is stable: 2.74 (68% CI 2.44–3.06), 3.16 (2.81–3.54) and 2.75 (2.45–3.10). Five-round per-round
  rates are therefore not a round-independent summary of absolute performance with this decoder, but the
  ratios and effective-error shifts reported here are.

### Experiment 2: heralded erasures and atom loss ([[150,30,10]], X basis)

![exp2](results/exp2_heralds.png)

| Scenario | Decoder | LER/round | Herald gain (same model, with vs. without heralds) |
|---|---|---|---|
| p₂ = 0.4%, no erasure conversion | standard | 1.95e-2 | — |
| p₂ = 0.4%, 50% → erasures | unaware | 6.26e-3 | |
| | aware | 2.60e-4 | **24×** (95% CI 17–36) |
| p₂ = 0.4%, 90% → erasures | unaware | 1.97e-3 | |
| | aware | ≤ 1.5e-5 (0 / 40,000 shots; 95% one-sided) | **> 130×** at 95% |
| p = 0.2% + 0.5% data loss/cycle, heralded at cycle end | unaware | 8.63e-4 | |
| | aware | 2.82e-4 | **3.1×** (95% CI 2.1–4.6) |
| same, heralded immediately | aware | 2.37e-4 | 1.19 vs. cycle end (95% CI 0.71–2.22; unresolved) |
| reference: p = 0.2%, no loss | standard | 1.55e-4 | |

In the erasure scenarios, the other noise locations stay at p = 0.1%. Herald-aware decoding is also faster:
BP converges more often once it knows where the erasures are.

### Headline ratios with confidence intervals

Parametric bootstrap over both binomial counts (`scripts/headline_ratios.py`); shot and failure counts for
every point are in `results/headline_ratios.md`.

| Comparison (LER/round ratio) | Ratio | 68% CI | 95% CI |
|---|---|---|---|
| p = 0.2%: Rb transport idling / none | 5.65 | 4.68–6.99 | 3.95–8.75 |
| p = 0.2%: Rb + 1 ms readout / none | 7.21 | 6.00–8.88 | 5.03–11.17 |
| p = 0.2%: Cs + 1 ms readout / none | 1.26 | 1.00–1.61 | 0.78–2.05 |
| p = 0.3%: Rb transport idling / none | 3.16 | 2.83–3.55 | 2.53–3.97 |
| p = 0.3%: Rb + 1 ms readout / none | 3.42 | 3.05–3.83 | 2.72–4.29 |
| p = 0.3%: Cs + 1 ms readout / none | 1.31 | 1.17–1.47 | 1.04–1.65 |
| X-only decoding, p = 0.3%: Rb + readout / none | 3.69 | 3.29–4.14 | 2.94–4.64 |
| X-only decoding, p = 0.2%: Rb + readout / none | 8.06 | 6.84–9.64 | 5.86–11.67 |
| Z-only decoding, p = 0.3%: Rb + readout / none | 1.07 | 0.96–1.21 | 0.85–1.35 |
| Erasure f = 0.5: unaware / aware | 24.1 | 20.0–29.5 | 17.0–36.0 |
| Loss, cycle-end herald: unaware / aware | 3.06 | 2.50–3.75 | 2.06–4.57 |
| Loss, aware: cycle-end / immediate herald | 1.19 | 0.91–1.61 | 0.71–2.22 |

## In progress: the paper's own decoder, and transfer to [[300,60,14]]

The idling penalty is being re-measured with the paper's telescoping decoder (yarn, GPU stages on an NVIDIA
DGX Spark plus CPU stages and Gurobi), on [[150,30,10]] and on [[300,60,14]], the code behind the paper's
headline memory result. The plan: fit κ on [[150,30,10]] for this decoder, freeze it, predict the
[[300,60,14]] idling penalty from that code's own idle-free curve, and compare with direct simulation
(`scripts/exp3_transfer.py`, `scripts/transfer_analysis.py`). Results are not included yet.

One early observation: at p = 0.45–0.55% on [[300,60,14]], almost every logical failure is a shot that no
stage certified within its time budget (the decoder scores such shots against the all-zero correction). A
longer offline integer-programming solve (`scripts/nc_redecode.py`, 120 s per shot) recovered 2 of 199 such
shots, so counting them as failures is justified for this decoder and budget.

## Caveats

- **Decoder strength.** Relay-BP with no OSD or integer-programming fallback. Almost every failure is a shot
  where BP didn't converge, so absolute LERs are worse than the paper's telescoping decoder would give.
  Ratios between noise models (same decoder on both sides) are more reliable, and the X-only cross-check
  agrees with them.
- **Scope.** The Relay-BP results are for one code at p ≥ 0.2%; p = 0.1% is out of Monte Carlo reach here.
  The effective-p rule is calibrated at p = 0.2–0.3% on [[150,30,10]], is accurate only for
  q_cycle ≳ 0.15%, and its transfer to other codes is being tested on [[300,60,14]] (in progress).
- **Round count.** Absolute per-round rates from Relay-BP grow with memory length (a decoder effect); penalty
  ratios do not.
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
  therefore higher, and no hardware claim is made about whether end-of-cycle loss detection is sufficient.
- **Herald-aware decoding is offline.** Herald-aware decoding builds a new Relay-BP decoder for every shot
  that has heralds. That's fine for a study, but it is not a real-time decoder.
- **Reproducibility of seeds.** Experiments 1–2 seeded each point from Python's per-process randomized
  `hash()`, so they are reproducible statistically but not shot for shot. All later runs record
  deterministic (CRC32) seeds.

## Relevance to neural decoders (later direction for #2)

- **The baseline to beat** is herald-aware Relay-BP. It needs a per-shot rebuild, which is a latency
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
git clone --recurse-submodules https://github.com/reccealexander/mitten-qec.git && cd mitten-qec
python3 -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt
python scripts/idle_budget.py                  # analytic per-cycle idle budget, all codes
python scripts/exp1_idle.py                    # ~3.5 h on 10 cores
python scripts/exp2_heralds.py                 # ~3 h
python scripts/zcheck_decoupled.py Z 0.003; python scripts/zcheck_decoupled.py X 0.003; python scripts/zcheck_decoupled.py X 0.002
python scripts/exp4_relay.py t2sweep profiles rounds   # step-2 hardware checks, ~3 h
python scripts/idle_extrapolate.py && python scripts/analyze.py && python scripts/step2_analysis.py
python scripts/headline_ratios.py              # ratio CIs and run-configuration table
```

The yarn toolkit (MIT) is included as the `external/yarn` submodule. The mitten paper is arXiv:2607.28795;
its PDF is not redistributed here.
