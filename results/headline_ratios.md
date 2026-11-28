# Headline ratios (per-round logical error rate, [[150,30,10]], X basis, 5 rounds)

| Comparison | Numerator (fails/shots) | Denominator (fails/shots) | Ratio | 68% CI | 95% CI |
|---|---|---|---|---|---|
| Relay-BP, p=0.2%: Rb T2=1.5 s transport idling / no idling | 141/32260 | 31/40000 | 5.65 | 4.68-6.99 | 3.95-8.75 |
| Relay-BP, p=0.2%: Rb T2=1.5 s + 1 ms readout / no idling | 151/27080 | 31/40000 | 7.21 | 6.00-8.88 | 5.03-11.17 |
| Relay-BP, p=0.2%: Cs T2=12.6 s + 1 ms readout / no idling | 39/40000 | 31/40000 | 1.26 | 1.00-1.61 | 0.78-2.05 |
| Relay-BP, p=0.3%: Rb T2=1.5 s transport idling / no idling | 150/3260 | 150/10180 | 3.16 | 2.83-3.55 | 2.53-3.97 |
| Relay-BP, p=0.3%: Rb T2=1.5 s + 1 ms readout / no idling | 152/3060 | 150/10180 | 3.42 | 3.05-3.83 | 2.72-4.29 |
| Relay-BP, p=0.3%: Cs T2=12.6 s + 1 ms readout / no idling | 150/7780 | 150/10180 | 1.31 | 1.17-1.47 | 1.04-1.65 |
| Relay-BP, X-check-only decoding, p=0.3%: Rb + readout / no idling | 151/2880 | 150/10380 | 3.69 | 3.29-4.14 | 2.94-4.64 |
| Relay-BP, X-check-only decoding, p=0.2%: Rb + readout / no idling | 150/16980 | 44/40000 | 8.06 | 6.84-9.64 | 5.86-11.67 |
| Relay-BP, Z-check-only decoding, p=0.3%: Rb + readout / no idling | 150/11540 | 150/12400 | 1.07 | 0.96-1.21 | 0.85-1.35 |
| Erasure f=0.5: herald-unaware / herald-aware (same erasure model) | 120/3880 | 35/26940 | 24.09 | 20.01-29.47 | 16.97-36.02 |
| Loss 0.5%/cycle: herald-unaware / herald-aware (end-of-cycle herald) | 57/13240 | 44/31240 | 3.06 | 2.50-3.75 | 2.06-4.57 |
| Loss 0.5%/cycle, aware: end-of-cycle herald / immediate herald | 44/31240 | 18/15220 | 1.19 | 0.91-1.61 | 0.71-2.22 |

## Zero-failure point

Erasure f=0.9, herald-aware: 0 failures in 40000 shots (5 rounds).

| Confidence | Upper bound per shot | Upper bound per round | Implied herald gain (unaware / bound) |
|---|---|---|---|
| 68% one-sided Clopper-Pearson | 2.85e-05 | 5.70e-06 | > 346 |
| 95% one-sided Clopper-Pearson | 7.49e-05 | 1.50e-05 | > 132 |

# Run configurations

| File | Label | Decoder | Basis | p | Rounds | Shots | Fails | Per-round LER | 68% CI | Seed |
|---|---|---|---|---|---|---|---|---|---|---|
| exp1_idle.jsonl | paper | relay-bp | X | 0.3000% | 5 | 10180 | 150 | 2.964e-03 | 2.73e-03-3.22e-03 | not recorded |
| exp1_idle.jsonl | rb_transport | relay-bp | X | 0.3000% | 5 | 3260 | 150 | 9.377e-03 | 8.64e-03-1.02e-02 | not recorded |
| exp1_idle.jsonl | rb_readout | relay-bp | X | 0.3000% | 5 | 3060 | 152 | 1.014e-02 | 9.35e-03-1.10e-02 | not recorded |
| exp1_idle.jsonl | cs_readout | relay-bp | X | 0.3000% | 5 | 7780 | 150 | 3.886e-03 | 3.58e-03-4.22e-03 | not recorded |
| exp1_idle.jsonl | paper | relay-bp | Z | 0.3000% | 5 | 12420 | 151 | 2.443e-03 | 2.25e-03-2.65e-03 | not recorded |
| exp1_idle.jsonl | rb_readout | relay-bp | Z | 0.3000% | 5 | 5540 | 150 | 5.475e-03 | 5.05e-03-5.94e-03 | not recorded |
| exp1_idle.jsonl | paper | relay-bp | X | 0.2000% | 5 | 40000 | 31 | 1.550e-04 | 1.30e-04-1.86e-04 | not recorded |
| exp1_idle.jsonl | rb_transport | relay-bp | X | 0.2000% | 5 | 32260 | 141 | 8.757e-04 | 8.05e-04-9.53e-04 | not recorded |
| exp1_idle.jsonl | rb_readout | relay-bp | X | 0.2000% | 5 | 27080 | 151 | 1.118e-03 | 1.03e-03-1.21e-03 | not recorded |
| exp1_idle.jsonl | cs_readout | relay-bp | X | 0.2000% | 5 | 40000 | 39 | 1.951e-04 | 1.66e-04-2.29e-04 | not recorded |
| exp1_idle.jsonl | paper | relay-bp | X | 0.2500% | 5 | 31380 | 125 | 7.980e-04 | 7.30e-04-8.73e-04 | not recorded |
| exp1_idle.jsonl | paper | relay-bp | X | 0.3500% | 5 | 3240 | 150 | 9.436e-03 | 8.70e-03-1.02e-02 | not recorded |
| exp1_idle.jsonl | paper | relay-bp | X | 0.4000% | 5 | 1760 | 152 | 1.790e-02 | 1.65e-02-1.94e-02 | not recorded |
| exp2_heralds.jsonl | erase_f0 | relay-bp (plain) | X | 0.4000% | 5 | 1300 | 122 | 1.952e-02 | 1.78e-02-2.13e-02 | not recorded |
| exp2_heralds.jsonl | erase_f0.5 | relay-bp (aware) | X | 0.4000% | 5 | 26940 | 35 | 2.600e-04 | 2.20e-04-3.08e-04 | not recorded |
| exp2_heralds.jsonl | erase_f0.5 | relay-bp (unaware) | X | 0.4000% | 5 | 3880 | 120 | 6.264e-03 | 5.72e-03-6.86e-03 | not recorded |
| exp2_heralds.jsonl | erase_f0.9 | relay-bp (aware) | X | 0.4000% | 5 | 40000 | 0 | 0.000e+00 | 0.00e+00-5.00e-06 | not recorded |
| exp2_heralds.jsonl | erase_f0.9 | relay-bp (unaware) | X | 0.4000% | 5 | 12120 | 119 | 1.971e-03 | 1.80e-03-2.16e-03 | not recorded |
| exp2_heralds.jsonl | loss_cycle | relay-bp (aware) | X | 0.2000% | 5 | 31240 | 44 | 2.818e-04 | 2.42e-04-3.28e-04 | not recorded |
| exp2_heralds.jsonl | loss_cycle | relay-bp (unaware) | X | 0.2000% | 5 | 13240 | 57 | 8.625e-04 | 7.56e-04-9.84e-04 | not recorded |
| exp2_heralds.jsonl | loss_layer | relay-bp (aware) | X | 0.2000% | 5 | 15220 | 18 | 2.366e-04 | 1.87e-04-2.99e-04 | not recorded |
| zcheck_decoupled.jsonl | paper | relay-bp | Z | 0.3000% | 5 | 12400 | 150 | 2.431e-03 | 2.24e-03-2.64e-03 | not recorded |
| zcheck_decoupled.jsonl | rb_readout | relay-bp | Z | 0.3000% | 5 | 11540 | 150 | 2.613e-03 | 2.41e-03-2.84e-03 | not recorded |
| zcheck_decoupled.jsonl | paper | relay-bp | X | 0.3000% | 5 | 10380 | 150 | 2.907e-03 | 2.68e-03-3.15e-03 | not recorded |
| zcheck_decoupled.jsonl | rb_readout | relay-bp | X | 0.3000% | 5 | 2880 | 151 | 1.071e-02 | 9.88e-03-1.16e-02 | not recorded |
| zcheck_decoupled.jsonl | paper | relay-bp | X | 0.2000% | 5 | 40000 | 44 | 2.201e-04 | 1.89e-04-2.56e-04 | not recorded |
| zcheck_decoupled.jsonl | rb_readout | relay-bp | X | 0.2000% | 5 | 16980 | 150 | 1.773e-03 | 1.63e-03-1.92e-03 | not recorded |
