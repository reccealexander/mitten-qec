## Experiment 1 - idling

| scenario | basis | p | shots | fails (nonconv) | per-round LER [68% CI] | ratio vs paper | p_eff |
|---|---|---|---|---|---|---|---|
| Paper model (no idling) | X | 0.20% | 40000 | 31 (46) | 1.55e-04 [1.3e-04, 1.9e-04] | 1.00 | 0.198% |
| Rb T2=1.5 s, transport idling | X | 0.20% | 32260 | 141 (184) | 8.76e-04 [8.0e-04, 9.5e-04] | 5.65 | 0.254% |
| Rb T2=1.5 s, + 1 ms readout/round | X | 0.20% | 27080 | 151 (166) | 1.12e-03 [1.0e-03, 1.2e-03] | 7.21 | 0.263% |
| Cs T2=12.6 s, + 1 ms readout/round | X | 0.20% | 40000 | 39 (59) | 1.95e-04 [1.7e-04, 2.3e-04] | 1.26 | 0.205% |
| Paper model (no idling) | X | 0.25% | 31380 | 125 (140) | 7.98e-04 [7.3e-04, 8.7e-04] | 1.00 | 0.251% |
| Paper model (no idling) | X | 0.30% | 10180 | 150 (154) | 2.96e-03 [2.7e-03, 3.2e-03] | 1.00 | 0.302% |
| Rb T2=1.5 s, transport idling | X | 0.30% | 3260 | 150 (153) | 9.38e-03 [8.6e-03, 1.0e-02] | 3.16 | 0.357% |
| Rb T2=1.5 s, + 1 ms readout/round | X | 0.30% | 3060 | 152 (152) | 1.01e-02 [9.4e-03, 1.1e-02] | 3.42 | 0.361% |
| Cs T2=12.6 s, + 1 ms readout/round | X | 0.30% | 7780 | 150 (157) | 3.89e-03 [3.6e-03, 4.2e-03] | 1.31 | 0.314% |
| Paper model (no idling) | X | 0.35% | 3240 | 150 (150) | 9.44e-03 [8.7e-03, 1.0e-02] | 1.00 | 0.357% |
| Paper model (no idling) | X | 0.40% | 1760 | 152 (154) | 1.79e-02 [1.7e-02, 1.9e-02] | 1.00 | 0.391% |
| Paper model (no idling) | Z | 0.30% | 12420 | 151 (148) | 2.44e-03 [2.3e-03, 2.7e-03] | 1.00 | nan% |
| Rb T2=1.5 s, + 1 ms readout/round | Z | 0.30% | 5540 | 150 (153) | 5.47e-03 [5.0e-03, 5.9e-03] | 2.24 | nan% |

Paper-model fit: per-round LER ~ p^7.0 over the sampled range.

## Experiment 2 - heralded erasures and atom loss

| scenario | decoder | shots | fails (nonconv) | per-round LER [68% CI] |
|---|---|---|---|---|
| erase_f0 | plain | 1300 | 122 (125) | 1.95e-02 [1.8e-02, 2.1e-02] |
| erase_f0.5 | aware | 26940 | 35 (49) | 2.60e-04 [2.2e-04, 3.1e-04] |
| erase_f0.5 | unaware | 3880 | 120 (124) | 6.26e-03 [5.7e-03, 6.9e-03] |
| erase_f0.9 | aware | 40000 | 0 (3) | 0.00e+00 [0.0e+00, 5.0e-06] |
| erase_f0.9 | unaware | 12120 | 119 (140) | 1.97e-03 [1.8e-03, 2.2e-03] |
| loss_cycle | aware | 31240 | 44 (59) | 2.82e-04 [2.4e-04, 3.3e-04] |
| loss_cycle | unaware | 13240 | 57 (67) | 8.63e-04 [7.6e-04, 9.8e-04] |
| loss_layer | aware | 15220 | 18 (19) | 2.37e-04 [1.9e-04, 3.0e-04] |
