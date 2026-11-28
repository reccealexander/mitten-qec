"""Analytic per-cycle idling budget for the eight mitten codes.

SE-cycle transport times are Table XI of arXiv:2607.28795 (transport only:
"We do not include Hadamards and measurement time"). Data atoms dephase for the
whole cycle; we compare the resulting per-cycle Z-flip probability with the
gate noise a data qubit sees per cycle in the paper's model (6 CNOTs, each
followed by DEPOLARIZE2(p): 8/15 of the two-qubit Paulis act as Z or Y on a
given qubit).
"""
import math

TABLE_XI = {  # code: (2-AOD ms, 4-AOD ms, fast-SLM ms)
    "[[150,30,10]]": (8.83, 5.49, 2.94),
    "[[200,40,12]]": (10.79, 7.41, 3.31),
    "[[300,60,14]]": (10.98, 7.22, 3.47),
    "[[500,100,16]]": (16.15, 10.61, 4.45),
    "[[540,108,18]]": (18.41, 11.74, 4.19),
    "[[630,126,<=20]]": (19.00, 11.47, 4.22),
    "[[780,156,<=22]]": (23.24, 14.90, 4.21),
    "[[975,195,<=24]]": (22.70, 14.60, 4.57),
}
T2_S = {"Rb, T2=1.5 s": 1.5, "Cs, T2=12.6 s": 12.6}
READOUT_MS = [0.0, 1.0]  # per check round; two check rounds per cycle
P = 1e-3


def pz(t_ms: float, t2_s: float) -> float:
    return (1 - math.exp(-t_ms / 1e3 / t2_s)) / 2


gate_z = 6 * (8 / 15) * P
print(f"gate noise per data qubit per cycle at p={P:.1%}: ~{gate_z:.2%} (Z-or-Y component)\n")
for hw, idx in [("2-AOD", 0), ("4-AOD", 1), ("fast SLM", 2)]:
    print(f"== {hw} ==")
    hdr = f"{'code':<18}{'T_SE ms':>8}" + "".join(
        f"{name + (' +2x1ms readout' if r else ''):>32}" for name in T2_S for r in READOUT_MS)
    print(hdr)
    for code, times in TABLE_XI.items():
        t = times[idx]
        cells = []
        for t2 in T2_S.values():
            for r in READOUT_MS:
                q = pz(t + 2 * r, t2)
                cells.append(f"{q:.3%} ({q / gate_z:4.1f}x gate)")
        print(f"{code:<18}{t:>8.2f}" + "".join(f"{c:>32}" for c in cells))
    print()
