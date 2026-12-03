#!/usr/bin/env python3
"""Synthetic 3QS PES with known saddles, for testing immersion.exe.

Grid (n_Q2, n_d, n_eps_f1, n_eps_f2, n_alpha_g) = (12, 5, 3, 3, 3).
E = f(iq) + 0.5 * ((id-3)^2 + (i1-2)^2 + (i2-2)^2 + (ia-2)^2) with
f = 3, 1, 0, 1.5, 1.2, 5, 3, 2, 3, 4, 2, 1 along Q2.
Ground state (3,3,2,2,2), E = 0. Expected saddles (with the +/-0.001 MeV noise):
  1.5 MeV at (4,3,2,2,2)  (small local minimum at iq = 5)
  5.0 MeV at (6,3,2,2,2)  (the barrier to the outer region)

usage: python3 tools/make_synthetic_pes.py data/synthetic.dat && ./immersion.exe data/synthetic.dat
"""
import sys

f = [3, 1, 0, 1.5, 1.2, 5, 3, 2, 3, 4, 2, 1]
ng = (12, 5, 3, 3, 3)
out = open(sys.argv[1] if len(sys.argv) > 1 else "data/synthetic.dat", "w")
out.write("# synthetic PES for immersion.exe (tools/make_synthetic_pes.py)\n")
out.write(f"92 140 {ng[0]} {ng[1]} {ng[2]} {ng[3]} {ng[4]} 20 'LN' 0.0\n")
out.write(" ".join(str(0.5 * i) for i in range(ng[0])) + "\n")
out.write("0.1 0.2 0.3\n0.1 0.2 0.3\n-0.02 0.0 0.02\n0 100 0 100 -1 1 -1 1 -1 1\n")
n = 0
for ia in range(1, 4):
    for i2 in range(1, 4):
        for i1 in range(1, 4):
            for id_ in range(1, 6):
                for iq in range(1, 13):
                    E = f[iq - 1] + 0.5 * ((id_ - 3) ** 2 + (i1 - 2) ** 2 + (i2 - 2) ** 2 + (ia - 2) ** 2)
                    d = 10 - id_ + 0.01 * iq
                    out.write(f"{iq} {id_} {i1} {i2} {ia} {0.5 * (iq - 1)} {d} "
                              f"{0.1 * i1} {0.1 * i2} {0.02 * (ia - 2)} {E} {E}\n")
                    n += 1
out.write(f"# end n_ok n_skip {n} 0\n")
