"""Section 4.1: the q=2, m=7 'null vector' of Eq. (44) of Wang.

(i)  H V psi != 0 in exact integer arithmetic (the transfer matrix is invertible).
(ii) psi is orthogonal to every Krylov vector: <psi| V^{1/2} (HV)^k 1> = 0.
     All four configurations in psi have the same V entry, so the overlap is
     sqrt(V) * sum_s psi_s y_s with y = (HV)^k 1 an integer vector.
"""
import numpy as np
from potts_tm import vertical_weights, apply_H

q, m, a, b = 2, 7, 2, 1
N = q ** m
# Site 0 is the leftmost character of each string, as printed in Wang.
psi = {"0000101": 1, "0010001": -1, "0001101": -1, "0011001": 1}
idx = {int(s, 2): c for s, c in psi.items()}

V = vertical_weights(q, m, a, b)                  # exact (Python ints)
print("V on the four configurations:", [int(V[s]) for s in idx])

vec = np.zeros(N, dtype=object)
for s, c in idx.items():
    vec[s] = c
HVpsi = apply_H(V * vec, q, m, a, b)
print("nonzero components of (HV)psi:", int(np.count_nonzero(HVpsi)), "of", N)

y = np.ones(N, dtype=object)
overlaps = []
for k in range(40):
    overlaps.append(sum(c * y[s] for s, c in idx.items()))
    y = apply_H(V * y, q, m, a, b)
print("overlaps with (HV)^k 1, k=0..39, all zero:", all(o == 0 for o in overlaps))
