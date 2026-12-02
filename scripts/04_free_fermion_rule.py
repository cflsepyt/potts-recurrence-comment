"""Section 4.3: free-fermion selection rule for q = 2.

1. Single-particle energies eps_k are read off the full spectrum of T_sym
   (double precision is enough for eigenvalues): every eigenvalue is
   Lambda_0 * exp(-sum_{k in S} eps_k) for a subset S of the m modes.
2. Each mode's reflection parity (relative to the vacuum) splits the modes
   into classes A and B.
3. In the flip- and reflection-even sector, T_sym is diagonalized at 60-digit
   precision and the weight of the boundary vector w = V^{1/2} 1 on each
   eigenstate is computed. The rule: weight != 0  <=>  |S n A| = |S n B|.

Usage: python 04_free_fermion_rule.py M      (M = 5..8; M = 8 takes minutes)
"""
import itertools, sys
from math import comb
import numpy as np
import mpmath as mp

mp.mp.dps = 60
m = int(sys.argv[1]) if len(sys.argv) > 1 else 7
a, b = 2, 1
N = 2 ** m
bits = [[(s >> (m - 1 - i)) & 1 for i in range(m)] for s in range(N)]
flip = lambda s: N - 1 - s
rev = lambda s: int(format(s, f"0{m}b")[::-1], 2)

# ---- double precision: spectrum, single-particle energies, mode parities
Vf = np.ones(N)
for s in range(N):
    for i in range(m - 1):
        Vf[s] *= a if bits[s][i] == bits[s][i + 1] else b
H = np.ones((1, 1))
for _ in range(m):
    H = np.kron(H, np.array([[a, b], [b, a]], float))
Ts = (np.sqrt(Vf)[:, None] * H) * np.sqrt(Vf)[None, :]
lam, U = np.linalg.eigh(Ts)
Fpar = np.einsum("ij,ij->j", U[[flip(s) for s in range(N)]], U)
Rpar = np.einsum("ij,ij->j", U[[rev(s) for s in range(N)]], U)
lam0 = lam.max()
gap = np.log(lam0 / lam)

odd_gaps = np.sort(gap[Fpar < 0])          # single-mode states live here
for cand in itertools.combinations(range(min(len(odd_gaps), m + 4)), m):
    eps = odd_gaps[list(cand)]
    sums = {S: eps[list(S)].sum() for r in range(m + 1)
            for S in itertools.combinations(range(m), r)}
    if np.allclose(np.sort(list(sums.values())), np.sort(gap), atol=1e-7):
        break
else:
    sys.exit("free-fermion fit failed")

state = lambda S: int(np.argmin(np.abs(gap - sums[S])))
r0 = Rpar[state(())]
A = {k for k in range(m) if Rpar[state((k,))] * r0 > 0}
B = set(range(m)) - A

# ---- 60-digit precision: weights in the flip- and reflection-even sector
orbits, seen = [], set()
for s in range(N):
    if s not in seen:
        orb = {s, flip(s), rev(s), flip(rev(s))}
        seen |= orb
        orbits.append(sorted(orb))
D = len(orbits)
V = [mp.mpf(1)] * N
for s in range(N):
    for i in range(m - 1):
        V[s] *= a if bits[s][i] == bits[s][i + 1] else b
Hel = lambda s, t: mp.mpf(a) ** (m - bin(s ^ t).count("1")) * mp.mpf(b) ** bin(s ^ t).count("1")
T = mp.matrix(D, D)
for I, O in enumerate(orbits):
    for J, P in enumerate(orbits):
        T[I, J] = sum(mp.sqrt(V[s]) * Hel(s, t) * mp.sqrt(V[t]) for s in O for t in P) \
                  / mp.sqrt(len(O) * len(P))
w = mp.matrix([sum(mp.sqrt(V[s]) for s in O) / mp.sqrt(len(O)) for O in orbits])
E, Q = mp.eigsy(T)
weights = [(sum(Q[i, j] * w[i] for i in range(D))) ** 2 for j in range(D)]
wmax = max(weights)

rule_holds, rows = True, []
for j in range(D):
    S = min(sums, key=lambda S: abs(sums[S] - float(mp.log(lam0 / E[j]))))
    balanced = len(set(S) & A) == len(set(S) & B)
    rel = weights[j] / wmax
    nonzero = rel > mp.mpf(10) ** -40
    rule_holds &= (nonzero == balanced)
    rows.append((float(mp.log10(rel)) if rel > 0 else -999.0, S, balanced))

print(f"m={m}: |A|={len(A)}, |B|={len(B)}, sector dimension {D}")
print(f"  nonzero weights: {sum(1 for r in rows if r[0] > -40)}   C(m, floor(m/2)) = {comb(m, m // 2)}")
print(f"  smallest log10 weight on a balanced state:   {min(r[0] for r in rows if r[2]):.1f}")
unb = [r for r in rows if not r[2]]
if unb:
    print(f"  largest  log10 weight on an unbalanced state: {max(r[0] for r in unb):.1f}")
    print(f"  unbalanced states (mode subsets): {[r[1] for r in unb]}")
print(f"  weight != 0  <=>  balanced : {rule_holds}")
