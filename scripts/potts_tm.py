"""Shared helpers: spin-basis transfer matrix of the q-state Potts model on a
width-m strip, and the Berlekamp-Massey algorithm over a prime field.

Conventions (as in Eqs. (5)-(7) of Wang, Physica A 700 (2026) 131963):
  Z_n = 1^T V (H V)^{n-1} 1,
  [H]_{c,c'} = prod_i w(c_i, c'_i)        (horizontal bonds between columns)
  [V]_{c,c}  = prod_i w(c_i, c_{i+1})     (vertical bonds within a column)
with bond weight w = a if the two colours agree and b otherwise, i.e.
1 + v*delta up to the overall factor b, with v = a/b - 1.
"""
import numpy as np


def vertical_weights(q, m, a, b, p=None):
    """Diagonal of V as an integer vector of length q**m (mod p if given)."""
    idx = np.indices((q,) * m).reshape(m, -1)
    V = np.ones(q ** m, dtype=np.int64 if p else object)
    for i in range(m - 1):
        V = V * np.where(idx[i] == idx[i + 1], a, b)
        if p:
            V %= p
    return V


def apply_H(x, q, m, a, b, p=None):
    """Return H x, using the tensor-product structure H = M^{(x) m}."""
    M = np.full((q, q), b, dtype=x.dtype)
    np.fill_diagonal(M, a)
    y = x.reshape((q,) * m)
    for ax in range(m):
        y = np.moveaxis(np.tensordot(M, y, axes=([1], [ax])), 0, ax)
        if p:
            y %= p
    return y.reshape(-1)


def partition_function_sequence(q, m, a, b, nterms, p):
    """Z_1, ..., Z_nterms modulo the prime p."""
    V = vertical_weights(q, m, a, b, p)
    x = V.copy()  # V 1
    out = []
    for _ in range(nterms):
        out.append(int(x.sum() % p))
        x = V * apply_H(x, q, m, a, b, p) % p
    return out


def berlekamp_massey(s, p):
    """Length of the shortest linear recurrence satisfied by s over GF(p)."""
    C, B = [1], [1]
    L, shift, bb = 0, 1, 1
    for n in range(len(s)):
        d = s[n]
        for i in range(1, L + 1):
            d = (d + C[i] * s[n - i]) % p
        if d == 0:
            shift += 1
            continue
        coef = d * pow(bb, p - 2, p) % p
        T = C[:]
        if len(C) < len(B) + shift:
            C += [0] * (len(B) + shift - len(C))
        for i in range(len(B)):
            C[i + shift] = (C[i + shift] - coef * B[i]) % p
        if 2 * L <= n:
            L, B, bb, shift = n + 1 - L, T, d, 1
        else:
            shift += 1
    return L
