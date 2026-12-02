"""Section 4.2: TL relations for Eq. (38) of Wang versus the standard
spin-1/2 (U_q(sl2)-symmetric XXZ) representation, on three spins."""
from functools import reduce
import numpy as np

I2 = np.eye(2); sz = np.diag([1., -1.])
sp = np.array([[0, 1], [0, 0.]]); sm = sp.T


def op(L, ops):
    return reduce(np.kron, [ops.get(i, I2) for i in range(L)])


def e_wang(L, i):
    """Eq. (38) of Wang, beta = sqrt(2)."""
    return (op(L, {i: sp, i + 1: sm}) + op(L, {i: sm, i + 1: sp})
            + 0.5 * (np.eye(2 ** L) + op(L, {i: sz, i + 1: sz}))
            + 0.5j * (op(L, {i + 1: sz}) - op(L, {i: sz}))) / np.sqrt(2)


def e_standard(L, i, beta):
    """Pasquier-Saleur representation, beta = 2 cos(gamma)."""
    g = np.arccos(beta / 2)
    return (op(L, {i: sp, i + 1: sm}) + op(L, {i: sm, i + 1: sp})
            - 0.5 * np.cos(g) * (op(L, {i: sz, i + 1: sz}) - np.eye(2 ** L))
            + 0.5j * np.sin(g) * (op(L, {i + 1: sz}) - op(L, {i: sz})))


L = 3
Sz = 0.5 * sum(op(L, {k: sz}) for k in range(L))
cases = [("Eq. (38) of Wang", np.sqrt(2), lambda i: e_wang(L, i))]
for beta in (np.sqrt(2), np.sqrt(3), 2.0):
    cases.append((f"standard, beta={beta:.4f}", beta, lambda i, b=beta: e_standard(L, i, b)))
for name, beta, e in cases:
    e1, e2 = e(0), e(1)
    print(f"{name:28s} e1^2 = beta e1: {np.allclose(e1 @ e1, beta * e1)!s:5}  "
          f"e1 e2 e1 = e1: {np.allclose(e1 @ e2 @ e1, e1)!s:5}  "
          f"[e1, Sz] = 0: {np.allclose(e1 @ Sz, Sz @ e1)}")
