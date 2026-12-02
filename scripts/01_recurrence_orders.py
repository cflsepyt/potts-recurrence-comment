"""Table 1 of the Comment: minimal recurrence order d(m) of Z(G_{m,n}) in n.

The order is the linear complexity of the integer sequence Z_n, computed with
Berlekamp-Massey modulo two independent primes. The rank modulo p never
exceeds the rank over Q and equals it for all but finitely many p, so
agreement between the primes gives the exact value.

Usage:  python 01_recurrence_orders.py Q MMAX [a,b ...]
e.g.    python 01_recurrence_orders.py 2 11 2,1 1,2 3,1
"""
import sys
from math import comb
from potts_tm import partition_function_sequence, berlekamp_massey

PRIMES = (1000000007, 998244353)


def A007123(m):
    return (comb(2 * m, m) // (m + 1) + comb(m, m // 2)) // 2


def recurrence_order(q, m, a, b):
    nterms = 2 * A007123(m) + 12          # A007123 bounds the order for every q
    orders = {berlekamp_massey(partition_function_sequence(q, m, a, b, nterms, p), p)
              for p in PRIMES}
    if len(orders) != 1:
        raise RuntimeError(f"primes disagree for q={q}, m={m}: {orders}")
    return orders.pop()


if __name__ == "__main__":
    q, mmax = int(sys.argv[1]), int(sys.argv[2])
    weights = [tuple(map(int, w.split(","))) for w in sys.argv[3:]] or [(2, 1)]
    print(f"q={q}; weights (a,b) = {weights}")
    print("m  d(m) for each weight   A007123  A001405")
    for m in range(1, mmax + 1):
        ds = [recurrence_order(q, m, a, b) for a, b in weights]
        print(f"{m:<2} {ds}   {A007123(m)}   {comb(m, m // 2)}", flush=True)
