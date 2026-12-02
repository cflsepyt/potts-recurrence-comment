# Recurrence orders of the Potts partition function on grid strips: verification code

Code accompanying a Comment on Y.-Z. Wang, "Thermal recurrence orders of the Potts
model partition function in grid graphs", *Physica A* **700** (2026) 131963,
[doi:10.1016/j.physa.2026.131963](https://doi.org/10.1016/j.physa.2026.131963).

The scripts recompute the minimal recurrence orders reported in that paper and run
the checks used in the Comment. Every result is exact or carries an explicit
precision. Saved outputs are in [`results/`](results).

## Requirements

Python 3.9+ with `numpy` and `mpmath`:

```bash
pip install -r requirements.txt
```

Run each script from inside `scripts/`, because they share the helper module
`potts_tm.py`.

## What each script checks

| Script | Comment section | Claim checked | Saved output |
|---|---|---|---|
| `01_recurrence_orders.py` | Sec. 1, Table 1 | Minimal recurrence order d(m) for q = 2, 3, 4, 5 at three temperatures | `orders_q*.txt` |
| `05_partition_counts.py` | Sec. 3.1 | Symmetric-sector dimensions at m = 4: 11 in the spin basis, 10 in the FK basis | `partition_counts.txt` |
| `02_null_vector.py` | Sec. 4.1 | The q = 2, m = 7 vector of Eq. (44) of Wang is not annihilated by the transfer matrix, but is orthogonal to the Krylov space | `null_vector.txt` |
| `03_tl_relations.py` | Sec. 4.2 | Eq. (38) of Wang violates the Temperley–Lieb relations; the standard spin-1/2 representation satisfies them and commutes with S^z for every β | `tl_relations.txt` |
| `04_free_fermion_rule.py` | Sec. 4.3 | At q = 2 the boundary vector has nonzero weight exactly on free-fermion eigenstates with balanced occupation of the two reflection classes of modes | `free_fermion_rule.txt` |

## Method notes

**Conventions.** The transfer matrix is built in the spin basis, as in Eqs. (5)–(7)
of Wang: Z_n = 1ᵀ V (HV)ⁿ⁻¹ 1, where H holds the horizontal-bond weights between
neighbouring columns and V is the diagonal matrix of vertical-bond weights within a
column. Each bond has weight a if its two spins have equal colours and b otherwise,
so v = a/b − 1. The weights (a, b) = (2, 1), (1, 2) and (3, 1) correspond to
v = 1 (ferromagnet), v = −1/2 (antiferromagnet) and v = 2 (the self-dual point for
q = 4).

**Recurrence orders (`01`).** With integer weights, Z_n is an integer sequence. Its
minimal recurrence order is its linear complexity, which the Berlekamp–Massey
algorithm computes. The script runs it modulo two primes near 10⁹. The rank
modulo p never exceeds the rank over the rationals and equals it for all but
finitely many p, so agreement between the two primes gives the exact order. The
script stops with an error if they disagree.

**Null vector (`02`).** Uses exact Python integers throughout.

**Free-fermion rule (`04`).** Eigenvalues come from a double-precision
diagonalization, which is enough to identify the single-particle energies and the
reflection parity of each mode. The weights of the boundary vector are computed
at 60-digit precision in the flip- and reflection-even sector. Weights on balanced
states are above 10⁻¹³ of the largest, and those on unbalanced states are below
10⁻¹²⁰. The rule is verified this way for m = 5–8. It is not proved.

## Reproducing the saved outputs

```bash
cd scripts
python 01_recurrence_orders.py 2 11 2,1 1,2 3,1 > ../results/orders_q2.txt
python 01_recurrence_orders.py 3 8  2,1 1,2 3,1 > ../results/orders_q3.txt
python 01_recurrence_orders.py 4 7  2,1 1,2 3,1 > ../results/orders_q4.txt
python 01_recurrence_orders.py 5 6  2,1 1,2 3,1 > ../results/orders_q5.txt
python 02_null_vector.py   > ../results/null_vector.txt
python 03_tl_relations.py  > ../results/tl_relations.txt
for m in 5 6 7 8; do python 04_free_fermion_rule.py $m; done > ../results/free_fermion_rule.txt
python 05_partition_counts.py > ../results/partition_counts.txt
```

The largest cases, q = 2 at m = 11 and q = 3 at m = 8, take several minutes each on
a laptop. `04` at m = 8 takes a few minutes. Everything else finishes in seconds.

## License

MIT. See [LICENSE](LICENSE).
