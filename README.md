# Quantum automorphisms of vertex-transitive graphs of prime order

Companion repository for the manuscript by Marek Gałązka and Hanna Wdowicka.
The code checks the characteristic-p construction for the two-basepoint
Terwilliger algebra of a cyclotomic scheme.

## Reproduce the checks

Use Python 3.8 or later. The scripts use the standard library.

```sh
python3 -m unittest -v
python3 verify.py --max-prime 250 --paley 257 401 1009
```

The second command checks every proper multiplier subgroup containing −1
for primes up to 250 and the quadratic-residue subgroups at the three listed
larger primes. Its expected output is

```text
Verified 214 admissible (p, k) pairs with p <= 250.
Verified the quadratic-residue subgroup at p = 257.
Verified the quadratic-residue subgroup at p = 401.
Verified the quadratic-residue subgroup at p = 1009.
```

## What the scripts check

- `verify.py` applies the operator to values of polynomials on the field.
  Forward differences independently recover the degree and leading coefficient
  after each application.
- `test_verify.py` also closes a coordinate vector under the original class
  matrices and diagonal projections for several small pairs of basepoints.
  Gaussian elimination modulo p checks that the generated subspace is full.

The general result is proved in the manuscript. The computations are
reproducible checks of the construction and of selected cases.

The definition of the two-basepoint algebra and Question 9.5 are in Mohammad
F. Marashdeh, *Two-basepoint Terwilliger algebras and the quantum symmetry
of prime-order circulants*. [arXiv:2609.00462v1](https://arxiv.org/abs/2609.00462v1)

