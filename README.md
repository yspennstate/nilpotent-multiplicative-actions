# Norm convergence of multiple ergodic averages for nilpotent multiplicative actions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167876.svg)](https://doi.org/10.5281/zenodo.25167876)

Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25167876

## Abstract

A multiplicative action on a probability space is finitely generated if its maps at the primes take finitely many values. Charamaras, Koutsogiannis and Tsinas proved that the Cesàro averages of the products of several commuting finitely generated multiplicative actions applied to bounded functions converge in the mean, and conjectured that the same holds when the actions generate a nilpotent group. We prove this conjecture. The actions depend on n only through the numbers of prime factors of n in finitely many classes of primes. For a class with divergent reciprocal sum this count is close in law to a Poisson variable with large mean, and such laws are almost invariant under translation. The averages are therefore close to averages over almost invariant measures on a lattice, whose limit is given by Zorin-Kranich's theorem on polynomial averages in nilpotent groups. The argument also gives another proof of the commuting case.

## Files

- `nilpotent-multiplicative-actions.tex`, [`nilpotent-multiplicative-actions.pdf`](nilpotent-multiplicative-actions.pdf): the paper.
- `check_prime_counts.py`: checks with Python 3 and its standard library. It verifies the Möbius identity in the proof of Lemma 2.1 exactly for a partition of the primes into four classes, prints the distance between the law of the class counts and its translates by unit vectors, and compares the averages for two actions generating the Heisenberg group over Z/2Z and Z/3Z with the limit given in the proof.
- `CHECK.log`: the output of `python3 check_prime_counts.py`.

No computation is needed for the proofs.
