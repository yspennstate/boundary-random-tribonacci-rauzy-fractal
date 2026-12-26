# The boundary of a random tribonacci Rauzy fractal

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25115793.svg)](https://doi.org/10.5281/zenodo.25115793)

Current version on Zenodo: https://doi.org/10.5281/zenodo.25163681

Yitzchak Shmalo, December 2026.

## Abstract

For the random substitution $1\mapsto\{12\}$, $2\mapsto\{13,31\}$, $3\mapsto\{1\}$, a variant of random tribonacci
studied by Gohlke, Mitchell, Rust and Samuel, we compute the Hausdorff dimension of the boundary of its Rauzy fractal
$\mathcal R_\vartheta$. It equals $2\log\psi/\log\lambda\approx1.2545420790$, where $\lambda$ is the tribonacci number and
$\psi$ is the supergolden ratio, the real root of $x^3-x^2-1$. We also show that the Rauzy fractals of both
deterministic marginals meet the boundary of $\mathcal R_\vartheta$, at explicit points with periodic addresses. Both proofs
are computer-assisted: they reduce to finite computations in exact integer and rational arithmetic, which are
distributed with the paper.

## Files

- `boundary-random-tribonacci-rauzy-fractal.tex`, [`boundary-random-tribonacci-rauzy-fractal.pdf`](boundary-random-tribonacci-rauzy-fractal.pdf): the paper.
- `verify_rectangles.py`, output `RECTANGLES.log`: the rectangles enclosing the subtiles and the two exterior searches
  for the contact theorem, in exact rational arithmetic.
- `replay_boundary.py`, output `REPLAY.log`: the boundary automaton, its cyclic component, its characteristic
  polynomial and rational enclosures of the Perron root and of the dimension, in integer interval arithmetic.
- `check_marginals.py`, output `CHECK_marginals.log`: an independent floating-point control.

All scripts use Python 3 and its standard library only: `python3 replay_boundary.py > REPLAY.log`, and similarly for
the others.
