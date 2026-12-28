# Successive minima and integer right inverses for finite convolutions of growing degree

[Public preprint (PDF)](integer-convolution.pdf) · [LaTeX source](integer-convolution.tex) · [Checksums](SHA256SUMS)

How large must independent integer solutions of a finite recurrence be? Let $F$ be a primitive integer polynomial of degree $1\le m<N$ with nonzero constant term and coefficients bounded in modulus by a fixed $K$. Its convolution takes $N$ inputs to $\ell=N-m$ outputs.

For each irreducible factor $g$ of multiplicity $e_g$, list its height $\log M(g)/\deg g$ exactly $e_g\deg g$ times, where $M$ denotes Mahler measure. Sort these heights in increasing order, allowing ties. The kernel lattice has successive minima satisfying

$$
\log\mu_j = \ell\eta_j + O_K\!\left(\sqrt m\log(2N/m)\right),
\qquad 1\le j\le m,
$$

where $\eta_j$ is the $j$th height. The largest height governs the worst coordinate lift, the worst integer unit-cube lift and the best integer linear right inverse. These estimates hold in both the sup norm and the one-norm. For ternary coefficients at $N=17m$, an excess of order $\sqrt m$ can occur simultaneously for the last four minima and all three costs.

This public revision includes the proof of the original draft's degree-independent $O_K(\sqrt\ell)$ upper error and adds a counterexample to a matching lower bound. For each output length, allowing unrestricted degree, a ternary polynomial can have a fixed positive-height factor while every sup norm minimum and all three sup norm costs equal one.

## Reproduce the finite check

Run [salem.py](salem.py) from the repository root with Python 3.10+ and the standard library.

~~~sh
python -I -S -B salem.py
~~~

Compare with [the recorded output](salem.stdout.txt). The script checks the five-digit covers in eight sectors and verifies that all 45 terminal states admit expansions of at most eight digits. The paper explains how these checks yield the ternary spectrum for the Salem root of $z^4-z^3-z^2-z+1$ and the counterexample. The general estimates and sharpness proof are independent of the script.

To rebuild the paper with Tectonic in a fresh directory, run

~~~sh
mkdir build
tectonic --outdir build integer-convolution.tex
~~~

The checksums cover the distributed files. Rebuilt PDF metadata may differ.

AI assistance included proof development, writing and checks. The preprint has had internal review only, with no external peer review or formal verification. No priority claim is made.
