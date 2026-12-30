# Strong universality of the Hurwitz zeta function for every algebraic irrational parameter

**Qian Peng and Peiwei Wu**  
First published December 28, 2026. Corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

The [first published paper](https://doi.org/10.5281/zenodo.25708498) and the
[GitHub release](https://github.com/zxcipo753/hurwitz-zeta-strong-universality-algebraic-irrational/releases/tag/v1.0.0)
contain the original proof. This directory contains an expanded, unpublished
source. The citation and deposition files use the proposed version 2.0.0 and
retain the original date. The DOI above identifies only the first release.

**File status.** `main.tex` is the expanded paper, with its references.
The retained `main.pdf` is the first published paper. A new PDF must be built
from the expanded source before distribution.

## Results

For every positive real algebraic irrational $a$, let $K$ be compact in
$D=\{s:1/2<\operatorname{Re}s<1\}$ with connected complement. If $F$ is
continuous on $K$ and holomorphic in its interior, then for every
$\varepsilon>0$,

$$
\lim_{T\to\infty}\frac{1}{T}\operatorname{meas}
\left\{\tau\in[0,T]\colon
\sup_{s\in K}|\zeta(s+i\tau,a)-F(s)|<\varepsilon\right\}>0.
$$

The target may have zeros. Write
$\Phi_\beta(s,a)=\sum_{n\ge0}e^{2\pi i n\beta}(n+a)^{-s}$
in the half-plane of absolute convergence.

| Result | Scope |
| --- | --- |
| Theorem 1 | For $0<a<1$, prescribe finitely many distinct twists modulo one on each of $a$ and $1-a$. All targets use the same shifts. Fourier inversion recovers the residue-class theorem. |
| Theorem 2 | For positive irrational parameters in one rational affine family, full row rank of the progression coefficients is necessary and sufficient. The proof also describes attainable targets in deficient rank on a common compact set. |
| Theorem 3 and Corollary 10.1 | For positive real quadratic irrational parameters, test rank separately in each field. Quadratic systems can also be adjoined to an already universal family under the field condition in the corollary. |
| Theorem 4 | For any finite family with positive real algebraic irrational parameters, approximation densities exist for all positive radii. They may vanish. For a single Lerch function the simple preimages of every fixed complex value have a positive asymptotic count per unit height in each interior vertical substrip. Multiple preimages contribute $o(T)$ with multiplicity. |

The rank criteria and existence of approximation densities hold in continuous
time and on every progression $\tau=hn$ with fixed $h>0$. The preimage
count is for $0<\operatorname{Im}s<T$.

## Reading the proof

Sections 2–4 construct rotations that preserve multiplicative relations.
Section 5 orders the remaining exponent vectors before averaging. The
sampling inequality in Section 6 serves both the density and the correction
arguments. Sections 7–8 correct the logarithmic moments and stop the
rotations before choosing the final truncation. Sections 9–10 treat changes
of parameter and conjugate pairs. Section 11 uses two angles to exclude
exceptional radii and to count simple preimages. The appendices give the
number field and polynomial approximation arguments.

## Finite checks

Run the following from this directory with Python 3.9 or later and assertions
enabled. The program uses only the standard library and exact arithmetic.

```sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS.txt
```

The verifier checks 16 groups of finite examples. These include 6,446
quadratic identities, 5,184 sieve inequalities, the examples with a shared
prime and a prime power, and 1,682 ordered inner products. Dropping the
ordering gives an intentional cross moment of $1/4$. Further tests include
144 exponent comparisons for the Hölder estimate, 624 affine changes of
index, 120 signed moment equations, 162 signed prime hits and all 16
choices of two fourth-root norm phases. The latter give 12 invertible and
four singular systems. The general sampling inequality, asymptotic bounds,
support and density theorems rely on the analytic proofs.

The checksum list covers both manuscript files, `verify.py`, this README,
`CITATION.cff` and `.zenodo.json`. It identifies their bytes. Regenerate
the list after replacing the retained PDF with a fresh build.
