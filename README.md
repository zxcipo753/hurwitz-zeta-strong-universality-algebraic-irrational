# Strong universality of the Hurwitz zeta function for every algebraic irrational parameter

**Qian Peng and Peiwei Wu**  
Version 1.0.0 · December 28, 2026  
Correspondence should be addressed to Qian Peng at <qianpeng@student.unimelb.edu.au>.

## Theorem Y

Fix a real algebraic irrational $0<\alpha<1$. Let $K$ be a compact subset
of the full strip $1/2<\operatorname{Re}s<1$ with connected complement
in the complex plane. If $F$ is continuous on $K$ and holomorphic in
its interior, then for every $\varepsilon>0$,

$$
\liminf_{T\to\infty}\frac{1}{T}\operatorname{meas}
\left\{\tau\in[0,T]\colon
\sup_{s\in K}|\zeta(s+i\tau,\alpha)-F(s)|<\varepsilon
\right\}>0.
$$

The target may have zeros. The joint version uses one fixed modulus
$Q$, one common twist $e^{2\pi i n\lambda}$ and one vertical shift for
all $Q$ residue classes. Each class can have its own target. Corollary 1.1
gives a linear lower bound for the number of simple preimages of any
fixed complex value in each fixed open vertical substrip whose closure
lies in the indicated strip.

## Reading the proof

| Location | Main step |
| --- | --- |
| Sections 1–2 | Theorem Y, its consequences and the reduction to finite Dirichlet polynomials |
| Sections 3–4 | Large divisors of polynomial values, lifted roots and simultaneous congruences |
| Section 5 | A first moment estimate under successive rotations, with the order of partial exponent vectors fixed |
| Sections 6–7 | Approximation by small coefficients and cancellation of logarithmic moments |
| Section 8 | A lower bound independent of the last truncation length and transfer to vertical shifts |
| Appendices A–B | The pole of the Dedekind zeta function and polynomial approximation on compact sets |

## Reproduce the checks

From this directory, use Python 3.9 or newer and a shell with `shasum`.
The verifier uses only the standard library. It needs no input files,
network access or random seed. Keep assertions enabled.

```sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS.txt
```

Both commands should exit with status 0. The verifier reports 11 groups
of finite checks. The checksum command reports five matching files.

| Calculation | Expected result |
| --- | --- |
| Quadratic arithmetic | 6,446 residue identities and 40 local densities |
| Fourth moment and lower sieve | 15 prime moduli and 5,184 inequalities |
| Quadratic correlation model | 4,991 unselected indices and 6 ordered off-diagonal pairs |
| Cubic divisors | 31 cases with several large primes and 1 with a repeated large prime |
| Exact examples | Product coordinates (17273, 4321), shared prime 223 and prime power 529 |
| Congruence incidence | 81 distinct subsets and 497 partial hits at the squared prime |
| Adaptive fourth-root model | 36 inner products over 65,536 weighted outcomes |
| Laurent coefficient calculation | 1,682 ordered inner products and a cross moment of 1/4 when order is dropped |
| Exponent comparison and interpolation | 72 comparisons and 210 rational interpolation weights |

The nonzero cross moment is an intentional test of the ordering requirement
in Section 5. The incidence calculation uses integer weights to check the
double count. The interpolation tests use rational nodes. These finite
calculations do not establish the asymptotic estimates or the positive
lower density. Those conclusions rely on the manuscript's proofs.

## Files and typesetting

`main.pdf` is the paper and `main.tex` is its complete source, including
references. `verify.py` is the standalone verifier. `CITATION.cff` supplies
the software citation and `.zenodo.json` describes the preprint.
`SHA256SUMS.txt` covers the two manuscript files, the verifier, this
README and the citation file. It excludes the hidden deposition metadata
and the checksum list itself.

To rebuild without changing the distributed PDF, use Tectonic 0.17.0
with its TeX resources already cached. The build timestamp is fixed to
noon UTC on the release date.

```sh
build_dir="$(mktemp -d)"
SOURCE_DATE_EPOCH=1798459200 tectonic --only-cached --outdir "$build_dir" main.tex
```

The checksums identify the distributed files. A different TeX bundle
or engine version can produce different PDF bytes.
