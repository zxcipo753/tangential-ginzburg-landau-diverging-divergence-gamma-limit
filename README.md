# The Γ-Limit of Ginzburg–Landau Energies with Tangential Anchoring and a Growing Divergence Penalty

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Lean 4 companion](tangential-gl-lean4-l117.tar.xz) · [Python verifier](verify.py) · [Checksums](SHA256SUMS.txt) · [MIT license](LICENSE)

**Version 1.1.0** adds the Lean 4 companion. The mathematical statements and proofs are unchanged. The manuscript retains its first-release date of December 26, 2026.

[All versions on Zenodo](https://doi.org/10.5281/zenodo.25663694) · [Original manuscript and verification inputs](https://doi.org/10.5281/zenodo.25663695) · [Citation metadata](CITATION.cff)

## Result

Let $\Omega$ be a bounded connected planar $C^{2,1}$ domain with $N=0$ or $1$ holes. For $H^1$ fields with zero normal trace, consider

$$
F_\varepsilon(v)=
\frac{\mathrm{GL}_\varepsilon(v)-(1-N)\pi\log(1/\varepsilon)}{k_\varepsilon}
+\frac12\int_\Omega|\operatorname{div}v|^2\,dx .
$$

Theorem 1.1 gives the strong $L^4$ Γ-limit for $k_\varepsilon\to\infty$ with $k_\varepsilon=O(\log(1/\varepsilon))$. The limit equals half the squared $L^2$ norm of the divergence on unit fields with square-integrable divergence, weak zero normal trace and all the entropy chain rules in (1.4)–(1.5). It is infinite elsewhere. This answers the question in [Bronsard, Merlet, Monteil, Pegon and Stantejsky, Section 1.3](https://arxiv.org/pdf/2612.23262#page=11).

The recovery family has exact tangency, strong convergence of the divergence in $L^2$, and classical energy $(1-N)\pi\log(1/\varepsilon)+O(1+\sqrt{k_\varepsilon})$. The estimate applies to the full range above without a monotonicity assumption.

## Guide to the proof

- Section 2 transfers the sharp classical lower bound from the smooth disk using conformal coordinates and Jacobian compactness up to the boundary.
- Sections 3–5 derive the signed boundary trace and compute the total determinant mass $\pi(1-N)/3$ from the boundary winding.
- Sections 6–7 locate the vortex through the zero of a radial convolution and control the divergence error of normalization.
- Section 8 constructs the recovery family. Equation (8.8) separates the logarithmic vortex cost from the exterior energy. Section 9 gives the local energy estimates on the same family.

## What Lean 4 proves

**Corollary 5.2 is formalized in full.** Let $q(y)=y^\perp/|y|$ for $y\ne 0$ and $q(0)=0$. The theorems `vortex_integrable` and `vortex_mass` in `TangentialGL/Vortex.lean` prove Lebesgue integrability and the identity

$$
\int_{\mathbb R^2} Q(\sigma q(y),\sigma q(y+z))\,dy
= \frac{\pi}{3}|z|^2
$$

for both signs $\sigma$ and every $z\in\mathbb R^2$, including zero. The proof evaluates the integral directly, independently of Proposition 5.1.

- **Entropy increments.** Lean proves the determinant identity (3.2) and the kernel bounds and identities (5.3)–(5.4).
- **Boundary moment.** In `TangentialGL/Boundary.lean`, `winding_moment` evaluates the boundary integral in (5.1) for $C^1$ angle lifts of arbitrary prescribed integer winding. The derivative must be continuous on the closed interval, and the endpoint increment must be $2\pi w$ for $w\in\mathbb Z$. The first equality in (5.1) remains analytic.
- **Energy.** Lean evaluates the radial integrals in (8.6). Under (1.1) and the exterior bound $0\le E(\varepsilon)\le M\sqrt{k_\varepsilon}$ for the same exterior term used in (8.8), `excess_limit` proves that the classical excess of the split energy divided by $k_\varepsilon$ tends to zero.

The paper proves the exterior bound, constructs the recovery family and establishes both Γ-inequalities of Theorem 1.1 analytically. See `LEAN_BUNDLE/SCOPE.md` for the hypotheses and coverage of each calculation.

### Checking the archive

Run these commands in a fresh copy of the package.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tar -xJf tangential-gl-lean4-l117.tar.xz
python3 -B LEAN_BUNDLE/verify_bundle.py
~~~

The Python check verifies the file manifest, the decompressed proof export and the recorded results. The archived build and replay logs cover 14 modules and 109 explicit theorems. The recorded `nanoda_bin` run checked 50,844 declarations including dependencies with zero errors. A fresh kernel replay is a separate step described in `LEAN_BUNDLE/README.md`.

The archive records the hashes of the [original release](https://doi.org/10.5281/zenodo.25663695). If you use the optional `--inputs` argument, point it to the directory containing the original `main.tex`, `README.md` and `verify.py`. The first two files have changed in this package.

## Reproducing the Python calculations

Run the following from the directory containing the paper with Python 3.8 or later. The script uses only the standard library and needs assertions enabled.

~~~sh
OMP_NUM_THREADS=1 python3 verify.py
~~~

A successful run prints a final "PASS" line and exits with status zero.

| Calculation | Scope |
| --- | --- |
| Entropy algebra in (3.1), (3.2) and (5.4) | Exact fractions on a 13 by 13 stereographic grid, with rational interval refinement for the reduced quadratic bound |
| Interaction identity (3.3) | Selected periodic cosine modes with rational phases, including zero longitudinal frequency |
| Boundary moments and core energy | Exact arithmetic on the stated Fourier coefficients and on the polynomial for the linear core |
| Whole-plane vortex integral (5.7) | Polar midpoint quadrature at 48, 96 and 192 radial steps per chart. Only the final absolute error is required to be below 0.001 |

The optional command below adds a 60-second search over floating-point pairs and rechecks nearby rational unit vectors for the largest sampled ratios. The sample count depends on the machine.

~~~sh
OMP_NUM_THREADS=1 python3 verify.py --stress
~~~

The Python quadrature compares the integral for $z=(1,0)$ with $\pi/3$. The proof for arbitrary displacement is in the Lean companion.

## Building the paper

The supplied PDF was built with Tectonic 0.17.0. The bibliography is included in the source.

~~~sh
tectonic main.tex
~~~

Tectonic reruns TeX as needed to resolve the references.
