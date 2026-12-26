# The Γ-Limit of Ginzburg–Landau Energies with Tangential Anchoring and a Growing Divergence Penalty

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Check the calculations](verify.py) · [MIT license](LICENSE)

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

## Reproducing the calculations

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

The compactness, trace, degree, concentration, gluing and Γ-convergence arguments are proved analytically. The quadrature is a numerical comparison with $\pi/3$.

## Building the paper

Use a TeX Live installation with pdfLaTeX, Latin Modern, the AMS packages, geometry, microtype, xcolor, hyperref and bookmark. The bibliography is included in the source.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

The second pass resolves references. No external data or bibliography processor is needed.
