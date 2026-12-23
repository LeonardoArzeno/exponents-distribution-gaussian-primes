# On the Exponents of Distribution of Gaussian Primes and Smooth Gaussian Integers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25559789.svg)](https://doi.org/10.5281/zenodo.25559789)

**Author:** Leonardo Arzeno ([ORCID: 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Zenodo Preprint (v1.0.0):** [https://doi.org/10.5281/zenodo.25559789](https://doi.org/10.5281/zenodo.25559789) (Concept DOI: [10.5281/zenodo.25559788](https://doi.org/10.5281/zenodo.25559788))

## Main Results

Eliminating all dependence on the generalized Selberg eigenvalue conjecture and on Blomer–Brumley's $\theta = \frac{7}{64}$ bound over $\mathbb{Q}(i)$, by combining a two-dimensional Gaussian Cilleruelo–Garaev additive spectral large sieve on $\mathrm{SL}_2(\mathbb{Z}[i])$ with Watt's published Theorem 9 (`Funct. Approx. 2013, eq. (1.3.16)`) at trivial character $q_0 = 1$:

- **Theorem 1.1 (Unconditional level $5/8$ for Gaussian primes & $3/5$ for $\widetilde{\lambda}^+$):**
  - Level of distribution **$X^{5/8 - \varepsilon} = X^{0.625 - \varepsilon}$** for Gaussian primes with triply well-factorable weights (improving $\frac{66}{107} \approx 0.61682$ from [doi:10.5281/zenodo.25557268](https://doi.org/10.5281/zenodo.25557268) unconditionally to the full Selberg ceiling).
  - Level **$X^{3/5 - \varepsilon} = X^{0.600 - \varepsilon}$** for upper-bound well-factorable linear sieve weights $\widetilde{\lambda}^+$.
  - Variable linear sieve levels $\bm{\vartheta}(t) = \min\bigl(\frac{1+t}{2}, 1 - \frac32 t\bigr)$ (balance point $\mu_0 = \frac14$) and $\bm{\vartheta}(t_1, t_2, t_3)$.

- **Theorem 1.2 (Gaussian twin prime upper bounds below $3.203$):**
  For every even shift $h \in (1+i)\mathbb{Z}[i] \setminus \{0\}$ (including $h = 1+i$ and $h = 2$):
  - Direct $s = 2$ upper-bound linear sieve ($\bm{\vartheta}^+ = \frac35$, zero Buchstab steps): $\pi_{2,\mathbb{Z}[i]}(X; h) \le (\frac{10}{3} + o(1))\,\Pi_{\mathbb{Z}[i]}(X; h) \le (3.3334 + o(1))\,\Pi_{\mathbb{Z}[i]}(X; h)$.
  - Wu–Lichtman–Pascadi iterated linear sieve (all 23 integrals independently verified in Python to `3.20250`, matching Pascadi's `3.20254`): $\pi_{2,\mathbb{Z}[i]}(X; h) \le (3.203 + o(1))\,\Pi_{\mathbb{Z}[i]}(X; h)$.

- **Theorem 1.3 (Quantitative Chen's theorem in $\mathbb{Z}[i]$):**
  $$\pi_{1,2,\mathbb{Z}[i]}(X; h) \ge (1.1032 - o(1))\,\Pi_{\mathbb{Z}[i]}(X; h)$$
  at $\alpha = 0.1095$, using $\bm{\vartheta}^+ = \frac35$ on the Chen-switched upper-bound sum $T_3$ and the exact piecewise minimum $\min(\frac{1+t}{2}, 1 - \frac32 t)$ on $T_2$.

- **Theorem 1.4 (Smooth Gaussian integers at $5/8$ & consecutive smooth pairs):**
  Level of distribution **$X^{5/8 - \varepsilon}$** for $Y$-smooth Gaussian integers in arithmetic progressions with arbitrary $1$-bounded weights (absolute values), and $\#\{\mathrm{N}(\alpha) \le X : P^+(\alpha), P^+(\alpha + h) \le Y\} \ll_\varepsilon X\,\varrho(u)^{1 + 5/8 - \varepsilon}$.

## Repository Contents

- `paper/exponents_distribution_gaussian_primes.tex` & `.pdf` — Complete self-contained manuscript.
- `scripts/verify_exponents_distribution_Zi.py` & `_output.txt` — Independent Python/SymPy + finite $\mathbb{Z}[i]$ verification suite (`PY_EXIT=0`).
- `lean/ExponentsDistributionZi.lean` & `_compile.log` — Lean 4 + Mathlib formal certification (6 theorems, zero `sorry`, zero warnings, standard axioms only).
