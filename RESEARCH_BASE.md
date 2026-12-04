# BitZeta — Theoretical Framework & Methodological Safeguards

## 1. Core Thread
Primality is base-independent, yet writing primes in base 2 exposes a structural friction between **additive powers of 2** and **multiplicative indivisibility**. Both research tracks in BitZeta are coupled through the parity of the binary Hamming weight $s_2(p)$ (the popcount of $p$):

- **Frontier A (Fractal Thue–Morse Bias / Shevelev–Newman):** Mauduit & Rivat (2010) proved asymptotic equidistribution between primes with even and odd $s_2(p)$. However, in finite cumulative sums, odd-popcount primes strongly dominate because multiples of $3$ exhibit an even-popcount bias of order $x^{\ln 3 / \ln 4} \approx x^{0.7925}$ (Newman, 1969), and primes avoid multiples of $3$. The open experimental question is how the residual $R_Q(x)$ behaves relative to $\sqrt{\pi(x)}$ once modular wheel filters $Q = \prod p_i$ are subtracted.
- **Frontier B (Twisted Logarithmic Spectrum):** Riemann's explicit formula decomposes $\psi(x)$ into harmonic waves over $\ln n$ at the zeta zero frequencies $\gamma_k$. Twisting the modularly centered von Mangoldt residual by the global bit-parity $(-1)^{s_2(n)}$ leaves the classical Dirichlet $L$-function framework; we test whether any spectral peaks survive above $\pm 3\sigma$ permutation noise and grow systematically with $N$.
- **Frontier C (Binary Prime Hypercube):** Consider the graph whose vertices are $k$-bit primes and whose edges connect primes differing in exactly one bit ($p \oplus q = 2^j$). Because flipping one bit flips the parity of $s_2(p)$, the graph is bipartite. The parity imbalance from Frontier A imposes an exact upper bound on any connected component with $E$ even-popcount and $O$ odd-popcount primes:
  $$L_{\max} \le 2\min(E, O) + \mathbf{1}_{E \neq O}$$
  further tightened by the **leaf lemma** (a simple path has at most 2 endpoints, so it can visit at most 2 degree-1 vertices).

## 2. Mathematical Precision & Methodological Safeguards
- **Independence from the Riemann Hypothesis:** All computational experiments and combinatorics in this repository hold unconditionally and independently of the status of the Riemann Hypothesis (under RH, the classical prime-counting error bounds are $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\log x)$ and $|\psi(x) - x| = O(\sqrt{x}\log^2 x)$).
- **Prime residue transition biases:** Lemke Oliver & Soundararajan (2016) is conditional on a quantitative Hardy–Littlewood $k$-tuple conjecture, with leading asymptotic decay $\frac{\ln\ln x}{\ln x}$.
- **Prime diffraction & hyperuniformity:** Torquato, Zhang & De Courcy-Ireland (2018) establishes effective hyperuniformity on rescaled finite windows, where Bragg-like peaks arise arithmetically from Ramanujan sums.
- **Null-model discipline:** Modular wheel models ($Q = 6, 210, 30030$) must be subtracted and tested against $\pm 3\sigma$ permutation controls and the $\sqrt{\pi(x)}$ random-walk scale before interpreting finite-sample binary prime bias or twisted logarithmic spectra.

## 3. Certified Base Table (Frontier C — Strict Mode, $2^{k-1} \le p < 2^k$)
Companion to [OEIS A353738](https://oeis.org/A353738) (`OFFSET 1`, $a(1) = 0$ since no primes lie in $[1, 2)$). While A353738 tracks cumulative primes $p < 2^k$, strict mode restricts vertices to exact $k$-bit primes $2^{k-1} \le p < 2^k$:

| $k$ | Total Primes | Even / Odd Popcount | Max Primes | Max Steps | Verified Graph Structure |
|---:|---:|---:|---:|---:|---|
| 1 | 0 | 0 / 0 | 0 | 0 | Empty ($[1, 2)$ contains no primes) |
| 2 | 2 | 1 / 1 | 2 | 1 | `2 -> 3` |
| 3 | 2 | 1 / 1 | 2 | 1 | `5 -> 7` |
| 4 | 2 | 0 / 2 | 1 | 0 | `11`, `13` isolated ($11 \oplus 13 = 6$) |
| 5 | 5 | 3 / 2 | 5 | 4 | Hamiltonian path: `17 -> 19 -> 23 -> 31 -> 29` |
| 6 | 7 | 2 / 5 | 3 | 2 | Two disjoint stars centered on `43` and `53` |
| 7 | 13 | 5 / 8 | 7 | 6 | `83 -> 67 -> 71 -> 103 -> 101 -> 97 -> 113` |
