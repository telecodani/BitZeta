# BitZeta — Theoretical Framework & Verified Errata

## 1. Core Thread
Primality is base-independent, yet writing primes in base 2 exposes a structural friction between **additive powers of 2** and **multiplicative indivisibility**. Both research tracks in BitZeta are coupled through the parity of the binary Hamming weight $s_2(p)$ (the popcount of $p$):

- **Frontier A (Fractal Thue–Morse Bias / Shevelev–Newman):** Mauduit & Rivat (2010) proved asymptotic equidistribution between primes with even and odd $s_2(p)$. However, in finite cumulative sums, odd-popcount primes strongly dominate because multiples of $3$ exhibit an even-popcount bias of order $x^{\ln 3 / \ln 4} \approx x^{0.7925}$ (Newman, 1969), and primes avoid multiples of $3$. The open experimental question is how the residual $R_Q(x)$ behaves relative to $\sqrt{\pi(x)}$ once modular wheel filters $Q = \prod p_i$ are subtracted.
- **Frontier B (Twisted Logarithmic Spectrum):** Riemann's explicit formula decomposes $\psi(x)$ into harmonic waves over $\ln n$ at the zeta zero frequencies $\gamma_k$. Twisting the modularly centered von Mangoldt residual by the global bit-parity $(-1)^{s_2(n)}$ leaves the classical Dirichlet $L$-function framework; we test whether any spectral peaks survive above $\pm 3\sigma$ permutation noise and grow systematically with $N$.
- **Frontier C (Binary Prime Hypercube):** Consider the graph whose vertices are $k$-bit primes and whose edges connect primes differing in exactly one bit ($p \oplus q = 2^j$). Because flipping one bit flips the parity of $s_2(p)$, the graph is bipartite. The parity imbalance from Frontier A imposes an exact upper bound on any connected component with $E$ even-popcount and $O$ odd-popcount primes:
  $$L_{\max} \le 2\min(E, O) + \mathbf{1}_{E \neq O}$$
  further tightened by the **leaf lemma** (a simple path has at most 2 endpoints, so it can visit at most 2 degree-1 vertices).

## 2. Verified Errata (Corrections Applied to Initial Notes)
| Topic | Issue in Earlier Draft | Verified Correction |
|---|---|---|
| Riemann Hypothesis status | Claimed a verified Lean proof (Nov. 2026) as established fact. | **Do not use as a premise** without primary-source verification. All experiments are independent of RH. |
| Error bound under RH | Stated as $O(x\log x)$. | $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\log x)$ and $|\psi(x) - x| = O(\sqrt{x}\log^2 x)$. |
| Lemke Oliver & Soundararajan (2016) | Presented as unconditional theorem with $1/\ln x$ decay. | **Conditional** on Hardy–Littlewood $k$-tuples; leading decay is $\frac{\ln\ln x}{\ln x}$. |
| Prime X-ray diffraction (Torquato et al., 2018) | Equated directly with strict crystalline hyperuniformity. | **Effective hyperuniformity** on rescaled finite windows (Bragg peaks stem from Ramanujan sums). |
| Base table row $k = 3$ (strict) | Listed `0 / 2` with an inline note. | Exact parity split is **1 even / 1 odd**: `5 (101)` and `7 (111)`. |

## 3. Certified Base Table (Frontier C — Strict Mode, $2^{k-1} \le p < 2^k$)
| $k$ | Total Primes | Even / Odd Popcount | Max Primes | Max Steps | Verified Graph Structure |
|---:|---:|---:|---:|---:|---|
| 2 | 2 | 1 / 1 | 2 | 1 | `2 -> 3` |
| 3 | 2 | 1 / 1 | 2 | 1 | `5 -> 7` |
| 4 | 2 | 0 / 2 | 1 | 0 | `11`, `13` isolated ($11 \oplus 13 = 6$) |
| 5 | 5 | 3 / 2 | 5 | 4 | Hamiltonian path: `17 -> 19 -> 23 -> 31 -> 29` |
| 6 | 7 | 2 / 5 | 3 | 2 | Two disjoint stars centered on `43` and `53` |
| 7 | 13 | 5 / 8 | 7 | 6 | `83 -> 67 -> 71 -> 103 -> 101 -> 97 -> 113` |
