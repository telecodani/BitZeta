# BitZeta — Theoretical Framework & Methodological Safeguards

## 1. Core Thread
Primality is base-independent, yet writing primes in base 2 exposes a structural friction between **additive powers of 2** and **multiplicative indivisibility**. Both research tracks in BitZeta are coupled through the parity of the binary Hamming weight $s_2(p)$ (the popcount of $p$):

- **Frontier A (Fractal Thue–Morse Bias / Shevelev–Newman):** Mauduit & Rivat (2010) proved asymptotic equidistribution between primes with even and odd $s_2(p)$. However, in finite cumulative sums, odd-popcount primes strongly dominate because multiples of $3$ exhibit an even-popcount bias of order $x^{\ln 3 / \ln 4} \approx x^{0.7925}$ (Newman, 1969), and primes avoid multiples of $3$. The open experimental question is how the residual $R_Q(x)$ behaves relative to $\sqrt{\pi(x)}$ once modular wheel filters $Q = \prod p_i$ are subtracted.
- **Frontier B (Twisted Logarithmic Spectrum):** Riemann's explicit formula decomposes $\psi(x)$ into harmonic waves over $\ln n$ at the zeta zero frequencies $\gamma_k$. Twisting the modularly centered von Mangoldt residual by the global bit-parity $(-1)^{s_2(n)}$ leaves the classical Dirichlet $L$-function framework; we test whether any spectral peaks survive above family-wise permutation noise and grow systematically with $N$.
- **Frontier C (Binary Prime Hypercube):** Consider the graph whose vertices are $k$-bit primes and whose edges connect primes differing in exactly one bit ($p \oplus q = 2^j$). Because flipping one bit flips the parity of $s_2(p)$, the graph is bipartite. The parity imbalance from Frontier A imposes an exact upper bound on any connected component with $E$ even-popcount and $O$ odd-popcount primes:
  $$L_{\max} \le 2\min(E, O) + \mathbf{1}_{E \neq O}$$
  further tightened by the **leaf lemma** (a simple path has at most 2 endpoints, so it can visit at most 2 degree-1 vertices).

### Algebraic Sector Invariant (Strict Mode $k \ge 3$)
For any two primes $p, q > 3$ connected by a Hamming-1 edge ($|p - q| = 2^j$), $2^j \not\equiv 0 \pmod 3$ forces $p \not\equiv q \pmod 3$, so every edge simultaneously flips $p \bmod 3 \in \{1, 2\}$ and $s_2(p) \bmod 2 \in \{0, 1\}$. Consequently,
$$\chi(p) = \mathbf{1}_{p \equiv 2 \pmod 3} \oplus \big(s_2(p) \bmod 2\big) \in \{0, 1\}$$
is an **exact invariant** across every edge of the strict $k$-bit prime hypercube ($k \ge 3$), partitioning the graph into two completely disconnected sectors. At **even $k$**, complementing the $k-2$ interior bits maps $p \mapsto -p \pmod 3$ while preserving $s_2(p) \bmod 2$, producing **twin giant components** (`k = 12`: `82` vs. `76`; `k = 14`: `325` vs. `278`; `k = 16`: `987` vs. `907`), whereas at **odd $k$** one sector dominates (`k = 13`: `202` vs. `21`; `k = 15`: `727` vs. `145`). In cumulative mode ($2 \le p < 2^k$), the prime $p = 3$ ($3 \equiv 0 \pmod 3$) acts as the unique bridge uniting both $\chi$-sectors into a single giant component.

## 2. Mathematical Precision & Methodological Safeguards
- **Independence from the Riemann Hypothesis:** All computational experiments and combinatorics in this repository hold unconditionally and independently of the status of the Riemann Hypothesis (under RH, the classical prime-counting error bounds are $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\log x)$ and $|\psi(x) - x| = O(\sqrt{x}\log^2 x)$).
- **Prime residue transition biases:** Lemke Oliver & Soundararajan (2016) is conditional on a quantitative Hardy–Littlewood $k$-tuple conjecture, with leading asymptotic decay $\frac{\ln\ln x}{\ln x}$.
- **Prime diffraction & hyperuniformity:** Torquato, Zhang & De Courcy-Ireland (2018) establishes effective hyperuniformity on rescaled finite windows, where Bragg-like peaks arise arithmetically from Ramanujan sums.
- **Null-model discipline:** Modular wheel models ($Q = 6, 210, 30030, 510510$) must be subtracted and tested against Monte Carlo permutation controls and null random-walk scales before interpreting finite-sample binary prime bias or twisted logarithmic spectra.

## 3. Certified Base Table (Frontier C — Strict Mode, $2^{k-1} \le p < 2^k$)
[OEIS A353738](https://oeis.org/A353738) (`OFFSET 1`, $a(1) = 0$) operates on the **exact same strict $k$-bit binary prime Hamming-1 graph** ($2^{k-1} \le p < 2^k$) and measures the vertex count of the **longest shortest path** (*optimal prime ladder*, i.e., maximum component geodesic diameter $+ 1$). BitZeta measures the vertex count of the **longest simple (non-self-intersecting) path** on the same graph. Both sequences coincide identically for $k = 1..9$ (`0, 2, 2, 1, 5, 3, 7, 5, 15`) where every connected component is acyclic (`2-Core = 0`), and diverge at $k = 10$ (`15` in A353738 vs. `17` simple-path vertices) on the emergence of the first 6-cycle:

| $k$ | Total Primes | Even / Odd Popcount | Max Primes | Max Steps | Verified Graph Structure |
|---:|---:|---:|---:|---:|---|
| 1 | 0 | 0 / 0 | 0 | 0 | Empty ($[1, 2)$ contains no primes) |
| 2 | 2 | 1 / 1 | 2 | 1 | `2 -> 3` |
| 3 | 2 | 1 / 1 | 2 | 1 | `5 -> 7` |
| 4 | 2 | 0 / 2 | 1 | 0 | `11`, `13` isolated ($11 \oplus 13 = 6$) |
| 5 | 5 | 3 / 2 | 5 | 4 | Hamiltonian path: `17 -> 19 -> 23 -> 31 -> 29` |
| 6 | 7 | 2 / 5 | 3 | 2 | Two disjoint stars centered on `43` and `53` |
| 7 | 13 | 5 / 8 | 7 | 6 | `83 -> 67 -> 71 -> 103 -> 101 -> 97 -> 113` |
