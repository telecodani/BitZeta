# BitZeta — Theoretical Framework, Prior Art & Methodological Safeguards

## 1. Core Thread
Primality is base-independent, yet writing primes in base 2 exposes a structural friction between **additive powers of 2** and **multiplicative indivisibility**. Both research tracks in BitZeta are coupled through the parity of the binary Hamming weight $s_2(p)$ (the popcount of $p$):

- **Frontier A (Fractal Thue–Morse Bias / Shevelev–Newman):** Mauduit & Rivat (2010) proved asymptotic equidistribution between primes with even and odd $s_2(p)$. However, in finite cumulative sums, odd-popcount primes strongly dominate because multiples of $3$ exhibit an even-popcount bias of order $x^{\ln 3 / \ln 4} \approx x^{0.7925}$ (Newman, 1969), and primes avoid multiples of $3$. The open experimental question is how the residual $R_Q(x)$ behaves relative to null random-walk scales once modular wheel filters $Q = \prod p_i$ are subtracted.
- **Frontier B (Twisted Logarithmic Spectrum):** Riemann's explicit formula decomposes $\psi(x)$ into harmonic waves over $\ln n$ at the zeta zero frequencies $\gamma_k$. Twisting the modularly centered von Mangoldt residual by the global bit-parity $(-1)^{s_2(n)}$ leaves the classical Dirichlet $L$-function framework; we test whether any spectral peaks survive above family-wise Monte Carlo permutation noise and grow systematically with $N$.
- **Frontier C (Binary Prime Hypercube):** Consider the graph whose vertices are $k$-bit primes and whose edges connect primes differing in exactly one bit ($p \oplus q = 2^j$, a bipartite subgraph of the power-of-two prime difference graph introduced by Malm, 1993). On any connected component with $E$ even-popcount and $O$ odd-popcount primes, parity alternation imposes an exact upper bound:
  $$L_{\max} \le 2\min(E, O) + \mathbf{1}_{E \neq O}$$
  further tightened by the **leaf lemma** (a simple path has at most 2 endpoints, so it can visit at most 2 degree-1 vertices).

### Hartley Sectors, Paulsen Parity & Fixed-Bit-Length Structure (Frontier C)
- **Prior Art on Disconnected Sectors & Bridges:**
  - **Malm (1993)** introduced the graph on primes connected when $|p - q| = 2^j$.
  - **Paulsen (2002, Prop. 1)** analyzed the binary "prime number maze" and established the mod-2 parity invariant $\chi(p) = \mathbf{1}_{p \equiv 2 \pmod 3} \oplus (s_2(p) \bmod 2)$ on primes $p > 3$.
  - **Hartley (2002, Theorems 3.1–3.3)** established the finer integer-valued invariant via the alternating binary digit sum
    $$A(p) = \sum_{j \ge 0} (-1)^j b_j = (\#\text{ 1-bits in even positions}) - (\#\text{ 1-bits in odd positions})$$
    Since $A(p) \equiv p \not\equiv 0 \pmod 3$ for every prime $p > 3$ and single-bit flips change $A(p)$ by $\pm 1$ without crossing multiples of $3$, the **Hartley sector**
    $$t(p) = \left\lfloor \frac{A(p)}{3} \right\rfloor \in \mathbb{Z}, \qquad \chi(p) = (t(p) + 1) \bmod 2 \quad (p > 3)$$
    is strictly conserved across every Hamming-1 edge on primes $p > 3$. Hartley proved that the graph has infinitely many disconnected components in every base $b > 1$, and identified the exact bridge role of $p = 3$: because $A(3) = 0$, **in cumulative mode ($2 \le p < 2^k$), $p = 3$ bridges ONLY the two central Hartley sectors ($t = 0$ and $t = -1$)**, whereas outer sectors such as $t = +1$ (smallest prime `277`, $A(277) = 4$) and $t = -2$ (smallest prime `683`, $A(683) = -4$) remain permanently disconnected even in cumulative mode (see also [OEIS A065049](https://oeis.org/A065049), [A065123](https://oeis.org/A065123), and [A065359](https://oeis.org/A065359)).
  - **Tao (2011)** proved unconditionally that a positive proportion of primes are completely isolated in every base.

- **BitZeta's Fixed-Bit-Length Contributions:**
  1. **Uncataloged Exact Simple-Path Sequences & Multi-Engine Provenance:** Machine-verified exact longest simple-path sequences for strict $k$-bit mode ($k = 1..19$, `0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795`; step counts for $k = 2..19$: `1, 1, 0, 4, 2, 6, 4, 14, 16, 36, 50, 81, 151, 327, 369, 1096, 1465, 3794`, archived in `witnesses_strict_k1_19.txt` and `bitzeta_milp_strict.json` via `scripts/prime_hypercube_milp.py`) and cumulative mode ($k = 2..13$, `2, 4, 5, 10, 14, 20, 27, 53, 92, 146, 269, 429`):
     - `a(1..12)`: three-engine exact agreement strictly from committed scripts (`a(1) = 0` empty range; `k = 2..9` acyclic trees via exact 2-pass BFS; `k = 2..12` via pure-Python exhaustive bitmask DFS in `scripts/prime_hypercube_dfs.py`, OR-Tools CP-SAT in `bitzeta_cpsat_strict.json`, and 2-core HiGHS MILP in `bitzeta_milp_strict.json`).
     - `a(13..17)`: two-engine exact certification (OR-Tools CP-SAT via `bitzeta_cpsat_strict.json` for `k = 13..16` and 2-core CP-SAT cross-check in `bitzeta_milp_strict.json` for `k = 17` + sparse 2-core HiGHS MILP in `bitzeta_milp_strict.json`).
     - `a(18) = 1466`: HiGHS MILP exact (solving both mirror twins: $t = -1 \to 1466$, $t = 0 \to 1367$) + independently verified `1,466`-prime witness chain. A 180 s 2-core CP-SAT cross-check gave consistent but non-closing bounds (Twin #1: best `1462` / UB `1468`; Twin #2: best `1365` / UB `1368`), so `a(18)` is not yet two-engine certified.
     - `a(19) = 3795`: HiGHS MILP exact (`~33s`, 19 lazy subtour rounds) + independently verified `3,795`-prime witness chain (single-engine upper bound so far).
  2. **Fixed-$k$ Binomial Sector Combinatorics:** Restricting to strict $k$-bit integers ($b_0 = b_{k-1} = 1$, $k \ge 3$) fixes boundary contributions to $A$ and distributes the $k - 2$ interior bits binomially as $\binom{k-2}{\cdot}$. At **even $k$**, interior bit-complementation maps $A \mapsto -A$, giving identical binomial candidate counts to the mirror pair $t = 0$ ($A \in \{1, 2\}$) and $t = -1$ ($A \in \{-2, -1\}$) and explaining **twin giant components** (`k = 12`: `82` vs. `76`; `k = 14`: `325` vs. `278`; `k = 16`: `987` vs. `907`; `k = 18`: `3,487` vs. `3,427`). At **odd $k$**, $b_0 + b_{k-1}$ shifts $A$ by $+2$, placing $t = 0$ at the central peak of Pascal's triangle flanked by a symmetric twin pair $t = -1$ and $t = +1$ (`k = 13`: `202` vs. `21`/`20`; `k = 15`: `727` vs. `145`/`87`; `k = 17`: `2,517`; `k = 19`: `8,590`), with the coarse $0$ vs. $2 \cdot 3^{(k-3)/2}$ $\chi$-candidate imbalance following as an elementary corollary.
  3. **Heuristic $O(k^{-1/2})$ Packing Ceiling:** Because any simple path in strict mode ($k \ge 3$) is trapped inside a single Hartley sector whose conditional binomial share of $\not\equiv 0 \pmod 3$ odd $k$-bit integers peaks at $\sim 3\sqrt{2 / (\pi k)}$, the longest simple-path fraction $a(k) / \pi_k$ decays heuristically as $O(k^{-1/2})$ (conditional on sector equidistribution), rather than scaling linearly with $\pi_k$.

## 2. Mathematical Precision & Methodological Safeguards
- **Independence from the Riemann Hypothesis:** All computational experiments and combinatorics in this repository hold unconditionally and independently of the status of the Riemann Hypothesis (under RH, the classical prime-counting error bounds are $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\log x)$ and $|\psi(x) - x| = O(\sqrt{x}\log^2 x)$).
- **Prime residue transition biases:** Lemke Oliver & Soundararajan (2016) is conditional on a quantitative Hardy–Littlewood $k$-tuple conjecture, with leading asymptotic decay $\frac{\ln\ln x}{\ln x}$.
- **Prime diffraction & hyperuniformity:** Torquato, Zhang & De Courcy-Ireland (2018) establishes effective hyperuniformity on rescaled finite windows, where Bragg-like peaks arise arithmetically from Ramanujan sums.
- **Null-model discipline:** Modular wheel models ($Q = 6, 210, 30030, 510510$) must be subtracted and tested against Monte Carlo permutation controls and null random-walk scales before interpreting finite-sample binary prime bias or twisted logarithmic spectra.

## 3. Certified Base Table (Frontier C — Strict Mode, $2^{k-1} \le p < 2^k$)
[OEIS A353738](https://oeis.org/A353738) (`OFFSET 1`, $a(1) = 0$) operates on the **exact same strict $k$-bit binary prime Hamming-1 graph** ($2^{k-1} \le p < 2^k$) and measures the vertex count of the **longest shortest path** (*optimal prime ladder*, i.e., maximum component geodesic diameter $+ 1$). BitZeta measures the vertex count of the **longest simple (non-self-intersecting) path** on the same graph (`0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795` for $k = 1..19$). Both sequences coincide identically for $k = 1..9$ (`0, 2, 2, 1, 5, 3, 7, 5, 15`) where every connected component is acyclic (`2-Core = 0`), and diverge at $k = 10$ (`15` in A353738 vs. `17` simple-path vertices) on the emergence of the first 6-cycle:

| $k$ | Total Primes | Even / Odd Popcount | Max Primes | Max Steps | Verified Graph Structure |
|---:|---:|---:|---:|---:|---|
| 1 | 0 | 0 / 0 | 0 | 0 | Empty ($[1, 2)$ contains no primes) |
| 2 | 2 | 1 / 1 | 2 | 1 | `2 -> 3` |
| 3 | 2 | 1 / 1 | 2 | 1 | `5 -> 7` ($t = -1$) |
| 4 | 2 | 0 / 2 | 1 | 0 | `11` ($t = 0$), `13` ($t = 0$) isolated ($11 \oplus 13 = 6$) |
| 5 | 5 | 3 / 2 | 5 | 4 | Hamiltonian path ($t = 0$): `17 -> 19 -> 23 -> 31 -> 29` |
| 6 | 7 | 2 / 5 | 3 | 2 | Disjoint stars: center `43` ($t = -1$) and center `53` ($t = 0$) |
| 7 | 13 | 5 / 8 | 7 | 6 | `83 -> 67 -> 71 -> 103 -> 101 -> 97 -> 113` ($t = 0$) |

## 4. Key References
- **Malm, D. E. G. (1993).** A graph of primes. *Mathematics Magazine*, 66(5), 317–320. `doi:10.1080/0025570x.1993.11996155`
- **Newman, D. J. (1969).** On the number of binary digits in a multiple of three. *Proceedings of the AMS*, 21(3), 719–721.
- **Paulsen, W. (2002).** The prime number maze. *The Fibonacci Quarterly*, 40(3), 272–279. `doi:10.1080/00150517.2002.12428657`
- **Hartley, M. I. (2002).** On the connectedness of the prime number graph. *Acta Arithmetica*, 105(3), 227–238. `doi:10.4064/aa105-3-2`
- **Mauduit, C., & Rivat, J. (2010).** Sur un problème de Gelfond: la somme des chiffres des nombres premiers. *Annals of Mathematics*, 171(3), 1591–1646.
- **Tao, T. (2011).** A remark on primality testing and decimal expansions. *Journal of the Australian Mathematical Society*, 91(3), 405–413. `doi:10.1017/S1446788712000043`
- **Lemke Oliver, R. J., & Soundararajan, K. (2016).** Unexpected biases in the distribution of consecutive primes. *PNAS*, 113(31), E4446–E4454.
- **Torquato, S., Zhang, G., & De Courcy-Ireland, M. (2018).** Uncovering multiscale order in the prime numbers via scattering. *J. Stat. Mech.*, 2018(9), 093401.
- **OEIS Related Entries:** [A065049](https://oeis.org/A065049), [A065123](https://oeis.org/A065123), [A065359](https://oeis.org/A065359) (base-2 prime maze connectivity and isolated primes), and [A353738](https://oeis.org/A353738) (longest $n$-bit optimal prime ladder).
