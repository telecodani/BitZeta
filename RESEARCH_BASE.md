# BitZeta — Theoretical Framework, Literature Audit & Methodological Safeguards

## 1. Core Thread
Primality is base-independent, yet writing primes in base 2 exposes a structural interplay between **additive powers of 2** and **multiplicative indivisibility**. Both research tracks in BitZeta are coupled through binary digit functionals of primes $p$:

- **Frontier A (Fractal Thue–Morse Bias / Shevelev–Newman):** Mauduit & Rivat (2010) proved asymptotic equidistribution between primes with even and odd binary popcount $s_2(p)$. In finite cumulative sums, odd-popcount primes dominate because multiples of $3$ exhibit an even-popcount bias of order $x^{\ln 3 / \ln 4} \approx x^{0.7925}$ (Newman, 1969), and primes avoid multiples of $3$. We test how the residual $R_Q(x)$ behaves relative to null random-walk scales once modular wheel filters $Q = \prod p_i$ are subtracted.
- **Frontier B (Twisted Logarithmic Spectrum):** Riemann's explicit formula decomposes $\psi(x)$ into harmonic waves over $\ln n$ at the zeta zero frequencies $\gamma_k$. Twisting the modularly centered von Mangoldt residual by $(-1)^{s_2(n)}$ leaves the classical Dirichlet $L$-function framework; we test whether any spectral peaks survive above family-wise Monte Carlo permutation noise and grow systematically with $N$.
- **Frontier C (Simple Paths in $P(n, 2)$ — [OEIS A401832](https://oeis.org/A401832)):** Let $P(n, 2)$ (`A145667`) denote the undirected graph whose vertices are the $n$-digit primes in base 2 ($2^{n-1} \le p < 2^n$) and whose edges connect primes differing in exactly one bit ($p \oplus q = 2^j$). Sequence **A401832** is defined as:
  > *"Maximum number of primes in a simple path of n-digit primes in base 2 where consecutive primes differ in exactly one bit."*
  On any connected component of $P(n, 2)$ with $E$ even-popcount and $O$ odd-popcount primes, bipartite parity alternation imposes
  ```math
  L_{\max} \le 2\min(E, O) + \mathbf{1}_{E \neq O},
  ```
  further tightened by pendant-tree reduction onto the 2-core (a simple path has at most two endpoints and therefore visits at most two degree-1 branches).

---

## 2. Historical Timeline, Prior Art & Citation Audit (Frontier C)

### Chronological Timeline
```math
\text{Erdős (1950)} \to \text{Cohen–Selfridge (1975)} \to \text{Malm (1993)} \to \text{Paulsen \& Hartley (2002)} \to \text{Clark (2009)} \to \text{Tao (2011)} \to \text{Branicky (2022)} \to \text{A401832 (2026)}
```

1. **Erdős (1950):** Introduced covering congruences to prove the existence of an infinite arithmetic progression of odd integers never representable in the form $2^k + p$.
2. **Cohen & Selfridge (1975):** Extended covering congruences to two-sided differences, constructing an arithmetic progression of odd numbers never of the form $p \pm 2^k$ together with an explicit 26-digit prime example; applying **Dirichlet's theorem** on primes in arithmetic progressions to their progression yields a positive proportion of primes isolated from all $p \pm 2^k$ neighbors.
3. **Malm (1993):** Studied the **power-of-2-difference graph** on primes (connecting $p$ and $q$ whenever $|p - q| = 2^j$, which allows binary carries such as $127 \to 131$ and therefore strictly contains $P(n, 2)$; Malm did not study $P(n, 2)$) and proved that it has infinitely many isolated vertices.
4. **Paulsen (2002) & Hartley (2002):**
   - **Paulsen (2002, Prop. 1; `Zbl 1160.11304`)** studied the binary prime number maze and established the mod-2 parity invariant $\chi(p) = \mathbf{1}_{p \equiv 2 \pmod 3} \oplus (s_2(p) \bmod 2)$ on primes $p > 3$.
   - **Hartley (2002, Theorem 3.2; `Zbl 1090.11008`)** refined Paulsen's invariant to an integer-valued band invariant via the alternating binary digit sum
     ```math
     A(p) = \sum_{j \ge 0} (-1)^j b_j = (\#\text{ 1-bits in even positions}) - (\#\text{ 1-bits in odd positions})
     ```
     (`A065359`). Because $A(p) \equiv p \not\equiv 0 \pmod 3$ for every prime $p > 3$ and flipping a single bit changes $A(p)$ by $\pm 1$ without crossing a multiple of $3$, the **Hartley band**
     ```math
     t(p) = \left\lfloor \frac{A(p)}{3} \right\rfloor \in \mathbb{Z}, \qquad \chi(p) = (t(p) + 1) \bmod 2 \quad (p > 3)
     ```
     is conserved across every single-bit transition on primes $p > 3$. Although Hartley stated Theorem 3.2 for directed prime mazes, the edge-by-edge argument carries over directly to the undirected graph $P(n, 2)$ for all $n \ge 3$. *(In cumulative mode $2 \le p < 2^n$, $p = 3$ satisfies $A(3) = 0$ and bridges only the two central bands $t = 0$ and $t = -1$, leaving outer bands such as $t = +1$ from `277` and $t = -2$ from `683` permanently disconnected; see `A065049`, `A065123`.)*
5. **Clark (2009):** Defined the fixed-width $n$-bit binary prime Hamming-1 graph $P(n, 2)$ in the OEIS, tabulating component counts (`A145667`) and component sizes (`A145668`).
6. **Tao (2011):** Proved unconditionally that in every base $b \ge 2$, a positive proportion of primes cannot have any single base-$b$ digit modified while remaining prime.
7. **Branicky (2022):** Computed `A353738` (maximum number of primes in a *shortest* path in $P(n, 2)$, motivated by the May 2022 FiveThirtyEight Riddler *"prime ladder"* puzzle).
8. **A401832 (2026):** Maximum number of primes in a *simple path* in $P(n, 2)$, computed exactly through $n = 19$.

### Citation Check Provenance
Citations of Paulsen (2002) and Hartley (2002) were checked on Dec 6, 2026 across zbMATH, Google Scholar, OpenAlex, and Semantic Scholar: Hartley (2002) is cited only by an unreadable 2012 document, and Paulsen (2002) is cited by Hartley (2002), Brothers (2024, passing mention on a different topic), and that same unreadable 2012 document.

---

## 3. Solver Provenance & Milestone 1 Telemetry (A401832, n = 1..19)

- **Confirmed `A401832` terms (`n = 1..19`):**
  `0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795`
  *(Step counts for `n = 2..19`: `1, 1, 0, 4, 2, 6, 4, 14, 16, 36, 50, 81, 151, 327, 369, 1096, 1465, 3794`; cumulative mode $2 \le p < 2^n$ for `n = 2..13`: `2, 4, 5, 10, 14, 20, 27, 53, 92, 146, 269, 429`.)*
- **Lower bounds (`a(2..19)`):** Verified independently without any solver via standalone trial-division, bit-width, uniqueness, and Hamming-1 checks on the explicit witness paths in `witnesses_strict_k1_19.txt`.
- **Upper-bound optimality provenance:**
  - **`a(1) = 0`:** Trivial (no 1-bit primes).
  - **`a(2..12)`:** Verified by three methods (exhaustive DFS in `scripts/prime_hypercube_dfs.py`, OR-Tools CP-SAT in `scripts/prime_hypercube_cpsat.py` / `bitzeta_cpsat_strict.json`, and HiGHS MILP in `scripts/prime_hypercube_milp.py` / `bitzeta_milp_strict.json`).
  - **`a(13..18)`:** Verified by two independent exact solvers (**HiGHS MILP** and **OR-Tools CP-SAT**), both running on the same shared, audited 2-core reduction (`scripts/prime_hypercube_milp.py`, SHA-256 `367e3efeb613cba927eb253e5639b43989eb408b771e96c98168a676208794d4`; Milestone 1 runner `scripts/milestone1_a18_cpsat.py`, SHA-256 `bcd103c53a3699c827e8f08c3b3ac38050cbee70eb2d7d92bc822462bea71175`; `a(13..16)` are also independently certified on the unreduced graph in `bitzeta_cpsat_strict.json`).
  - **`a(19) = 3795`:** Reproduced exact by **HiGHS MILP alone** (`32.62s`, `19` lazy subtour rounds in `results/m1_highs_telemetry_n17_19.json`, matching `bitzeta_milp_strict.json`).
- **Formal proof-certificate caveat:** OR-Tools CP-SAT v9.15.6755 emitted no checkable proof certificate (`LRAT_status: NA` in `results/m1_n18_twin1_band-1_lb1467_unsat.log`), so Milestone 1 provides an **independent exact recomputation** by a second solver rather than a formal proof certificate.
- **Milestone 1 key metrics (`commit f4304214`, clean worktree, AMD Ryzen 7 9800X3D, 8 workers, `results/`):**
  - **Twin #1 (`band_c = -1`, `3,487` primes, 2-core `1,656` vertices / `1,978` edges / `323` cycles, Case A/B `16/16`, contains the 1,466-prime witness):** Step 2 (`>= 1466`, witness-hinted satisfaction) returned `FEASIBLE` in `1.57s` (`0` branches); Step 4 (`>= 1467`, `maximize_with_target_lb`) returned `INFEASIBLE` in `283.94s` (`311,737` branches, `778` conflicts).
  - **Twin #2 (`band_c = 0`, `3,427` primes, 2-core `1,565` vertices / `1,829` edges / `265` cycles, Case A/B `20/19`):** Exact optimum is **`1367`** (HiGHS MILP, `3.51s`, `6` lazy rounds; note `1365` in an earlier 180s CP-SAT run was only a lower bound); Step 3 (`>= 1467`, `maximize_with_target_lb`) returned `INFEASIBLE` in `3.74s` (`60,555` branches, `0` conflicts). The remaining `2,068` components of $P(18, 2)$ satisfy $\max |C_i| = 246 \le 1466$.
  - **Step 5 HiGHS telemetry (`results/m1_highs_telemetry_n17_19.json`):** Reproduced exact optima at `n = 17` (`1097`, `2.32s`, `5` lazy rounds), `n = 18` Twin #1 (`1466`, `8.56s`, `14` lazy rounds), `n = 18` Twin #2 (`1367`, `3.51s`, `6` lazy rounds), and `n = 19` (`3795`, `32.62s`, `19` lazy rounds).

---

## 4. Upper-Bound Corollary, `n = 15..19` Table & Lower-Bound Conjecture

### Upper-Bound Corollary (*Not Yet Peer-Reviewed / Pending Expert Review*)
In the sources checked, we did not find an explicit sublinear upper bound recorded for simple paths in $P(n, 2)$. Combining **Hartley's (2002) Theorem 3.2** with **Martin, Mauduit & Rivat's (2019) Théorème 1** (*Propriétés locales des chiffres des nombres premiers*, *Journal of the Institute of Mathematics of Jussieu*, 18(1), 189–224; `doi:10.1017/S1474748017000044`) yields the following corollary (**not yet peer-reviewed / pending expert review**):

- For every $n \ge 3$ ($p > 3$), any connected component of $P(n, 2)$ lies inside a single Hartley band $t(p) = \lfloor A(p)/3 \rfloor$, giving the exact chain of inequalities
  ```math
  a(n) \le \text{giant component} \le \text{largest band}.
  ```
- Writing $p$ in base $4$, each base-4 digit $`d \in \{0, 1, 2, 3\}`$ contributes $0, +1, -1, 0$ to $A(p)$. Applying Martin–Mauduit–Rivat (2019, Théorème 1) to the strongly 4-additive function $g$ with digit weights $(0, 1, -1, 0)$, which satisfies $\gcd(g(1), g(2), g(3)) = 1$, among $n$-bit primes $\pi_n = \text{A036378}(n-1)$ ($p \not\equiv 0 \pmod 3$, two residue classes $3t + 1, 3t + 2$ per band, variance $n/4$) gives the asymptotic largest-band size
  ```math
  \text{largest band} \sim \sqrt{\frac{18}{\pi}} \, \frac{\pi_n}{\sqrt{n}} \approx 2.39 \, \frac{\pi_n}{\sqrt{n}},
  ```
  and consequently $a(n) = O(\pi_n / \sqrt{n})$.
- **Parity of $n$ (binomial band alignment):** Fixing $b_0 = b_{n-1} = 1$ ($n \ge 3$) distributes the $n - 2$ interior bits symmetrically: at **even $n$**, interior complementation maps $A \mapsto -A$, giving balanced twin bands $`t \in \{-1, 0\}`$ (e.g., `1,396` vs. `1,374` primes and giant components `987` vs. `907` at $n = 16$; `4,798` vs. `4,765` primes and giant components `3,487` vs. `3,427` at $n = 18$), whereas at **odd $n$**, $b_0 + b_{n-1} = 2$ centers $t = 0$ at the peak (`1,023` at $n = 15$; `3,379` at $n = 17$; `11,300` at $n = 19$).

### Confirmed `n = 15..19` Band, Giant-Component & Simple-Path Table

| $n$ | $n$-bit Primes $\pi_n$ | Largest Band | Giant Component (% of Band) | $a(n)$ (% of Giant, % of Band) |
|---:|---:|---:|---:|---:|
| 15 | 1,612 | 1,023 | 727 (71%) | 328 (45% of giant, 32% of band) |
| 16 | 3,030 | 1,396 | 987 (71%) | 370 (37% of giant, 26.5% of band) |
| 17 | 5,709 | 3,379 | 2,517 (74.5%) | 1,097 (44% of giant, 32% of band) |
| 18 | 10,749 | 4,798 | 3,487 (73%) | 1,466 (42% of giant, 31% of band) |
| 19 | 20,390 | 11,300 | 8,590 (76%) | 3,795 (44% of giant, 34% of band) |

### Lower-Bound Conjecture & Erdős–Rényi Heuristic
- **Conjecture (not found in the sources checked):** $a(n)$ remains a fixed positive fraction of the largest band as $n \to \infty$ (empirically ~27–34% across $n = 15..19$).
- **Heuristic giant-share model & prime-pairs barrier:** Treating prime survival inside the largest band via an Erdős–Rényi mean-degree match predicts a giant component containing ~70–75% of the band versus 71–76% observed for $n = 15..19$. This comparison is strictly a **heuristic** (not a proof), consistent with Hartley's (2002) remark expecting no further algebraic obstruction beyond the bands; proving any unconditional positive-fraction lower bound encounters the classical prime-pairs barrier for $(p, p \pm 2^k)$.

---

## 5. Mathematical Precision & Methodological Safeguards
- **Independence from the Riemann Hypothesis:** All computational experiments and combinatorics in this repository hold unconditionally and independently of the status of the Riemann Hypothesis (under RH, the classical prime-counting error bounds are $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\log x)$ and $|\psi(x) - x| = O(\sqrt{x}\log^2 x)$).
- **Prime residue transition biases:** Lemke Oliver & Soundararajan (2016) is conditional on a quantitative Hardy–Littlewood $k$-tuple conjecture, with leading asymptotic decay $\frac{\ln\ln x}{\ln x}$.
- **Prime diffraction & hyperuniformity:** Torquato, Zhang & De Courcy-Ireland (2018) establishes effective hyperuniformity on rescaled finite windows, where Bragg-like peaks arise arithmetically from Ramanujan sums.
- **Null-model discipline:** Modular wheel models ($Q = 6, 210, 30030, 510510$) must be subtracted and tested against Monte Carlo permutation controls and null random-walk scales before interpreting finite-sample binary prime bias or twisted logarithmic spectra.

---

## 6. Base-Case Table (P(n, 2), n = 1..7)
[OEIS A353738](https://oeis.org/A353738) (`OFFSET 1`, $a(1) = 0$) operates on the same graph $P(n, 2)$ ($2^{n-1} \le p < 2^n$) and counts vertices in the longest *shortest* path (maximum component diameter $+ 1$ for $n \ge 2$). [OEIS A401832](https://oeis.org/A401832) counts vertices in the longest *simple* path (`0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795` for $n = 1..19$). Both sequences agree for $n = 1..9$ (`0, 2, 2, 1, 5, 3, 7, 5, 15`), where every connected component of $P(n, 2)$ is a tree (`2-Core = 0`), and first differ at $n = 10$ (`15` in `A353738` vs. `17` in `A401832`), where the first cycle appears:

| $n$ | Total Primes | Even / Odd Popcount | `A401832(n)` | Max Steps | Verified $P(n, 2)$ Structure |
|---:|---:|---:|---:|---:|---|
| 1 | 0 | 0 / 0 | 0 | 0 | Empty ($[1, 2)$ contains no primes) |
| 2 | 2 | 1 / 1 | 2 | 1 | `2 -> 3` |
| 3 | 2 | 1 / 1 | 2 | 1 | `5 -> 7` ($t = -1$) |
| 4 | 2 | 0 / 2 | 1 | 0 | `11` ($t = 0$), `13` ($t = 0$) isolated ($11 \oplus 13 = 6$) |
| 5 | 5 | 3 / 2 | 5 | 4 | Hamiltonian simple path ($t = 0$): `17 -> 19 -> 23 -> 31 -> 29` |
| 6 | 7 | 2 / 5 | 3 | 2 | Disjoint stars: center `43` ($t = -1$) and center `53` ($t = 0$) |
| 7 | 13 | 5 / 8 | 7 | 6 | Simple path ($t = 0$): `83 -> 67 -> 71 -> 103 -> 101 -> 97 -> 113` |

---

## 7. Key References
- **Erdős, P. (1950).** On integers of the form $2^k + p$ and some related problems. *Summa Brasiliensis Mathematicae*, 2, 113–123.
- **Newman, D. J. (1969).** On the number of binary digits in a multiple of three. *Proceedings of the AMS*, 21(3), 719–721.
- **Cohen, F., & Selfridge, J. L. (1975).** Not every number is the sum or difference of two prime powers. *Mathematics of Computation*, 29(129), 79–81.
- **Malm, D. E. G. (1993).** A graph of primes. *Mathematics Magazine*, 66(5), 317–320. `doi:10.1080/0025570x.1993.11996155`
- **Paulsen, W. (2002).** The prime number maze. *The Fibonacci Quarterly*, 40(3), 272–279. `doi:10.1080/00150517.2002.12428657`, `Zbl 1160.11304`
- **Hartley, M. I. (2002).** Partitions in the prime number maze. *Acta Arithmetica*, 105(3), 227–238. `doi:10.4064/aa105-3-2`, `Zbl 1090.11008`
- **Mauduit, C., & Rivat, J. (2010).** Sur un problème de Gelfond: la somme des chiffres des nombres premiers. *Annals of Mathematics*, 171(3), 1591–1646.
- **Tao, T. (2011).** A remark on primality testing and decimal expansions. *Journal of the Australian Mathematical Society*, 91(3), 405–413. `doi:10.1017/S1446788712000043`
- **Lemke Oliver, R. J., & Soundararajan, K. (2016).** Unexpected biases in the distribution of consecutive primes. *PNAS*, 113(31), E4446–E4454.
- **Torquato, S., Zhang, G., & De Courcy-Ireland, M. (2018).** Uncovering multiscale order in the prime numbers via scattering. *J. Stat. Mech.*, 2018(9), 093401.
- **Martin, B., Mauduit, C., & Rivat, J. (2019).** *Propriétés locales des chiffres des nombres premiers*. *Journal of the Institute of Mathematics of Jussieu*, 18(1), 189–224. `doi:10.1017/S1474748017000044`
- **OEIS Entries:** [A036378](https://oeis.org/A036378) (count of primes in $(2^n, 2^{n+1}]$), [A065049](https://oeis.org/A065049), [A065123](https://oeis.org/A065123), [A065359](https://oeis.org/A065359) (binary prime-maze connectivity and alternating bit sum), [A145667](https://oeis.org/A145667) & [A145668](https://oeis.org/A145668) (Clark, 2009, component counts and sizes of $P(n, 2)$), [A353738](https://oeis.org/A353738) (Branicky, 2022, longest shortest path in $P(n, 2)$), and [A401832](https://oeis.org/A401832) (longest simple path in $P(n, 2)$).
