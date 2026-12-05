# AGENTS.md — Scientific Rigor & Research Guidelines

**BitZeta** is an experimental mathematics project investigating how the binary representation of prime numbers interacts with their multiplicative and spectral structure, anchored in binary 1-bit parity ($s_2(p)$):

1. **Frontiers A & B (Analytic / Spectral):** Isolating the fractal Thue–Morse parity bias in primes by subtracting modular wheel null models ($Q = \prod p_i$), and analyzing a Riemann-style logarithmic spectrum twisted by $(-1)^{s_2(n)}$.
2. **Frontier C (Combinatorial / Graph-Theoretic):** Finding and certifying longest simple paths in the $k$-bit prime hypercube (edges at Hamming distance 1) using Pósa rotations, bipartite parity bounds, exact 2-core pendant-tree reduction, OR-Tools CP-SAT, and sparse HiGHS MILP (`scipy.optimize.milp`).

## Mandatory Scientific Rigor Rules
1. **Double verification:** Every mathematical claim, upper bound, sequence term, or witness path must be verified computationally (and by hand on small base cases), and every provenance claim in docs must match scripts and artifacts actually committed in this repository.
2. **Do not assume unverified premises:** Do NOT assume the Riemann Hypothesis is proven. All experiments in this repository are valid independently of the status of RH.
3. **Exact known bounds and citations:**
   - Under RH: $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\log x)$ and $|\psi(x) - x| = O(\sqrt{x}\log^2 x)$ (never $O(x\log x)$).
   - Lemke Oliver & Soundararajan (2016) is **conditional** on a quantitative Hardy–Littlewood $k$-tuple conjecture, with leading decay $\frac{\ln\ln x}{\ln x}$ (not $1/\ln x$).
   - Torquato et al. (2018) establishes **effective hyperuniformity** on rescaled finite windows (Bragg peaks arise from Ramanujan sums), not strict unrescaled hyperuniformity in the infinite limit.
   - Credit Malm (1993), Paulsen (2002), Hartley (2002), and Tao (2011) for the prime-maze graph, $\chi(p)$ parity, Hartley $t(p) = \lfloor A(p)/3 \rfloor$ sectors, and $p = 3$ central-sector bridge ($t \in \{-1, 0\}$ only).
4. **Null-model discipline (Frontiers A & B):** Never interpret raw binary prime bias or twisted spectral peaks as new structure without subtracting modular wheel null models ($Q = 6, 210, 30030, 510510$), checking both shifted $\sqrt{\pi}$ and Bernoulli $\sqrt{\sum q_n(1-q_n)}$ scales, and evaluating multi-trial family-wise permutation $p$-values (`p_FWE`) alongside analytical $\sigma_{\text{theo}}$.
5. **Independent witness verification (Frontier C):** Every candidate path produced by heuristics, CP-SAT, or MILP must pass `verify_chain()` (explicit `ValueError` checks active under `python -O`), and exported witness files must pass standalone trial-division read-back (`python -O scripts/prime_hypercube_milp.py --verify-witnesses ...`).

## Certified Reference Baseline (Phases 1–3)
- **Frontier C strict mode ($2^{k-1} \le p < 2^k$, `k = 1..19`):**
  - Prime counts: `0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795`
  - Step counts (`k = 2..19`): `1, 1, 0, 4, 2, 6, 4, 14, 16, 36, 50, 81, 151, 327, 369, 1096, 1465, 3794`
  - Committed certification tiers: `a(1..12)` three-engine (`DFS` + `CP-SAT` + `HiGHS`), `a(13..17)` two-engine (`CP-SAT` + `HiGHS`), `a(18..19)` `HiGHS` exact + standalone-verified witness chains (`witnesses_strict_k1_19.txt`).
- **Frontier C cumulative mode ($2 \le p < 2^k$, `k = 2..13`):**
  - Prime counts: `2, 4, 5, 10, 14, 20, 27, 53, 92, 146, 269, 429` (`bitzeta_cpsat_cumulative.json`).
- **Frontiers A & B scaling null (`bitzeta_ab_scaling.json`):**
  - Frontier A ($N = 10^7$): raw `-24.75` $\sigma_\pi$ collapses to `-1.92` $\sigma_\pi$ under `Q = 510510` (Fermat prime `17` wave).
  - Frontier B ($N \le 3\times 10^6$, 200-MC): `Q = 30030` family-wise `p_FWE = 0.841, 0.801, 0.751` (pure null noise).

## Research Roadmap (Next Milestones)
1. Close independent two-engine upper bounds for `a(18) = 1466` and `a(19) = 3795` (e.g., longer 2-core CP-SAT or SCIP/CBC cross-check).
2. Push strict $k$-bit certification to `k >= 20` using sparse 2-core HiGHS MILP (plus block-cut decomposition if needed).
3. Extend cumulative mode ($2 \le p < 2^k$) to `k >= 14` via `scripts/prime_hypercube_milp.py --mode cumulative`.
4. Prepare OEIS submission drafts for the strict (`a(1..19)`) and cumulative (`k = 2..13`) longest simple-path sequences alongside `witnesses_strict_k1_19.txt`.
