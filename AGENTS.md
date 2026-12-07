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
   - Credit Erdős (1950) and Cohen & Selfridge (1975) for covering congruences on $p \pm 2^k$ (plus Dirichlet's theorem for positive-proportion isolated primes), Malm (1993) for the power-of-2-difference prime graph ($|p - q| = 2^j$, strictly containing $P(n, 2)$), Paulsen (2002, `Zbl 1160.11304`) for $\chi(p)$, Hartley (2002, Theorem 3.2, `Zbl 1090.11008`) for the $t(p) = \lfloor A(p)/3 \rfloor$ band invariant and $p = 3$ central-band bridge, Clark (2009) for $P(n, 2)$ (`A145667`), Tao (2011) for base-$b$ digit isolation, Branicky (2022) for `A353738`, and Martin–Mauduit–Rivat (2019, Théorème 1, *Propriétés locales des chiffres des nombres premiers*, *J. Inst. Math. Jussieu* 18(1), 2019; `doi:10.1017/S1474748017000044`) alongside Hartley (2002, Theorem 3.2) for the $O(\pi_n/\sqrt{n})$ band-size corollary.
4. **Null-model discipline (Frontiers A & B):** Never interpret raw binary prime bias or twisted spectral peaks as new structure without subtracting modular wheel null models ($Q = 6, 210, 30030, 510510$), checking both shifted $\sqrt{\pi}$ and Bernoulli $\sqrt{\sum q_n(1-q_n)}$ scales, and evaluating multi-trial family-wise permutation $p$-values (`p_FWE`) alongside analytical $\sigma_{\text{theo}}$.
5. **Independent witness verification (Frontier C):** Every candidate path produced by heuristics, CP-SAT, or MILP must pass `verify_chain()` (explicit `ValueError` checks active under `python -O`), and exported witness files must pass standalone trial-division read-back (`python -O scripts/prime_hypercube_milp.py --verify-witnesses ...`).

## Certified Reference Baseline (Phases 1–3)
- **Frontier C strict mode ($2^{k-1} \le p < 2^k$, `k = 1..19`):**
  - Prime counts: `0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795`
  - Step counts (`k = 2..19`): `1, 1, 0, 4, 2, 6, 4, 14, 16, 36, 50, 81, 151, 327, 369, 1096, 1465, 3794`
  - Committed certification tiers (`A401832`): `a(1) = 0` trivial; `a(2..12)` three methods (`DFS` + `CP-SAT` + `HiGHS`); `a(13..18)` two independent exact solvers (`HiGHS MILP` + `OR-Tools CP-SAT` on the shared audited 2-core reduction, `LRAT_status: NA`); `a(19) = 3795` `HiGHS MILP` exact (`32.62s`, `19` lazy rounds) + standalone-verified witness paths (`witnesses_strict_k1_19.txt`).
- **Frontier C cumulative mode ($2 \le p < 2^k$, `k = 2..13`):**
  - Prime counts: `2, 4, 5, 10, 14, 20, 27, 53, 92, 146, 269, 429` (`bitzeta_cpsat_cumulative.json`).
- **Frontiers A & B scaling null (`bitzeta_ab_scaling.json`):**
  - Frontier A ($N = 10^7$): raw `-24.75` $\sigma_\pi$ collapses to `-1.92` $\sigma_\pi$ under `Q = 510510` (Fermat prime `17` wave).
  - Frontier B ($N \le 3\times 10^6$, 200-MC): `Q = 30030` family-wise `p_FWE = 0.841, 0.801, 0.751` (pure null noise).

## Research Roadmap (Next Milestones)
1. Close an independent second-solver upper bound for `a(19) = 3795` (`a(18) = 1466` closed via Milestone 1 2-core CP-SAT in `283.94s`).
2. Push strict $n$-bit certification to `n >= 20` using sparse 2-core HiGHS MILP (plus block-cut decomposition if needed).
3. Extend cumulative mode ($2 \le p < 2^n$) to `n >= 14` via `scripts/prime_hypercube_milp.py --mode cumulative`.
4. Maintain OEIS `A401832` (`n = 1..19`) and prepare cumulative (`n = 2..13`) longest simple-path documentation alongside `witnesses_strict_k1_19.txt`.
