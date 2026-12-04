# AGENTS.md — Context & Rigor Rules for Antigravity

**BitZeta** is an experimental mathematics project investigating how the binary representation of prime numbers interacts with their multiplicative and spectral structure, anchored in binary 1-bit parity ($s_2(p)$):

1. **Frontiers A & B (Analytic / Spectral):** Isolating the fractal Thue–Morse parity bias in primes by subtracting modular wheel null models ($Q = \prod p_i$), and analyzing a Riemann-style logarithmic spectrum twisted by $(-1)^{s_2(n)}$.
2. **Frontier C (Combinatorial / Graph-Theoretic):** Finding and certifying longest simple paths in the $k$-bit prime hypercube (edges at Hamming distance 1) using Pósa rotations, bipartite parity bounds, and OR-Tools CP-SAT to benchmark and extend OEIS sequences.

## Mandatory Scientific Rigor Rules
1. **Double verification:** Every mathematical claim, upper bound, sequence term, or witness path must be verified computationally (and by hand on small base cases).
2. **Do not assume unverified premises:** Do NOT assume the Riemann Hypothesis is proven (an earlier draft referenced an unverified Lean proof claim). All experiments in this repository are valid independently of the status of RH.
3. **Exact known bounds and citations:**
   - Under RH: $|\pi(x) - \operatorname{Li}(x)| = O(\sqrt{x}\log x)$ and $|\psi(x) - x| = O(\sqrt{x}\log^2 x)$ (never $O(x\log x)$).
   - Lemke Oliver & Soundararajan (2016) is **conditional** on a quantitative Hardy–Littlewood $k$-tuple conjecture, with leading decay $\frac{\ln\ln x}{\ln x}$ (not $1/\ln x$).
   - Torquato et al. (2018) establishes **effective hyperuniformity** on rescaled finite windows (Bragg peaks arise from Ramanujan sums), not strict unrescaled hyperuniformity in the infinite limit.
4. **Null-model discipline (Frontiers A & B):** Never interpret raw binary prime bias as new structure without first subtracting a modular wheel null model ($Q = 6$, $Q = 210$, and ideally $Q = 30030$) and comparing against permutation controls ($\pm 3\sigma$) and the $\sqrt{\pi(x)}$ barrier.
5. **Independent witness verifier (Frontier C):** Every candidate path produced by heuristics or CP-SAT must pass `verify_chain()` (primality, uniqueness, bit-width bounds, and `popcount(a ^ b) == 1`).

## Certified Reference Values (Frontier C — Strict Mode, $2^{k-1} \le p < 2^k$)
- `k = 2..7` (prime count): `2, 2, 1, 5, 3, 7`
- `k = 2..7` (step count): `1, 1, 0, 4, 2, 6`
- `k = 4` cumulative mode ($2 \le p < 16$): `5` primes (`11 -> 3 -> 7 -> 5 -> 13`).

## Recommended Roadmap in Antigravity
1. Run `python tests/test_base_verification.py` to validate the environment.
2. Run `python scripts/prime_hypercube_cpsat.py` (strict mode, then cumulative mode) to certify exact terms up to $k = 12..14$, track bipartite packing efficiency, and cross-check sequences against OEIS.
3. Upgrade Frontier C with biconnected-component / articulation-point pruning to push exact certification to $k \ge 14$.
4. Run `python scripts/frontier_ab_experiment.py`, then scale $N$ to $2\times 10^6$–$10^7$ with wheel $Q = 30030$ to test whether the Thue–Morse residual or any twisted spectral peak grows systematically with $N$.
