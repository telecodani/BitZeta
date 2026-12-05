# BitZeta

> **BitZeta** — Experimental number theory at the intersection of binary prime parity, logarithmic spectra, and Hamming-1 hypercubes.

**BitZeta** is an experimental mathematics workspace investigating how the binary representation of prime numbers interacts with their multiplicative and spectral structure. Anchored in the parity of binary 1-bits ($s_2(p)$), it connects two active research frontiers:

- **Analytic & Spectral (Frontiers A & B):** Isolating the Thue–Morse parity bias in primes by subtracting modular wheel null models ($Q = \prod p_i$) to test whether residuals exceed null random-walk scales, alongside analyzing a logarithmic Riemann-type spectrum twisted by $(-1)^{s_2(n)}$ against 200-permutation family-wise Monte Carlo controls.
- **Combinatorial & Graph-Theoretic (Frontier C):** Searching and certifying longest simple paths in the $k$-bit binary prime Hamming-1 graph (studied in the unbounded prime-maze setting by Malm, 1993; Paulsen, 2002; Hartley, 2002; and Tao, 2011) using Pósa rotations, bipartite parity bounds, Hartley $t(p)$-sector / block-cut topology audits, OR-Tools CP-SAT, and sparse 2-core HiGHS MILP.

## Repository Layout
```text
bitzeta/
├── AGENTS.md                           # Repository conventions, scientific rigor rules, and roadmap
├── RESEARCH_BASE.md                    # Theoretical background, prior art, Hartley sectors, and base table
├── README.md                           # Project overview and usage
├── CITATION.cff                        # Citation metadata (CFF v1.2.0)
├── LICENSE                             # MIT License
├── requirements.txt                    # Python dependencies (numpy, scipy, matplotlib, ortools)
├── bitzeta_*.json                      # Archived exact solver provenance, topology, and scaling datasets
├── witnesses_strict_k1_19.txt          # OEIS-ready machine-verified strict prime chains for k = 1..19
├── scripts/
│   ├── prime_hypercube_dfs.py          # Frontier C: Pure-Python solver (Pósa + Bitmask Branch-and-Bound)
│   ├── prime_hypercube_cpsat.py        # Frontier C: Exact OR-Tools CP-SAT certifier (strict k<=16, cum k<=13)
│   ├── prime_hypercube_milp.py         # Frontier C: Sparse 2-core pendant-tree HiGHS MILP + CP-SAT cross-check
│   ├── analyze_hypercube_topology.py   # Frontier C: OEIS A353738 geodesic, Hartley t(p), & Tarjan audit
│   ├── frontier_ab_experiment.py       # Frontiers A & B: Diagnostic figure (N=3e5) and audio synthesis
│   └── frontier_ab_scaling.py          # Frontiers A & B: Scaling test to N=10^7 (Q<=510510) & 200-MC spectrum
└── tests/
    └── test_base_verification.py       # Base + Phase 2/3 regression suite (DFS, Hartley, MILP traps, read-back)
```

## Quick Start
```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# macOS / Linux: source .venv/bin/activate
pip install -r requirements.txt
```

## Running the Experiments
1. **Verify setup, base cases, and Phase 2/3 regressions:**
   ```bash
   python tests/test_base_verification.py
   ```
2. **Frontier C — Sparse 2-core HiGHS MILP certifier (`k = 1..19` + standalone witness read-back):**
   ```bash
   python scripts/prime_hypercube_milp.py --self-test --mode strict --k-max 19 --time-limit 300
   python -O scripts/prime_hypercube_milp.py --verify-witnesses witnesses_strict_k1_19.txt
   ```
3. **Frontier C — Exact OR-Tools CP-SAT reproduction flags (`a(13..17)` two-engine closure + cumulative `k = 2..13`):**
   ```bash
   python scripts/prime_hypercube_cpsat.py --mode strict --k-max 16 --time-limit 120 --workers 8
   python scripts/prime_hypercube_milp.py --mode strict --k-min 17 --k-max 18 --time-limit 300 --crosscheck-cpsat --cpsat-time-limit 180 --cpsat-workers 8
   python scripts/prime_hypercube_cpsat.py --mode cumulative --k-max 13 --time-limit 60 --workers 8
   ```
   *(Explicit `--time-limit` / `--cpsat-time-limit` and `--workers 8` match the archived JSON runs so `k = 15..17` do not stall on the 30 s default.)*
4. **Frontier C — Pure-Python reference solver & topology audit:**
   ```bash
   python scripts/prime_hypercube_dfs.py
   python scripts/analyze_hypercube_topology.py
   ```
5. **Frontiers A & B — Baseline figure & multi-scale verification:**
   ```bash
   python scripts/frontier_ab_experiment.py
   python scripts/frontier_ab_scaling.py
   ```

## Certified Results

### Frontier C (Binary Prime Hypercube)
- **Strict $k$-bit mode ($2^{k-1} \le p < 2^k$, `k = 1..19`, $a(1) = 0$):**
  - **Vertex counts (`k = 1..19`):**
    ```text
    0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795
    ```
  - **Step counts (`k = 2..19`):**
    ```text
    1, 1, 0, 4, 2, 6, 4, 14, 16, 36, 50, 81, 151, 327, 369, 1096, 1465, 3794
    ```
  - **Per-term certification provenance (strictly from committed BitZeta scripts & artifacts):**
    - `a(1..12)`: Three-engine exact agreement (`a(1) = 0` empty range; `k = 2..9` acyclic trees via exact 2-pass BFS; `k = 2..12` via pure-Python exhaustive bitmask DFS in `scripts/prime_hypercube_dfs.py`, OR-Tools CP-SAT in `scripts/prime_hypercube_cpsat.py` / `bitzeta_cpsat_strict.json`, and 2-core HiGHS MILP in `scripts/prime_hypercube_milp.py` / `bitzeta_milp_strict.json`).
    - `a(13..17)`: Two-engine exact certification (OR-Tools CP-SAT via `bitzeta_cpsat_strict.json` for `k = 13..16` and 2-core CP-SAT cross-check in `bitzeta_milp_strict.json` for `k = 17` + sparse 2-core HiGHS MILP in `bitzeta_milp_strict.json`).
    - `a(18) = 1466`: HiGHS MILP exact (solving both mirror twins: `t = -1` $\to$ `1466`, `t = 0` $\to$ `1367`) + independently verified `1,466`-prime witness chain. A 180 s 2-core CP-SAT cross-check gave consistent but non-closing bounds (Twin #1: best `1462` / UB `1468`; Twin #2: best `1365` / UB `1368`), so `a(18)` is not yet two-engine certified.
    - `a(19) = 3795`: HiGHS MILP exact (`~33s`, 19 lazy subtour rounds) + independently verified `3,795`-prime witness chain (single-engine upper bound so far).
  - **OEIS context:** On the identical strict $k$-bit graph, [OEIS A353738](https://oeis.org/A353738) measures longest *shortest* paths (`0, 2, 2, 1, 5, 3, 7, 5, 15, 15, 19, 24, 39, 48, 35, 64, ...`); both agree for `k = 1..9` where all components are trees and diverge at `k = 10` on the first 6-cycle. See also [A065049](https://oeis.org/A065049), [A065123](https://oeis.org/A065123), and [A065359](https://oeis.org/A065359) for base-2 prime-maze connectivity.
  - **Sector structure (Paulsen, 2002; Hartley, 2002):** Every prime $p > 3$ conserves Hartley's alternating binary digit-sum sector $t(p) = \lfloor A(p)/3 \rfloor \in \mathbb{Z}$ (refining Paulsen's parity $\chi(p) = (t(p) + 1) \bmod 2$). Fixed-width binomial counts produce twin giant components in $t \in \{0, -1\}$ at even $k$ (e.g., `3,487` vs. `3,427` at `k = 18`) and a dominant $t = 0$ sector at odd $k$, bounding any strict simple path to a single sector of heuristic share $O(k^{-1/2})$.
- **Cumulative mode ($2 \le p < 2^k$, `k = 2..13`):** Exact vertex counts in the longest simple path:
  ```text
  2, 4, 5, 10, 14, 20, 27, 53, 92, 146, 269, 429
  ```
  *(Per Hartley, 2002, $p = 3$ bridges only the central $t = 0$ and $t = -1$ sectors, leaving outer sectors such as $t = +1$ from `277` and $t = -2$ from `683` disconnected.)*
- Machine-verified witness chains and solver provenance are archived in `witnesses_strict_k1_19.txt`, `bitzeta_milp_strict.json`, `bitzeta_cpsat_strict.json`, `bitzeta_cpsat_cumulative.json`, and `bitzeta_topology_audit.json`.

### Frontiers A & B (Scaling Null Verification)
- **Frontier A ($N = 10^7$, `bitzeta_ab_scaling.json`):** The raw odd-popcount excess (`-24.75` $\sigma_\pi$) collapses under modular wheels to `-2.08` $\sigma_\pi$ (`Q = 210`), `-3.09` $\sigma_\pi$ (`Q = 30030`), and `-1.92` $\sigma_\pi$ (`Q = 510510`, `-2.42` $\sigma_{\text{Bern}}$ after filtering Fermat prime `17 = 2^4 + 1`), confirming non-monotone Coquet–Newman wheel phases rather than a super-diffusive residual.
- **Frontier B ($N \in \{3\times 10^5, 10^6, 3\times 10^6\}$, 200-permutation Monte Carlo):** Under `Q = 30030`, family-wise permutation $p$-values across 2,200 frequencies are `p_FWE = 0.841, 0.801, 0.751` (`z_theo = 2.75, 2.84, 2.96`), matching pure random-sign noise and falsifying the post-hoc Phase 1 $\gamma \approx 44.231$ candidate (`z_theo = 1.57 -> 1.32 -> 1.08`, an $11\mathbb{Z}/13\mathbb{Z}$ sieve echo).

## License
Released under the [MIT License](LICENSE). Copyright (c) 2026 Ioan Daniel Vrenceanu.
