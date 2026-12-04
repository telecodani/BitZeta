# BitZeta

> **BitZeta** — Experimental number theory at the intersection of binary prime parity, logarithmic spectra, and Hamming-1 hypercubes.

**BitZeta** is an experimental mathematics workspace investigating how the binary representation of prime numbers interacts with their multiplicative and spectral structure. Anchored in the parity of binary 1-bits ($s_2(p)$), it connects two active research frontiers:

- **Analytic & Spectral (Frontiers A & B):** Isolating the Thue–Morse parity bias in primes by subtracting modular wheel null models ($Q = \prod p_i$) to test whether residuals exceed null random-walk scales, alongside analyzing a logarithmic Riemann-type spectrum twisted by $(-1)^{s_2(n)}$ against 200-permutation family-wise Monte Carlo controls.
- **Combinatorial & Graph-Theoretic (Frontier C):** Searching and certifying longest simple paths in the $k$-bit binary prime Hamming-1 graph (studied in the unbounded prime-maze setting by Malm, 1993; Paulsen, 2002; Hartley, 2002; and Tao, 2011) using Pósa rotations, bipartite parity bounds, Hartley $t(p)$-sector / block-cut topology audits, and OR-Tools CP-SAT.

## Repository Layout
```text
bitzeta/
├── AGENTS.md                           # Repository conventions, scientific rigor rules, and roadmap
├── RESEARCH_BASE.md                    # Theoretical background, prior art, Hartley sectors, and base table
├── README.md                           # Project overview and usage
├── CITATION.cff                        # Citation metadata (CFF v1.2.0)
├── LICENSE                             # MIT License
├── requirements.txt                    # Python dependencies
├── scripts/
│   ├── prime_hypercube_dfs.py          # Frontier C: Pure-Python solver (Pósa + Bitmask Branch-and-Bound)
│   ├── prime_hypercube_cpsat.py        # Frontier C: Exact OR-Tools CP-SAT certifier (CLI + provenance)
│   ├── analyze_hypercube_topology.py   # Frontier C: OEIS A353738 geodesic, Hartley t(p), & Tarjan audit
│   ├── frontier_ab_experiment.py       # Frontiers A & B: Diagnostic figure (N=3e5) and audio synthesis
│   └── frontier_ab_scaling.py          # Frontiers A & B: Scaling test to N=10^7 (Q<=510510) & 200-MC spectrum
└── tests/
    └── test_base_verification.py       # Base verification suite (k=2..7 strict, k=4 cumulative, A/B utilities)
```

## Quick Start
```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# macOS / Linux: source .venv/bin/activate
pip install -r requirements.txt
```

## Running the Experiments
1. **Verify setup and certified base cases:**
   ```bash
   python tests/test_base_verification.py
   ```
2. **Frontier C — Exact CP-SAT certifier (strict & cumulative CLI):**
   ```bash
   python scripts/prime_hypercube_cpsat.py --mode strict --k-max 16 --time-limit 120
   python scripts/prime_hypercube_cpsat.py --mode cumulative --k-max 13 --time-limit 60
   ```
3. **Frontier C — Pure-Python reference solver & topology audit:**
   ```bash
   python scripts/prime_hypercube_dfs.py
   python scripts/analyze_hypercube_topology.py
   ```
4. **Frontiers A & B — Baseline figure & multi-scale verification:**
   ```bash
   python scripts/frontier_ab_experiment.py
   python scripts/frontier_ab_scaling.py
   ```

## Certified Results (Frontier C)
- **Strict $k$-bit mode ($2^{k-1} \le p < 2^k$, `k = 1..16`, $a(1) = 0$):** Exact vertex counts in the longest simple path:
  ```text
  0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370
  ```
  - **OEIS context:** On the identical strict $k$-bit graph, [OEIS A353738](https://oeis.org/A353738) measures longest *shortest* paths (`0, 2, 2, 1, 5, 3, 7, 5, 15, 15, 19, 24, 39, 48, 35, 64`); both agree for `k = 1..9` where all components are trees and diverge at `k = 10` on the first 6-cycle. See also [A065049](https://oeis.org/A065049), [A065123](https://oeis.org/A065123), and [A065359](https://oeis.org/A065359) for base-2 prime-maze connectivity.
  - **Sector structure (Paulsen, 2002; Hartley, 2002):** Every prime $p > 3$ conserves Hartley's alternating binary digit-sum sector $t(p) = \lfloor A(p)/3 \rfloor \in \mathbb{Z}$ (refining Paulsen's parity $\chi(p) = (t(p) + 1) \bmod 2$). Fixed-width binomial counts produce twin giant components in $t \in \{0, -1\}$ at even $k$ (e.g., `987` vs. `907` at `k = 16`) and a dominant $t = 0$ sector at odd $k$, bounding any strict simple path to a single sector of heuristic share $O(k^{-1/2})$.
- **Cumulative mode ($2 \le p < 2^k$, `k = 2..13`):** Exact vertex counts in the longest simple path:
  ```text
  2, 4, 5, 10, 14, 20, 27, 53, 92, 146, 269, 429
  ```
  *(Per Hartley, 2002, $p = 3$ bridges only the central $t = 0$ and $t = -1$ sectors, leaving outer sectors such as $t = +1$ from `277` and $t = -2$ from `683` disconnected.)*
- Machine-verified witness chains and solver provenance are archived in `bitzeta_cpsat_strict.json`, `bitzeta_cpsat_cumulative.json`, and `bitzeta_topology_audit.json`.

## License
Released under the [MIT License](LICENSE). Copyright (c) 2026 Ioan Daniel Vrenceanu.
