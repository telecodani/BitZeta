# BitZeta

> **BitZeta** — Experimental number theory at the intersection of binary prime parity, logarithmic spectra, and Hamming-1 hypercubes.

**BitZeta** is an experimental mathematics workspace investigating how the binary representation of prime numbers interacts with their multiplicative and spectral structure. Anchored in the parity of binary 1-bits ($s_2(p)$), it connects two active research frontiers:

- **Analytic & Spectral (Frontiers A & B):** Isolating the Thue–Morse parity bias in primes by subtracting modular wheel null models ($Q = \prod p_i$) to test whether residuals exceed null random-walk scales, alongside analyzing a logarithmic Riemann-type spectrum twisted by $(-1)^{s_2(n)}$ against 200-permutation family-wise Monte Carlo controls.
- **Combinatorial & Graph-Theoretic (Frontier C):** Searching and certifying longest simple paths in the $k$-bit prime hypercube (edges at Hamming distance 1) using Pósa rotations, bipartite parity bounds, block-cut topology audits, and OR-Tools CP-SAT.

## Repository Layout
```text
bitzeta/
├── AGENTS.md                           # Repository conventions, scientific rigor rules, and roadmap
├── RESEARCH_BASE.md                    # Theoretical background, sector invariant, safeguards, and base table
├── README.md                           # Project overview and usage
├── CITATION.cff                        # Citation metadata (CFF v1.2.0)
├── LICENSE                             # MIT License
├── requirements.txt                    # Python dependencies
├── scripts/
│   ├── prime_hypercube_dfs.py          # Frontier C: Pure-Python solver (Pósa + Bitmask Branch-and-Bound)
│   ├── prime_hypercube_cpsat.py        # Frontier C: Exact OR-Tools CP-SAT certifier (CLI + provenance)
│   ├── analyze_hypercube_topology.py   # Frontier C: OEIS A353738 geodesic audit & Tarjan block-cut analysis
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
  *(On the identical strict $k$-bit graph, [OEIS A353738](https://oeis.org/A353738) measures longest shortest paths `0, 2, 2, 1, 5, 3, 7, 5, 15, 15, 19, 24, 39, 48, 35, 64`; both coincide for `k = 1..9` where all components are trees and diverge at `k = 10` on the first 6-cycle.)*
- **Cumulative mode ($2 \le p < 2^k$, `k = 2..13`):** Exact vertex counts in the longest simple path:
  ```text
  2, 4, 5, 10, 14, 20, 27, 53, 92, 146, 269, 429
  ```
- Machine-verified witness chains and solver provenance are archived in `bitzeta_cpsat_strict.json`, `bitzeta_cpsat_cumulative.json`, and `bitzeta_topology_audit.json`.

## License
Released under the [MIT License](LICENSE). Copyright (c) 2026 Ioan Daniel Vrenceanu.
