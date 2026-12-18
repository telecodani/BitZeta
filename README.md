# BitZeta

> **BitZeta** — Experimental number theory at the intersection of binary prime parity, logarithmic spectra, and Hamming-1 prime graphs.

**BitZeta** is an experimental mathematics workspace investigating how the binary representation of prime numbers interacts with their multiplicative and spectral structure. Anchored in the parity of binary 1-bits ($`s_2(p)`$), it connects two research tracks:

- **Analytic & Spectral (Frontiers A & B):** Isolating the Thue–Morse parity bias in primes by subtracting modular wheel null models ($Q = \prod p_i$) to test whether residuals exceed null random-walk scales, alongside analyzing a logarithmic Riemann-type spectrum twisted by $(-1)^{s_2(n)}$ against 200-permutation family-wise Monte Carlo controls.
- **Combinatorial & Graph-Theoretic (Frontier C — Simple Paths in $`P(n, 2)`$):** Computing and certifying $`a(n)`$ (*"Maximum number of primes in a simple path of n-digit primes in base 2 where consecutive primes differ in exactly one bit"*) on the $n$-bit binary prime Hamming-1 graph $P(n, 2)$ (`A145667`), combining Pósa rotations, bipartite parity bounds, Hartley band decompositions, OR-Tools CP-SAT, and sparse 2-core HiGHS MILP.

## Repository Layout
```text
bitzeta/
├── AGENTS.md                           # Repository conventions, scientific rigor rules, and roadmap
├── RESEARCH_BASE.md                    # Theoretical framework, literature audit, bounds, and tables
├── README.md                           # Project overview, provenance, and usage
├── CITATION.cff                        # Citation metadata (CFF v1.2.0)
├── .zenodo.json                        # Zenodo archival software metadata
├── LICENSE                             # MIT License
├── requirements.txt                    # Python dependencies (numpy, scipy, matplotlib, ortools)
├── bitzeta_*.json                      # Archived solver provenance, topology, and scaling datasets
├── results/                            # Milestone 1 (a(18) = 1466) CP-SAT & HiGHS JSONs and solver logs
├── witnesses_strict_k1_19.txt          # Machine-verified explicit witness paths for n = 1..19
├── scripts/
│   ├── prime_hypercube_dfs.py          # Frontier C: Pure-Python solver (Pósa + Bitmask Branch-and-Bound)
│   ├── prime_hypercube_cpsat.py        # Frontier C: Exact OR-Tools CP-SAT certifier (strict n<=16, cum n<=13)
│   ├── prime_hypercube_milp.py         # Frontier C: Audited 2-core pendant-tree HiGHS MILP + CP-SAT model
│   ├── milestone1_a18_cpsat.py         # Frontier C: Locked Milestone 1 2-core CP-SAT runner & telemetry
│   ├── analyze_hypercube_topology.py   # Frontier C: OEIS A353738 geodesic, Hartley band, & Tarjan audit
│   ├── degree_model_n19.py             # Frontier C: Modulo-3 blocked flips, degree model, & n=19 figure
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
2. **Frontier C — Sparse 2-core HiGHS MILP certifier (`n = 1..19` + standalone witness read-back):**
   ```bash
   python scripts/prime_hypercube_milp.py --self-test --mode strict --k-max 19 --time-limit 300
   python -O scripts/prime_hypercube_milp.py --verify-witnesses witnesses_strict_k1_19.txt
   ```
3. **Frontier C — Milestone 1 independent 2-core OR-Tools CP-SAT recomputation (`a(18) = 1466` + `n = 15..19` telemetry):**
   ```bash
   python -u scripts/milestone1_a18_cpsat.py --phase preflight --cal-time 1800
   python -u scripts/milestone1_a18_cpsat.py --phase highs-telemetry
   python -u scripts/milestone1_a18_cpsat.py --phase twin1-unsat --max-time 86400
   ```
4. **Frontier C — Additional OR-Tools CP-SAT & pure-Python scripts (`n <= 16` full graph, cumulative `n = 2..13`, topology):**
   ```bash
   python scripts/prime_hypercube_cpsat.py --mode strict --k-max 16 --time-limit 120 --workers 8
   python scripts/prime_hypercube_cpsat.py --mode cumulative --k-max 13 --time-limit 60 --workers 8
   python scripts/prime_hypercube_dfs.py
   python scripts/analyze_hypercube_topology.py
   python scripts/degree_model_n19.py
   ```
5. **Frontiers A & B — Baseline figure & multi-scale verification:**
   ```bash
   python scripts/frontier_ab_experiment.py
   python scripts/frontier_ab_scaling.py
   ```

## Certified Results

### Frontier C — Simple Paths in P(n, 2)
- **Definition ($`a(n)`$):** *Maximum number of primes in a simple path of n-digit primes in base 2 where consecutive primes differ in exactly one bit* ($2^{n-1} \le p < 2^n$, $`a(1) = 0`$).
- **Confirmed terms (`n = 1..19`):**
  ```text
  0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795
  ```
  *(Corresponding edge/step counts for `n = 2..19`: `1, 1, 0, 4, 2, 6, 4, 14, 16, 36, 50, 81, 151, 327, 369, 1096, 1465, 3794`.)*

#### Solver Provenance & Milestone 1 Telemetry
Lower bounds for `a(2..19)` are verified independently without any solver by standalone trial-division, bit-width, uniqueness, and Hamming-1 checks on the explicit paths in `witnesses_strict_k1_19.txt`. Upper-bound optimality is established as follows:
- **`a(1) = 0`:** Trivial (there are no 1-bit primes).
- **`a(2..12)`:** Verified by three methods — exhaustive DFS (`scripts/prime_hypercube_dfs.py`), OR-Tools CP-SAT (`scripts/prime_hypercube_cpsat.py`, `bitzeta_cpsat_strict.json`), and HiGHS MILP (`scripts/prime_hypercube_milp.py`, `bitzeta_milp_strict.json`).
- **`a(13..18)`:** Verified by two independent exact solvers (**HiGHS MILP** and **OR-Tools CP-SAT**), running on the same shared, audited 2-core reduction (`scripts/prime_hypercube_milp.py`, SHA-256 `367e3efeb613cba927eb253e5639b43989eb408b771e96c98168a676208794d4`, with `a(13..16)` also independently solved on the unreduced graph in `bitzeta_cpsat_strict.json`).
- **`a(19) = 3795`:** Reproduced exact by **HiGHS MILP alone** (`32.62s`, `19` lazy subtour rounds in `results/m1_highs_telemetry_n17_19.json`), matched against the solver-free verified 3,795-prime witness path.
- **Proof-certificate caveat:** OR-Tools CP-SAT v9.15.6755 emitted no checkable proof log (`LRAT_status: NA` in `results/m1_n18_twin1_band-1_lb1467_unsat.log`), so Milestone 1 is an **independent exact recomputation** by a second solver on the shared 2-core reduction rather than a formal proof certificate.
- **Milestone 1 key metrics (`commit f4304214`, clean worktree, AMD Ryzen 7 9800X3D, 8 workers):**
  - **Twin #1 (`band_c = -1`, `3,487` primes, 2-core `1,656` vertices / `1,978` edges / `323` cycles, contains the 1,466-prime witness):** Step 2 (`>= 1466`, hinted satisfaction) returned `FEASIBLE` in `1.57s` (`0` branches); Step 4 (`>= 1467`, `maximize_with_target_lb`) returned `INFEASIBLE` in `283.94s` (`311,737` branches, `778` conflicts).
  - **Twin #2 (`band_c = 0`, `3,427` primes, 2-core `1,565` vertices / `1,829` edges / `265` cycles):** Exact optimum is **`1367`** (HiGHS MILP, `3.51s`, `6` lazy rounds; note `1365` in an earlier 180s CP-SAT test was only a lower bound); Step 3 (`>= 1467`) returned `INFEASIBLE` in `3.74s` (`60,555` branches, `0` conflicts). All remaining `2,068` components of $P(18, 2)$ have size $\le 246 \le 1466$.
  - **Step 5 HiGHS telemetry (`results/m1_highs_telemetry_n17_19.json`):** `n = 17` (`1097`, `2.32s`), `n = 18` Twin #1 (`1466`, `8.56s`), `n = 18` Twin #2 (`1367`, `3.51s`), `n = 19` (`3795`, `32.62s`).

#### Upper-Bound Corollary, `n = 15..19` Scaling Table & Conjecture
- **Upper-bound corollary (*not yet peer-reviewed / pending expert review*; not found in the sources checked):** For all $n \ge 3$ ($p > 3$), combining **Hartley's (2002) Theorem 3.2** (conservation of the band $\lfloor A(p)/3 \rfloor$, whose edge-by-edge argument for directed prime mazes carries over directly to undirected $`P(n, 2)`$) with **Martin–Mauduit–Rivat's (2019) Théorème 1** (*Propriétés locales des chiffres des nombres premiers*, *Journal of the Institute of Mathematics of Jussieu*, 18(1), 189–224; `doi:10.1017/S1474748017000044`) yields

  $`a(n) \le \text{giant component} \le \text{largest band} \sim \sqrt{\frac{18}{\pi}} \, \frac{\pi_n}{\sqrt{n}} \approx 2.39 \, \frac{\pi_n}{\sqrt{n}}, \qquad a(n) = O\!\left(\frac{\pi_n}{\sqrt{n}}\right),`$

  where $\pi_n = \text{A036378}(n-1)$ is the count of $n$-bit primes ($n \ge 3$).

| $n$ | $n$-bit Primes $\pi_n$ | Largest Band | Giant Component (% of Band) | $a(n)$ (% of Giant, % of Band) |
|---:|---:|---:|---:|---:|
| 15 | 1,612 | 1,023 | 727 (71%) | 328 (45% of giant, 32% of band) |
| 16 | 3,030 | 1,396 | 987 (71%) | 370 (37% of giant, 26.5% of band) |
| 17 | 5,709 | 3,379 | 2,517 (74.5%) | 1,097 (44% of giant, 32% of band) |
| 18 | 10,749 | 4,798 | 3,487 (73%) | 1,466 (42% of giant, 31% of band) |
| 19 | 20,390 | 11,300 | 8,590 (76%) | 3,795 (44% of giant, 34% of band) |

- **Lower-bound Conjecture & Erdős–Rényi heuristic:** We state strictly as a **Conjecture** (not found in the sources checked) that $a(n)$ remains a fixed positive fraction of the largest band as $n \to \infty$ (empirically 26.5–33.6% for $n = 15..19$). An Erdős–Rényi random-graph comparison predicts a giant-component share of ~70–75% of the largest band versus 71–76% observed, which we record strictly as a **heuristic** (not a proof), alongside Hartley's remark expecting no further invariant beyond the bands; proving an unconditional lower bound encounters the prime-pairs barrier $(p, p \pm 2^k)$.

#### Historical Timeline & Literature Provenance
- **Chronology:** Erdős (1950) $\to$ Cohen–Selfridge (1975) $\to$ Malm (1993) $\to$ Paulsen & Hartley (2002) $\to$ Clark (2009) $\to$ Tao (2011) $\to$ Branicky (2022) $\to$ BitZeta (2026).
  - **Erdős (1950)** introduced covering congruences for $2^k + p$; **Cohen & Selfridge (1975)** constructed an arithmetic progression of odd integers never of the form $p \pm 2^k$ (plus an explicit 26-digit prime), and **Dirichlet's theorem** applied to their progression gives a positive proportion of isolated primes.
  - **Malm (1993)** studied the power-of-2-difference prime graph ($|p - q| = 2^j$, which allows carries such as $127 \to 131$ and strictly contains $`P(n, 2)`$) and proved it has infinitely many isolated vertices (he did not study $`P(n, 2)`$).
  - **Paulsen (2002, `Zbl 1160.11304`)** and **Hartley (2002, Theorem 3.2, `Zbl 1090.11008`)** established the binary prime-maze parity and $\lfloor A(p)/3 \rfloor$ band invariants; **Clark (2009)** introduced $P(n, 2)$ in OEIS (`A145667`, `A145668`); **Tao (2011)** proved positive-proportion digit-isolation in every base; **Branicky (2022)** computed `A353738` (shortest paths in $P(n, 2)$, motivated by the 2022 FiveThirtyEight Riddler *"prime ladder"* puzzle; agrees with $a(n)$ for $n \le 9$ and first differs at $n = 10$).
- **Citation check note:** Citations of Paulsen (2002) and Hartley (2002) were checked on Dec 6, 2026 across zbMATH, Google Scholar, OpenAlex, and Semantic Scholar: Hartley (2002) is cited only by an unreadable 2012 document, and Paulsen (2002) is cited by Hartley (2002), Brothers (2024, passing mention on a different topic), and that same unreadable 2012 document.

#### Cumulative Mode (2 <= p < 2^n, n = 2..13)
- Exact vertex counts in the longest simple path (`bitzeta_cpsat_cumulative.json`):
  ```text
  2, 4, 5, 10, 14, 20, 27, 53, 92, 146, 269, 429
  ```
  *(Per Hartley, 2002, $`p = 3`$ bridges only the central $`t = 0`$ and $`t = -1`$ bands, leaving outer bands such as $`t = +1`$ from `277` and $`t = -2`$ from `683` disconnected.)*

### Frontiers A & B (Scaling Null Results)
- **Frontier A ($N = 10^7$, `bitzeta_ab_scaling.json`):** The raw odd-popcount excess (`-24.75` $\sigma_\pi$) collapses under modular wheels to `-2.08` $\sigma_\pi$ (`Q = 210`), `-3.09` $\sigma_\pi$ (`Q = 30030`), and `-1.92` $\sigma_\pi$ (`Q = 510510`, `-2.42` $\sigma_{\text{Bern}}$ after filtering Fermat prime `17 = 2^4 + 1`), confirming non-monotone Coquet–Newman wheel phases rather than a super-diffusive residual.
- **Frontier B ($`N \in \{3\times 10^5, 10^6, 3\times 10^6\}`$, 200-permutation Monte Carlo):** Under `Q = 30030`, family-wise permutation $p$-values across 2,200 frequencies are `p_FWE = 0.841, 0.801, 0.751` (`z_theo = 2.75, 2.84, 2.96`), matching pure random-sign noise and falsifying the post-hoc Phase 1 $\gamma \approx 44.231$ candidate (`z_theo = 1.57 -> 1.32 -> 1.08`, an $11\mathbb{Z}/13\mathbb{Z}$ sieve echo).

## License
Released under the [MIT License](LICENSE). Copyright (c) 2026 Ioan Daniel Vrenceanu.
