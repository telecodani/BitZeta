# BitZeta

> **BitZeta** — Experimental number theory at the intersection of binary prime parity, logarithmic spectra, and Hamming-1 hypercubes.

**BitZeta** is an experimental mathematics workspace investigating how the binary representation of prime numbers interacts with their multiplicative and spectral structure. Anchored in the parity of binary 1-bits ($s_2(p)$), it connects two active research frontiers:

- **Analytic & Spectral (Frontiers A & B):** Isolating the Thue–Morse parity bias in primes by subtracting modular wheel null models ($Q = \prod p_i$) to test whether the residual breaks the $\sqrt{\pi(x)}$ barrier, alongside analyzing a logarithmic Riemann-type spectrum twisted by $(-1)^{s_2(n)}$ against $\pm 3\sigma$ permutation controls.
- **Combinatorial & Graph-Theoretic (Frontier C):** Searching and certifying longest simple paths in the $k$-bit prime hypercube (edges at Hamming distance 1) using Pósa rotations, bipartite parity bounds, and OR-Tools CP-SAT to benchmark and extend exact sequences for OEIS.

## Repository Layout
```text
bitzeta/
├── AGENTS.md                        # Repository conventions, scientific rigor rules, and roadmap
├── RESEARCH_BASE.md                 # Theoretical background, methodological safeguards, and base table
├── README.md                        # Project overview and usage
├── requirements.txt                 # Python dependencies
├── .gitignore                       # Standard ignores for venv, caches, and generated media
├── scripts/
│   ├── prime_hypercube_dfs.py       # Frontier C: Pure-Python solver (Pósa + Bitmask Branch-and-Bound)
│   ├── prime_hypercube_cpsat.py     # Frontier C: Exact OR-Tools CP-SAT certifier
│   └── frontier_ab_experiment.py    # Frontiers A & B: Bragg FFT, Riemann spectrum, Thue-Morse & twisted FFT
└── tests/
    └── test_base_verification.py    # Base verification suite (k=2..7 strict, k=4 cumulative, A/B utilities)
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
2. **Frontier C — Exact CP-SAT certifier (recommended):**
   ```bash
   python scripts/prime_hypercube_cpsat.py
   ```
3. **Frontier C — Pure-Python reference solver (no external dependencies):**
   ```bash
   python scripts/prime_hypercube_dfs.py
   ```
4. **Frontiers A & B — Spectral & Thue–Morse residual analysis:**
   ```bash
   python scripts/frontier_ab_experiment.py
   ```
   Generates `frontier_ab_experiment.png` and `prime_spectrum.wav` in the working directory.

## Initial Certified Results
- **Frontier C (Strict $k$-bit mode, $2^{k-1} \le p < 2^k$):** Certified exact longest simple-path prime counts for $k = 1..13$ (companion to [OEIS A353738](https://oeis.org/A353738), with $a(1) = 0$):
  ```text
  0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82
  ```
  Full machine-verified witness chains are archived in `bitzeta_cpsat_strict.json`.

## License
Released under the [MIT License](LICENSE). Copyright (c) 2026 Ioan Daniel Vrenceanu.
