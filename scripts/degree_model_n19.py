"""Exact modulo-3 blocked-flip audit, two-layer Poisson-binomial degree model,
configuration-model percolation diagnostics, and n = 19 neighbor-distribution
figure generator for the n-bit binary prime hypercube P(n, 2) (3 <= n <= 19).
"""

from __future__ import annotations

import argparse
from collections import deque
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Hardy-Littlewood twin-prime constant C_2 = prod_{p >= 3} (1 - 1 / (p - 1)^2)
C2 = 0.6601618158468696
EVEN_MASK = 0x55555555
ODD_MASK = 0xAAAAAAAA


def sieve_primes(limit: int) -> np.ndarray:
    """Boolean primality table on [0, limit)."""
    is_p = np.ones(limit, dtype=bool)
    is_p[:2] = False
    is_p[4::2] = False
    for d in range(3, math.isqrt(limit) + 1, 2):
        if is_p[d]:
            is_p[d * d :: 2 * d] = False
    return is_p


def alternating_bit_sum(m: int) -> int:
    """Alternating binary digit sum A(m) = sum_{j >= 0} (-1)^j b_j."""
    return (m & EVEN_MASK).bit_count() - (m & ODD_MASK).bit_count()


def poisson_binomial_pmf(probs: list[float], max_k: int = 10) -> np.ndarray:
    """Exact probability mass function of a sum of independent Bernoulli trials."""
    dp = np.zeros(len(probs) + 1, dtype=float)
    dp[0] = 1.0
    for pr in probs:
        dp[1:] = dp[1:] * (1.0 - pr) + dp[:-1] * pr
        dp[0] *= 1.0 - pr
    out = np.zeros(max_k, dtype=float)
    lim = min(len(dp), max_k)
    out[:lim] = dp[:lim]
    return out


def poisson_pmf(lam: float, max_k: int = 10) -> np.ndarray:
    """Exact Poisson(lam) probabilities on k = 0..max_k-1 via recurrence."""
    pmf = np.zeros(max_k, dtype=float)
    pmf[0] = math.exp(-lam)
    for k in range(1, max_k):
        pmf[k] = pmf[k - 1] * lam / k
    return pmf


def erdos_renyi_giant_share(c: float) -> float:
    """Positive root S in (0, 1) of S = 1 - exp(-c * S) for c > 1."""
    s = 0.9
    for _ in range(300):
        s = 1.0 - math.exp(-c * s)
    return s


def configuration_model_giant_share(pmf: np.ndarray) -> float:
    """Giant-component fraction 1 - F(u) from degree generating function F(x)."""
    ks = np.arange(len(pmf), dtype=float)
    mean_k = float(np.sum(ks * pmf))
    u = 0.5
    for _ in range(500):
        u = float(np.sum(ks * pmf * (u ** np.maximum(ks - 1.0, 0.0))) / mean_k)
    f_u = float(np.sum(pmf * (u ** ks)))
    return 1.0 - f_u


def largest_component_size(vertices: list[int], n_bits: int) -> int:
    """Exact largest connected-component vertex count via Hamming-1 BFS."""
    vset = set(vertices)
    visited: set[int] = set()
    best = 0
    for start in vertices:
        if start in visited:
            continue
        visited.add(start)
        q = deque([start])
        comp_sz = 0
        while q:
            u = q.popleft()
            comp_sz += 1
            for j in range(1, n_bits - 1):
                v = u ^ (1 << j)
                if v in vset and v not in visited:
                    visited.add(v)
                    q.append(v)
        if comp_sz > best:
            best = comp_sz
    return best


def verify_layer1_blocked_flips(is_prime: np.ndarray) -> None:
    """Verifies exact modulo-3 blocked-flip identities for all primes 3 <= n <= 19."""
    print("=== 1. Exact Modulo-3 Blocked-Flip Verification (3 <= n <= 19) ===")
    for n in range(3, 20):
        lo, hi = 1 << (n - 1), 1 << n
        primes = [int(p) for p in (np.flatnonzero(is_prime[lo:hi]) + lo)]
        even_int = (n - 2) // 2
        odd_int = (n - 1) // 2
        end_bits = 1 + ((-1) ** (n - 1))
        blocked_counts: list[int] = []

        for p in primes:
            a_val = alternating_bit_sum(p)
            a_int = a_val - end_bits
            if (a_val & 1) != (p.bit_count() & 1):
                raise ValueError(f"Parity mismatch at p={p}")

            actual_blocked = sum(1 for j in range(1, n - 1) if ((p ^ (1 << j)) % 3) == 0)
            if a_val % 3 == 1:
                formula_blocked = odd_int + a_int
            elif a_val % 3 == 2:
                formula_blocked = even_int - a_int
            else:
                raise ValueError(f"Prime p={p} divisible by 3 for n={n}")

            if actual_blocked != formula_blocked:
                raise ValueError(f"Blocked-flip formula mismatch at n={n}, p={p}")

            target_mod3 = (n // 2) if (n % 2 == 0) else ((n - 3) // 2)
            if (formula_blocked - target_mod3) % 3 != 0:
                raise ValueError(f"Modulo-3 congruence mismatch at n={n}, p={p}")

            blocked_counts.append(actual_blocked)

        if n in (18, 19):
            mean_b = float(np.mean(blocked_counts))
            print(
                f"  n={n}: pi_n={len(primes):5d}, interior_flips={n - 2:2d}, "
                f"mean_blocked={mean_b:.2f} ({mean_b:.4f})"
            )

    # Specific n = 18 twin-band edge check and n = 19 central-band check
    primes18 = [int(p) for p in (np.flatnonzero(is_prime[1 << 17 : 1 << 18]) + (1 << 17))]
    pset18 = set(primes18)
    for t in (-1, 0):
        band18 = [p for p in primes18 if (alternating_bit_sum(p) // 3) == t]
        edge_pairs: set[tuple[int, int]] = set()
        for p in band18:
            open_p = sum(1 for j in range(1, 17) if ((p ^ (1 << j)) % 3) != 0)
            for j in range(1, 17):
                q = p ^ (1 << j)
                if q > p and q in pset18:
                    open_q = sum(1 for r in range(1, 17) if ((q ^ (1 << r)) % 3) != 0)
                    edge_pairs.add(tuple(sorted((open_p, open_q))))
        if edge_pairs != {(7, 10)}:
            raise ValueError(f"Unexpected n=18 band t={t} open-door edge pairs: {edge_pairs}")
        print(f"  n=18 band t={t:2d}: |B_{t}(18)|={len(band18)}, edge open-door pairs={edge_pairs}")

    primes19 = [int(p) for p in (np.flatnonzero(is_prime[1 << 18 : 1 << 19]) + (1 << 18))]
    band19 = [p for p in primes19 if (alternating_bit_sum(p) // 3) == 0]
    b0_pairs = {
        (
            sum(1 for j in range(1, 18) if ((p ^ (1 << j)) % 3) == 0),
            sum(1 for j in range(1, 18) if ((p ^ (1 << j)) % 3) != 0),
        )
        for p in band19
    }
    if b0_pairs != {(8, 9)}:
        raise ValueError(f"Unexpected B_0(19) (blocked, open) counts: {b0_pairs}")
    print(f"  n=19 band t= 0: |B_0(19)|={len(band19)}, (blocked, open)={b0_pairs} on every prime")


def run_n19_degree_diagnostics(is_prime: np.ndarray, out_pdf: Path | None) -> None:
    """Computes Section 5 n = 19 degree models, giant-component shares, and figure."""
    print("\n=== 2. Heuristic Degree Model & Percolation Diagnostics (n = 19) ===")
    n = 19
    lo, hi = 1 << (n - 1), 1 << n
    primes19 = [int(p) for p in (np.flatnonzero(is_prime[lo:hi]) + lo)]
    pset19 = set(primes19)

    # Prime-free 1/log(m)-weighted two-layer model across 19-bit odd integers m with 3 not dividing m
    odds = np.arange(lo + 1, hi, 2, dtype=np.uint32)
    bc = np.zeros(1 << 19, dtype=np.int8)
    for i in range(1, 1 << 19):
        bc[i] = bc[i >> 1] + (i & 1)
    a_odds = bc[odds & 0x55555] - bc[odds & 0xAAAAA]
    non3 = odds[(a_odds % 3) != 0]
    weights = 1.0 / np.log(non3.astype(float))
    total_weight = float(np.sum(weights))

    pb_whole_weighted = np.zeros(10, dtype=float)
    mean_whole_weighted_num = 0.0
    for idx, m_val in enumerate(non3):
        m_int = int(m_val)
        w = float(weights[idx])
        probs = [
            (4.0 * C2) / math.log(m_int ^ (1 << j))
            for j in range(1, n - 1)
            if ((m_int ^ (1 << j)) % 3) != 0
        ]
        mean_whole_weighted_num += w * sum(probs)
        pb_whole_weighted += w * poisson_binomial_pmf(probs, max_k=10)

    obs_whole = np.zeros(10, dtype=int)
    obs_b0 = np.zeros(10, dtype=int)
    pb_b0_sum = np.zeros(10, dtype=float)
    band0_primes: list[int] = []
    total_deg_whole = 0
    prime_door_sum_whole = 0.0
    prime_door_sum_b0 = 0.0

    for p in primes19:
        deg = 0
        probs = []
        for j in range(1, n - 1):
            q = p ^ (1 << j)
            if q % 3 != 0:
                pr = (4.0 * C2) / math.log(q)
                probs.append(pr)
                prime_door_sum_whole += pr
                if q in pset19:
                    deg += 1
        total_deg_whole += deg
        obs_whole[min(deg, 9)] += 1
        if (alternating_bit_sum(p) // 3) == 0:
            band0_primes.append(p)
            obs_b0[deg] += 1
            prime_door_sum_b0 += sum(probs)
            pb_b0_sum += poisson_binomial_pmf(probs, max_k=10)

    n_whole = len(primes19)
    n_edges_whole = total_deg_whole // 2
    n_b0 = len(band0_primes)

    mean_obs_whole = total_deg_whole / n_whole
    mean_mod_whole_weighted = mean_whole_weighted_num / total_weight
    mean_mod_whole_primes = prime_door_sum_whole / n_whole

    mean_obs_b0 = sum(k * int(obs_b0[k]) for k in range(10)) / n_b0
    mean_mod_b0_door = prime_door_sum_b0 / n_b0
    mean_mod_b0_const = 9.0 * (4.0 * C2) / (19.0 * math.log(2.0))
    asymp_c = (2.0 * C2) / math.log(2.0)

    print(f"  Constants: C_2={C2:.7f}, 4*C_2={4.0 * C2:.4f}, 2*C_2/log(2)={asymp_c:.4f}")
    print(
        f"  P(19, 2) ({n_whole} primes, {n_edges_whole} edges): "
        f"obs={mean_obs_whole:.3f}, weighted_odd_model={mean_mod_whole_weighted:.3f}, "
        f"prime_door_model={mean_mod_whole_primes:.3f}"
    )
    print(
        f"  B_0(19)  ({n_b0} primes, 9 open doors): "
        f"obs={mean_obs_b0:.3f}, door_by_door={mean_mod_b0_door:.3f}, "
        f"const_denom={mean_mod_b0_const:.3f}"
    )

    obs_whole_pct = 100.0 * obs_whole / n_whole
    pb_whole_pct = 100.0 * pb_whole_weighted / total_weight
    poiss_whole_pct = 100.0 * poisson_pmf(mean_obs_whole, max_k=10)

    obs_b0_pmf = obs_b0 / n_b0
    pb_b0_pmf = pb_b0_sum / n_b0
    poiss_b0_pmf = poisson_pmf(mean_obs_b0, max_k=10)

    obs_b0_pct = 100.0 * obs_b0_pmf
    pb_b0_pct = 100.0 * pb_b0_pmf
    poiss_b0_pct = 100.0 * poiss_b0_pmf

    print(
        f"  B_0(19) isolated share (k=0): "
        f"observed={obs_b0_pct[0]:.1f}%, two-layer={pb_b0_pct[0]:.1f}%, "
        f"Poisson({mean_obs_b0:.3f})={poiss_b0_pct[0]:.1f}%"
    )

    c_max_b0 = largest_component_size(band0_primes, n_bits=n)
    share_obs = c_max_b0 / n_b0
    share_cfg = configuration_model_giant_share(obs_b0_pmf)
    share_er_obs = erdos_renyi_giant_share(1.835)
    share_er_asymp = erdos_renyi_giant_share(1.905)

    print(
        f"  B_0(19) giant component: C_max={c_max_b0}/{n_b0} ({share_obs:.3f}), "
        f"config_model={share_cfg:.3f}, ER(1.835)={share_er_obs:.3f}, ER(1.905)={share_er_asymp:.3f}"
    )

    if out_pdf is not None:
        plt.rcParams.update(
            {
                "font.family": "serif",
                "font.serif": ["CMU Serif", "DejaVu Serif", "Times New Roman"],
                "mathtext.fontset": "cm",
                "font.size": 8.5,
                "axes.labelsize": 8.5,
                "axes.titlesize": 8.8,
                "xtick.labelsize": 8.0,
                "ytick.labelsize": 8.0,
                "legend.fontsize": 7.8,
                "pdf.fonttype": 42,
                "ps.fonttype": 42,
                "axes.linewidth": 0.7,
            }
        )
        ks = np.arange(8)
        width = 0.36
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(4.85, 2.42), sharey=True)

        b1_obs = ax1.bar(
            ks - width / 2,
            obs_whole_pct[:8],
            width=width,
            color="#1e293b",
            edgecolor="#0f172a",
            linewidth=0.6,
            label="Observed",
            zorder=3,
        )
        b1_mod = ax1.bar(
            ks + width / 2,
            pb_whole_pct[:8],
            width=width,
            color="#cbd5e1",
            edgecolor="#334155",
            linewidth=0.6,
            hatch="///",
            label="Two-layer model",
            zorder=3,
        )
        (l1_poi,) = ax1.plot(
            ks,
            poiss_whole_pct[:8],
            linestyle="--",
            linewidth=1.0,
            marker="o",
            markersize=3.2,
            markerfacecolor="white",
            markeredgecolor="#b91c1c",
            color="#b91c1c",
            label="Poisson mean match",
            zorder=4,
        )
        ax1.set_title(r"(a) Full graph $P(19, 2)$", pad=5)
        ax1.set_xlabel(r"Neighbor count $k$")
        ax1.set_ylabel(r"Share of vertices ($\%$)")
        ax1.set_xticks(ks)
        ax1.set_ylim(0, 35.0)
        ax1.set_yticks([0, 10, 20, 30])
        ax1.grid(axis="y", linestyle=":", linewidth=0.5, color="#94a3b8", alpha=0.7, zorder=0)
        ax1.spines["top"].set_visible(False)
        ax1.spines["right"].set_visible(False)

        ax2.bar(
            ks - width / 2,
            obs_b0_pct[:8],
            width=width,
            color="#1e293b",
            edgecolor="#0f172a",
            linewidth=0.6,
            zorder=3,
        )
        ax2.bar(
            ks + width / 2,
            pb_b0_pct[:8],
            width=width,
            color="#cbd5e1",
            edgecolor="#334155",
            linewidth=0.6,
            hatch="///",
            zorder=3,
        )
        ax2.plot(
            ks,
            poiss_b0_pct[:8],
            linestyle="--",
            linewidth=1.0,
            marker="o",
            markersize=3.2,
            markerfacecolor="white",
            markeredgecolor="#b91c1c",
            color="#b91c1c",
            zorder=4,
        )
        ax2.set_title(r"(b) Central band $B_0(19)$", pad=5)
        ax2.set_xlabel(r"Neighbor count $k$")
        ax2.set_xticks(ks)
        ax2.grid(axis="y", linestyle=":", linewidth=0.5, color="#94a3b8", alpha=0.7, zorder=0)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)

        fig.legend(
            handles=[b1_obs, b1_mod, l1_poi],
            labels=["Observed", "Two-layer model", "Poisson mean match"],
            loc="upper center",
            ncol=3,
            frameon=True,
            facecolor="white",
            edgecolor="#cbd5e1",
            bbox_to_anchor=(0.53, 0.995),
            columnspacing=1.3,
            handlelength=1.7,
        )
        fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.87], pad=0.4, w_pad=1.1)
        out_pdf.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_pdf, format="pdf")
        plt.close(fig)
        print(f"  Saved vector PDF figure: {out_pdf} ({out_pdf.stat().st_size} bytes)")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Verify exact modulo-3 blocked flips and n=19 two-layer degree model for P(n, 2)."
    )
    parser.add_argument(
        "--out-pdf",
        type=Path,
        default=Path("fig_n19_neighbors.pdf"),
        help="Output path for the two-panel n=19 neighbor-distribution vector PDF (default: fig_n19_neighbors.pdf).",
    )
    parser.add_argument(
        "--no-plot",
        action="store_true",
        help="Run console verification and diagnostics without writing the PDF figure.",
    )
    args = parser.parse_args()

    is_prime = sieve_primes(1 << 20)
    verify_layer1_blocked_flips(is_prime)
    run_n19_degree_diagnostics(is_prime, None if args.no_plot else args.out_pdf)


if __name__ == "__main__":
    main()
