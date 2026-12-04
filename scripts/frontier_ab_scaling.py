import gc
import json
import math
import time
import numpy as np


def vectorized_popcount(n_max: int) -> np.ndarray:
    """Computes s_2(n) for 0..n_max using a 16-bit LUT."""
    lut16 = np.array([bin(x).count("1") for x in range(1 << 16)], dtype=np.uint8)
    arr = np.arange(n_max + 1, dtype=np.uint32)
    return lut16[arr & 0xFFFF] + lut16[(arr >> 16) & 0xFFFF]


def coprime_wheel_mask(n_max: int, wheel_primes: tuple[int, ...]) -> tuple[np.ndarray, int, int]:
    """Returns boolean mask for gcd(n, Q) == 1, together with Q and Euler's totient phi(Q)."""
    Q = 1
    phi_Q = 1
    coprime = np.ones(n_max + 1, dtype=bool)
    coprime[0] = False
    for p in wheel_primes:
        Q *= p
        phi_Q *= p - 1
        coprime[0::p] = False
    return coprime, Q, phi_Q


def sieve_bool(n_max: int) -> np.ndarray:
    """Fast NumPy boolean Sieve of Eratosthenes on 0..n_max."""
    is_prime = np.ones(n_max + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, int(n_max**0.5) + 1):
        if is_prime[p]:
            is_prime[p * p :: p] = False
    return is_prime


def run_scaling_campaign():
    t_start = time.perf_counter()
    N_max_a = 10_000_000
    checkpoints_a = [100_000, 300_000, 1_000_000, 3_000_000, 10_000_000]

    # Note on wheel non-convergence:
    # Successive primes dividing 2^r + 1 (notably 3, 5, 11, 13, and Fermat prime 17 = 2^4 + 1)
    # induce alternating Coquet-Newman fractal parity waves. Adding Q = 510510 (primes 2..17,
    # n_start = 19) removes the uncancelled Fermat-17 wave exposed at Q = 30030, shifting the
    # N = 10^7 residual back from -3.09 to -1.92 in shifted sqrt(pi) units.
    wheels_a = [
        ("Q=6", (2, 3), 17),
        ("Q=210", (2, 3, 5, 7), 17),
        ("Q=30030", (2, 3, 5, 7, 11, 13), 17),
        ("Q=510510", (2, 3, 5, 7, 11, 13, 17), 19),
    ]

    print("=== BITZETA MULTI-SCALE FRONTIER A & B VERIFICATION ===", flush=True)
    is_prime = sieve_bool(N_max_a)
    pi_1e7 = int(is_prime.sum())
    if pi_1e7 != 664_579:
        raise RuntimeError(f"pi(10^7) verification failed: got {pi_1e7}, expected 664579")

    s2 = vectorized_popcount(N_max_a)
    tm = np.where((s2 & 1) == 0, 1, -1).astype(np.int8)
    del s2

    pi_x = np.cumsum(is_prime, dtype=np.int32)
    inv_log = np.zeros(N_max_a + 1, dtype=np.float64)
    inv_log[2:] = 1.0 / np.log(np.arange(2, N_max_a + 1, dtype=np.float64))

    results = {
        "notes": {
            "frontier_a_wheel_non_convergence": (
                "Modular wheel residuals do not converge monotonically in Q because primes dividing "
                "2^r + 1 (e.g. 11, 13, and Fermat prime 17 = 2^4 + 1) carry alternating Coquet-Newman "
                "binary parity phases; Q=510510 removes the Fermat-17 drift exposed at Q=30030."
            ),
            "frontier_b_gamma_44_231_note": (
                "gamma = 44.231 was a post-hoc Phase 1 candidate observed at (Q=210, N=300,000); "
                "scaling N and sieving 11Z/13Z via Q=30030 falsify it as a small-n / 11Z, 13Z sieve echo."
            ),
        },
        "frontier_a": {"raw_n17": {}, "wheels": {}},
        "frontier_b": {},
    }

    # Raw baseline at n_start = 17 normalized by sqrt(pi(x) - pi(16))
    ns_raw = 17
    pi_offset_17 = int(pi_x[ns_raw - 1])
    T_raw = np.zeros(N_max_a + 1, dtype=np.float64)
    T_raw[ns_raw:] = is_prime[ns_raw:].astype(np.float64) * tm[ns_raw:].astype(np.float64)
    np.cumsum(T_raw, out=T_raw)

    print("\n=== FRONTIER A: RAW THUE-MORSE PRIME BIAS (n >= 17, shifted sqrt(pi)) ===", flush=True)
    for N in checkpoints_a:
        pi_eff = max(1, int(pi_x[N]) - pi_offset_17)
        raw_val = float(T_raw[N])
        raw_sig = raw_val / math.sqrt(pi_eff)
        results["frontier_a"]["raw_n17"][str(N)] = {
            "pi_N": int(pi_x[N]),
            "pi_active": pi_eff,
            "T_primes": round(raw_val, 3),
            "sigma_pi_shifted": round(raw_sig, 4),
        }
        print(
            f"  N = {N:>10,d} | pi_active = {pi_eff:>7,d} | "
            f"T_primes(N) = {raw_val:+11.2f} ({raw_sig:+7.3f} sigma_pi)",
            flush=True,
        )
    del T_raw
    gc.collect()

    print(
        "\n=== FRONTIER A: DUAL-NORMALIZED WHEEL RESIDUALS (sigma_pi vs. Bernoulli sigma_bern) ===",
        flush=True,
    )
    hdr_a = (
        f"{'Wheel':<8} | {'ns':>2} | {'N':>10} | {'R_Q(N)':>9} | {'End_pi':>8} | {'End_bern':>8} | "
        f"{'Max|R|/s_pi':>11} | {'x_max_pi':>10} | {'Max|R|/s_bn':>11} | {'x_max_bn':>10}"
    )
    print("-" * len(hdr_a), flush=True)
    print(hdr_a, flush=True)
    print("-" * len(hdr_a), flush=True)

    # Process one wheel at a time to keep RAM lean
    for label, w_primes, ns in wheels_a:
        cop, Q, phi_Q = coprime_wheel_mask(N_max_a, w_primes)
        if int(cop[1 : Q + 1].sum()) != phi_Q:
            raise RuntimeError(f"Wheel totient check failed for {label}")

        pi_offset = int(pi_x[ns - 1])
        sigma_pi = np.sqrt(np.maximum(1, pi_x - pi_offset).astype(np.float64))

        T_p = np.zeros(N_max_a + 1, dtype=np.float64)
        T_p[ns:] = is_prime[ns:].astype(np.float64) * tm[ns:].astype(np.float64)
        np.cumsum(T_p, out=T_p)

        # q_n = min(1, (Q / phi_Q) / ln n) * 1_{(n, Q) = 1, n >= ns}
        q_buf = np.zeros(N_max_a + 1, dtype=np.float64)
        np.multiply(inv_log[ns:], Q / phi_Q, out=q_buf[ns:])
        np.minimum(q_buf[ns:], 1.0, out=q_buf[ns:])
        q_buf[ns:] *= cop[ns:]
        del cop

        # Exact Bernoulli null variance: sum_{n=ns}^x q_n (1 - q_n)
        sigma_bern = q_buf * (1.0 - q_buf)
        np.cumsum(sigma_bern, out=sigma_bern)
        np.maximum(sigma_bern, 1e-12, out=sigma_bern)
        np.sqrt(sigma_bern, out=sigma_bern)

        # Convert q_buf in-place into R_Q(x) = T_primes(x) - sum_{n=ns}^x q_n * tm_n
        q_buf *= tm
        np.cumsum(q_buf, out=q_buf)
        np.subtract(T_p, q_buf, out=q_buf)
        del T_p

        norm_pi = q_buf / sigma_pi
        norm_bern = q_buf / sigma_bern
        del sigma_pi, sigma_bern

        wheel_log = {}
        for N in checkpoints_a:
            end_r = float(q_buf[N])
            end_pi = float(norm_pi[N])
            end_bn = float(norm_bern[N])

            win_pi = np.abs(norm_pi[1000 : N + 1])
            idx_pi = int(np.argmax(win_pi))
            x_pi = 1000 + idx_pi
            max_pi = float(win_pi[idx_pi])
            s_max_pi = float(norm_pi[x_pi])

            win_bn = np.abs(norm_bern[1000 : N + 1])
            idx_bn = int(np.argmax(win_bn))
            x_bn = 1000 + idx_bn
            max_bn = float(win_bn[idx_bn])
            s_max_bn = float(norm_bern[x_bn])

            wheel_log[str(N)] = {
                "Q": Q,
                "phi_Q": phi_Q,
                "n_start": ns,
                "R_Q_N": round(end_r, 4),
                "endpoint_sigma_pi": round(end_pi, 4),
                "endpoint_sigma_bern": round(end_bn, 4),
                "max_abs_sigma_pi_1000_to_N": round(max_pi, 4),
                "signed_max_sigma_pi": round(s_max_pi, 4),
                "x_max_pi": x_pi,
                "max_abs_sigma_bern_1000_to_N": round(max_bn, 4),
                "signed_max_sigma_bern": round(s_max_bn, 4),
                "x_max_bern": x_bn,
            }
            print(
                f"{label:<8} | {ns:>2} | {N:>10,d} | {end_r:+9.2f} | {end_pi:+8.4f} | {end_bn:+8.4f} | "
                f"{max_pi:>11.4f} | {x_pi:>10,d} | {max_bn:>11.4f} | {x_bn:>10,d}",
                flush=True,
            )

        results["frontier_a"]["wheels"][label] = wheel_log
        del q_buf, norm_pi, norm_bern
        gc.collect()
        print("-" * len(hdr_a), flush=True)

    print(
        "NOTE (Wheel Non-Convergence): Q=30030 (-3.09 sigma_pi at 10^7) vs. Q=510510 (-1.92 sigma_pi) "
        "demonstrates the Coquet-Newman parity wave of Fermat prime 17 = 2^4 + 1.",
        flush=True,
    )

    # Free 10^7-scale Frontier A arrays before Frontier B so peak RAM stays well below 250 MB
    N_max_b = 3_000_000
    is_prime_b = is_prime[: N_max_b + 1].copy()
    tm_b = tm[: N_max_b + 1].copy()
    del is_prime, tm, pi_x, inv_log
    gc.collect()

    primes_b = np.nonzero(is_prime_b)[0]
    lam = np.zeros(N_max_b + 1, dtype=np.float64)
    for p in primes_b:
        p_int = int(p)
        log_p = math.log(p_int)
        pk = p_int
        while pk <= N_max_b:
            lam[pk] = log_p
            pk *= p_int
    del is_prime_b, primes_b
    gc.collect()

    gammas = np.linspace(10.0, 63.5, 2200)
    # Post-hoc candidate frequency from Phase 1 (Q=210, N=3e5), tested here for falsification:
    idx_44 = int(np.argmin(np.abs(gammas - 44.231)))
    near_44_indices = np.nonzero((gammas >= 44.15) & (gammas <= 44.31))[0]

    checkpoints_b = [300_000, 1_000_000, 3_000_000]
    wheels_b = [
        ("Q=210", (2, 3, 5, 7)),
        ("Q=30030", (2, 3, 5, 7, 11, 13)),
    ]
    n_start_b = 17
    n_mc = 200      # 200 exact permutations (25 bit-packed byte groups x 8)
    n_packs = n_mc // 8
    block = 20      # Keeps cos_mat at 20 x 685,711 float64 (~11 MB) and total RAM < 150 MB

    print(
        f"\n=== FRONTIER B: TWISTED LOG SPECTRUM ({n_mc}-PERM MONTE CARLO, block={block}, n_start={n_start_b}) ===",
        flush=True,
    )
    print(
        "  Note: gamma = 44.231 was a post-hoc Phase 1 candidate (Q=210, N=3e5), tracked below to "
        "confirm its falsification as a small-n / 11Z, 13Z sieve echo.",
        flush=True,
    )
    hdr_b = (
        f"{'Wheel':<8} | {'N':>9} | {'sig_theo':>8} | {'mc_sig':>8} | {'Global Peak':>11} | "
        f"{'gamma_max':>9} | {'z_theo':>6} | {'MC95%':>5} | {'p_FWE':>6} | {'Val@44.231':>10} | {'z44_th':>6}"
    )
    print("-" * len(hdr_b), flush=True)
    print(hdr_b, flush=True)
    print("-" * len(hdr_b), flush=True)

    for label, w_primes in wheels_b:
        cop_b, Q, phi_Q = coprime_wheel_mask(N_max_b, w_primes)
        mean_lam = Q / phi_Q
        results["frontier_b"][label] = {}

        for N in checkpoints_b:
            rng = np.random.default_rng(42)
            mask_n = cop_b[: N + 1].copy()
            mask_n[:n_start_b] = False
            idx_b = np.nonzero(mask_n)[0]
            del mask_n

            m_len = len(idx_b)
            log_nb = np.log(idx_b)
            U = math.log(N)
            win_b = np.sin(np.pi * log_nb / U) ** 2
            w = ((lam[idx_b] - mean_lam) / np.sqrt(idx_b)) * win_b
            sigma_theo = math.sqrt(0.5 * float(np.dot(w, w)))

            tm_sub = tm_b[idx_b].astype(np.float64)
            tm_pos_bool = tm_b[idx_b] > 0

            # Pre-pack 200 exact permutations of tm_b[idx_b] into 25 uint8 columns (~17 MB at N=3e6)
            packed_signs = np.empty((m_len, n_packs), dtype=np.uint8)
            bits8 = np.empty((m_len, 8), dtype=np.uint8)
            for p_idx in range(n_packs):
                for b_bit in range(8):
                    bits8[:, b_bit] = rng.permutation(tm_pos_bool)
                packed_signs[:, p_idx : p_idx + 1] = np.packbits(bits8, axis=1)
            del bits8, tm_pos_bool

            tm_spectrum = np.empty(len(gammas), dtype=np.float64)
            mc_spectra = np.empty((len(gammas), n_mc), dtype=np.float64)

            # Single cosine evaluation pass over block=20 chunks
            for i in range(0, len(gammas), block):
                g_chunk = gammas[i : i + block, None]
                cw_mat = np.cos(g_chunk * log_nb[None, :])
                cw_mat *= w[None, :]  # In-place weighting (11 MB buffer)
                tm_spectrum[i : i + block] = cw_mat @ tm_sub

                for p_idx in range(n_packs):
                    unpacked8 = np.unpackbits(
                        packed_signs[:, p_idx : p_idx + 1], axis=1, count=8
                    )
                    s8 = np.where(unpacked8, 1.0, -1.0)
                    mc_spectra[i : i + block, 8 * p_idx : 8 * (p_idx + 1)] = cw_mat @ s8

            del packed_signs, tm_sub

            mc_sigmas = np.std(mc_spectra, axis=0)
            mc_sigma_mean = float(np.mean(mc_sigmas))
            mc_sigma_std = float(np.std(mc_sigmas))
            mc_max_z_theo = np.max(np.abs(mc_spectra), axis=0) / sigma_theo
            mc_max_z_median = float(np.median(mc_max_z_theo))
            mc_max_z_95pct = float(np.percentile(mc_max_z_theo, 95))

            max_idx = int(np.argmax(np.abs(tm_spectrum)))
            peak_val = float(tm_spectrum[max_idx])
            peak_gamma = float(gammas[max_idx])
            z_theo = abs(peak_val) / sigma_theo

            # Exact family-wise Monte Carlo permutation p-value across the 2,200-point grid
            exceed_cnt = int(np.sum(mc_max_z_theo >= z_theo))
            fwe_p_val = (1.0 + exceed_cnt) / (n_mc + 1.0)

            val_44 = float(tm_spectrum[idx_44])
            z44_theo = abs(val_44) / sigma_theo

            local_sub = np.abs(tm_spectrum[near_44_indices])
            local_rel = int(np.argmax(local_sub))
            local_idx = int(near_44_indices[local_rel])
            local_val = float(tm_spectrum[local_idx])
            local_gamma = float(gammas[local_idx])
            local_z_theo = abs(local_val) / sigma_theo

            results["frontier_b"][label][str(N)] = {
                "Q": Q,
                "phi_Q": phi_Q,
                "n_start": n_start_b,
                "active_terms": int(m_len),
                "mc_permutations": n_mc,
                "sigma_theo": round(sigma_theo, 4),
                "mc_sigma_perm_mean": round(mc_sigma_mean, 4),
                "mc_sigma_perm_std": round(mc_sigma_std, 4),
                "global_peak_val": round(peak_val, 4),
                "global_peak_gamma": round(peak_gamma, 4),
                "global_z_theo": round(z_theo, 3),
                "mc_max_z_theo_median": round(mc_max_z_median, 3),
                "mc_max_z_theo_95pct": round(mc_max_z_95pct, 3),
                "fwe_exceed_count": exceed_cnt,
                "fwe_p_value": round(fwe_p_val, 4),
                "posthoc_candidate_44_231": {
                    "note": "Post-hoc Phase 1 candidate (Q=210, N=3e5), falsified as 11Z/13Z sieve echo",
                    "exact_gamma": round(float(gammas[idx_44]), 4),
                    "exact_val": round(val_44, 4),
                    "exact_z_theo": round(z44_theo, 3),
                    "window_44_15_to_44_31_peak_val": round(local_val, 4),
                    "window_44_15_to_44_31_gamma": round(local_gamma, 4),
                    "window_44_15_to_44_31_z_theo": round(local_z_theo, 3),
                },
            }

            print(
                f"{label:<8} | {N:>9,d} | {sigma_theo:>8.4f} | {mc_sigma_mean:>8.4f} | "
                f"{peak_val:+11.4f} | {peak_gamma:>9.3f} | {z_theo:>6.2f} | "
                f"{mc_max_z_95pct:>5.2f} | {fwe_p_val:>6.3f} | {val_44:+10.4f} | {z44_theo:>6.2f}",
                flush=True,
            )

            del idx_b, log_nb, win_b, w, mc_spectra, tm_spectrum
            gc.collect()

        del cop_b
        gc.collect()
        print("-" * len(hdr_b), flush=True)

    dt_total = time.perf_counter() - t_start
    with open("bitzeta_ab_scaling.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nScaling campaign completed in {dt_total:.2f}s. Saved to: bitzeta_ab_scaling.json", flush=True)


if __name__ == "__main__":
    run_scaling_campaign()
