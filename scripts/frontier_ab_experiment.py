import math
import wave
import numpy as np
import matplotlib.pyplot as plt


def vectorized_popcount(n_max: int) -> np.ndarray:
    """Computes s_2(n) for 0..n_max using a 16-bit LUT (NumPy 1.x and 2.x compatible)."""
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


def main(N: int = 300_000, show_plot: bool = True):
    # ==========================================================================
    # 1. RAW DATA: Sieve of Eratosthenes, von Mangoldt Lambda(n), and Thue-Morse
    # ==========================================================================
    is_prime = np.ones(N + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, int(N**0.5) + 1):
        if is_prime[p]:
            is_prime[p * p :: p] = False

    primes = np.nonzero(is_prime)[0]

    lam = np.zeros(N + 1, dtype=np.float64)
    for p in primes:
        log_p = math.log(int(p))
        pk = int(p)
        while pk <= N:
            lam[pk] = log_p
            pk *= int(p)

    s2 = vectorized_popcount(N)
    # +1 for even popcount, -1 for odd popcount
    tm = np.where((s2 & 1) == 0, 1.0, -1.0)

    # ==========================================================================
    # 2. BASELINE A: Linear X-ray Diffraction (Bragg Peaks / Ramanujan Sums)
    # ==========================================================================
    M = min(100_000, N)
    prime_lattice = is_prime[1 : M + 1].astype(np.float64)
    n_particles = int(prime_lattice.sum())

    rng = np.random.default_rng(42)
    random_lattice = np.zeros(M, dtype=np.float64)
    random_lattice[rng.choice(M, size=n_particles, replace=False)] = 1.0

    bragg_freqs = np.fft.rfftfreq(M, d=1.0)
    S_primes = np.abs(np.fft.rfft(prime_lattice - prime_lattice.mean())) ** 2 / n_particles
    S_random = np.abs(np.fft.rfft(random_lattice - random_lattice.mean())) ** 2 / n_particles

    # ==========================================================================
    # 3. BASELINE B: Classical Logarithmic Spectrum (Emergence of Zeta Zeros)
    # ==========================================================================
    idx = np.nonzero(lam > 0)[0]
    log_n = np.log(idx)
    U = math.log(N)
    hann_window = np.sin(np.pi * log_n / U) ** 2
    riemann_weights = (lam[idx] / np.sqrt(idx)) * hann_window

    gammas = np.linspace(10.0, 63.5, 2200)
    riemann_spectrum = np.empty_like(gammas)
    block = 200
    for i in range(0, len(gammas), block):
        g_chunk = gammas[i : i + block, None]
        riemann_spectrum[i : i + block] = -np.sum(
            riemann_weights[None, :] * np.cos(g_chunk * log_n[None, :]), axis=1
        )

    peak_mask = (
        (riemann_spectrum[1:-1] > riemann_spectrum[:-2])
        & (riemann_spectrum[1:-1] > riemann_spectrum[2:])
        & (riemann_spectrum[1:-1] > 2.5)
    )
    peak_indices = np.nonzero(peak_mask)[0] + 1

    detected_zeros = []
    detected_heights = []
    dg = gammas[1] - gammas[0]
    for k in peak_indices:
        y0, y1, y2 = riemann_spectrum[k - 1], riemann_spectrum[k], riemann_spectrum[k + 1]
        denom = y0 - 2.0 * y1 + y2
        delta = 0.5 * (y0 - y2) / denom if denom != 0.0 else 0.0
        detected_zeros.append(gammas[k] + delta * dg)
        detected_heights.append(y1 - 0.25 * (y0 - y2) * delta)

    detected_zeros = np.array(detected_zeros)
    detected_heights = np.array(detected_heights)

    known_zeros = [
        14.1347, 21.0220, 25.0109, 30.4249, 32.9351, 37.5862, 40.9187,
        43.3271, 48.0052, 49.7738, 52.9703, 56.4462, 59.3470, 60.8318,
    ]

    print(f"\nBitZeta — Primes analyzed up to N = {N:,}: {len(primes):,}")
    print("-" * 56)
    print(f"{'#':>2} | {'Extracted gamma':>18} | {'Known zeta zero':>20} | {'Error':>7}")
    print("-" * 56)
    for i, (det, ref) in enumerate(zip(detected_zeros, known_zeros), 1):
        print(f"{i:>2} | {det:>18.4f} | {ref:>20.4f} | {abs(det - ref):>7.4f}")
    print("-" * 56)

    # ==========================================================================
    # 4. FRONTIER A: Thue-Morse Parity Bias & Modular Wheel Null Models (Q=6, 210)
    # ==========================================================================
    n_start = 11  # Skip small primes dividing Q = 210
    n_vec = np.arange(N + 1, dtype=np.float64)
    inv_log = np.zeros(N + 1, dtype=np.float64)
    inv_log[n_start:] = 1.0 / np.log(n_vec[n_start:])

    tm_prime_step = np.zeros(N + 1, dtype=np.float64)
    tm_prime_step[n_start:] = is_prime[n_start:].astype(np.float64) * tm[n_start:]
    T_primes = np.cumsum(tm_prime_step)

    pi_x = np.cumsum(is_prime.astype(np.float64))
    sqrt_pi = np.sqrt(np.maximum(pi_x, 1.0))

    cop6, Q6, phi6 = coprime_wheel_mask(N, (2, 3))
    p_null6 = np.minimum(1.0, (Q6 / phi6) * inv_log) * cop6
    T_null6 = np.cumsum(p_null6 * tm)
    R6 = T_primes - T_null6

    cop210, Q210, phi210 = coprime_wheel_mask(N, (2, 3, 5, 7))
    p_null210 = np.minimum(1.0, (Q210 / phi210) * inv_log) * cop210
    T_null210 = np.cumsum(p_null210 * tm)
    R210 = T_primes - T_null210

    print(f"\n=== FRONTIER A: THUE-MORSE BIAS AT N = {N:,} ===")
    print(f"  Raw sum T_primes(N)        : {T_primes[N]:+10.2f}  ({T_primes[N]/sqrt_pi[N]:+.2f} * sqrt(pi(N)))")
    print(f"  Null model Q=6   (2,3)     : {T_null6[N]:+10.2f}  | Residual R6  : {R6[N]:+9.2f} ({R6[N]/sqrt_pi[N]:+.2f} sigma)")
    print(f"  Null model Q=210 (2,3,5,7) : {T_null210[N]:+10.2f}  | Residual R210: {R210[N]:+9.2f} ({R210[N]/sqrt_pi[N]:+.2f} sigma)")

    # ==========================================================================
    # 5. FRONTIER B: Thue-Morse Twisted Logarithmic Spectrum (Cleaned by Q=210)
    # ==========================================================================
    idx_b = np.nonzero(cop210 & (np.arange(N + 1) >= n_start))[0]
    log_nb = np.log(idx_b)
    win_b = np.sin(np.pi * log_nb / U) ** 2

    mean_lam_210 = Q210 / phi210
    twisted_weights = tm[idx_b] * ((lam[idx_b] - mean_lam_210) / np.sqrt(idx_b)) * win_b

    # Permutation control: identical magnitudes, randomly shuffled Thue-Morse signs
    tm_shuffled = rng.permutation(tm[idx_b])
    control_weights = tm_shuffled * ((lam[idx_b] - mean_lam_210) / np.sqrt(idx_b)) * win_b

    tm_spectrum = np.empty_like(gammas)
    control_spectrum = np.empty_like(gammas)
    for i in range(0, len(gammas), block):
        g_chunk = gammas[i : i + block, None]
        cos_mat = np.cos(g_chunk * log_nb[None, :])
        tm_spectrum[i : i + block] = np.sum(twisted_weights[None, :] * cos_mat, axis=1)
        control_spectrum[i : i + block] = np.sum(control_weights[None, :] * cos_mat, axis=1)

    noise_sigma = np.std(control_spectrum)
    max_peak_idx = int(np.argmax(np.abs(tm_spectrum)))
    print("\n=== FRONTIER B: THUE-MORSE TWISTED LOG SPECTRUM (Q=210 CLEANED) ===")
    print(f"  Permutation control std dev (1 sigma) : {noise_sigma:.3f}")
    print(
        f"  Largest observed peak                 : "
        f"{tm_spectrum[max_peak_idx]:+.3f} at gamma = {gammas[max_peak_idx]:.3f} "
        f"({abs(tm_spectrum[max_peak_idx]) / noise_sigma:.2f} sigma)"
    )

    # ==========================================================================
    # 6. AUDIO SYNTHESIS: Chord from Extracted Zeta Zeros (12 seconds)
    # ==========================================================================
    if len(detected_zeros) > 0:
        sr = 44100
        duration = 12.0
        t = np.linspace(0.0, duration, int(sr * duration), endpoint=False)
        audio = np.zeros_like(t)
        scale_factor = 15.0
        n_voices = len(detected_zeros)
        max_amp = float(np.max(detected_heights))

        for voice_idx, (gamma, amp) in enumerate(zip(detected_zeros, detected_heights)):
            freq_hz = gamma * scale_factor
            t_in = voice_idx * (6.0 / max(n_voices, 1))
            attack = np.clip((t - t_in) / 0.12, 0.0, 1.0)
            bell = 1.0 + 0.9 * np.exp(-np.maximum(0.0, t - t_in) * 2.5)
            voice_weight = (amp / max_amp) / (1.0 + 0.08 * voice_idx)
            audio += voice_weight * attack * bell * np.sin(2.0 * np.pi * freq_hz * t)

        audio *= np.clip((duration - t) / 2.0, 0.0, 1.0)
        audio = audio / (np.max(np.abs(audio)) + 1e-9) * 0.85

        wav_file = "prime_spectrum.wav"
        with wave.open(wav_file, "wb") as wf:
            wf.setnchannels(1)
            wf.setsampwidth(2)
            wf.setframerate(sr)
            wf.writeframes((audio * 32767).astype(np.int16).tobytes())
        print(f"\nAudio synthesized: {wav_file} (base: {detected_zeros[0] * scale_factor:.1f} Hz)")

    # ==========================================================================
    # 7. FOUR-PANEL DIAGNOSTIC FIGURE
    # ==========================================================================
    fig, axes = plt.subplots(4, 1, figsize=(12, 15))
    fig.patch.set_facecolor("#0f172a")
    for ax in axes:
        ax.set_facecolor("#0f172a")
        ax.tick_params(colors="#94a3b8")

    ax1 = axes[0]
    ax1.plot(bragg_freqs[1:], np.maximum(S_random[1:], 1e-4), color="#475569", alpha=0.5, lw=0.6, label="Random control")
    ax1.plot(bragg_freqs[1:], np.maximum(S_primes[1:], 1e-4), color="#38bdf8", lw=0.7, label="Primes (Bragg peaks)")
    for frac, label in [(1 / 6, "1/6"), (1 / 5, "1/5"), (1 / 3, "1/3"), (2 / 5, "2/5"), (1 / 2, "1/2")]:
        ax1.annotate(
            label,
            xy=(frac, S_primes[int(round(frac * M))]),
            xytext=(0, 6),
            textcoords="offset points",
            ha="center",
            color="#fbbf24",
            fontsize=9,
            fontweight="bold",
        )
    ax1.set_yscale("log")
    ax1.set_ylim(1e-2, 3e4)
    ax1.set_xlim(0, 0.52)
    ax1.set_title("1. Linear Diffraction (FFT): Modular Quasicrystal-Like Structure", color="white", fontsize=11)
    ax1.set_ylabel("S(f) [log]", color="#cbd5e1")
    ax1.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="white", loc="upper left")

    ax2 = axes[1]
    ax2.plot(gammas, riemann_spectrum, color="#a855f7", lw=1.4, label="Classical spectrum from sieve")
    if len(detected_zeros) > 0:
        ax2.scatter(detected_zeros, detected_heights, color="#f43f5e", zorder=5, s=30, label="Detected peaks")
    for g_ref in known_zeros:
        ax2.axvline(g_ref, color="#22c55e", ls="--", alpha=0.35, lw=0.9)
    ax2.axhline(0, color="#475569", lw=0.8)
    ax2.set_title("2. Classical Logarithmic Spectrum: Emergence of Riemann Zeta Zeros", color="white", fontsize=11)
    ax2.set_ylabel("Amplitude", color="#cbd5e1")
    ax2.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="white", loc="upper right")

    ax3 = axes[2]
    step_plot = max(1, N // 3000)
    xs = np.arange(1000, N + 1, step_plot)
    ax3.plot(xs, T_primes[xs] / sqrt_pi[xs], color="#f97316", lw=1.1, alpha=0.8, label="Raw T_primes / sqrt(pi(x))")
    ax3.plot(xs, R6[xs] / sqrt_pi[xs], color="#38bdf8", lw=1.2, label="Residual after Q=6 (2,3)")
    ax3.plot(xs, R210[xs] / sqrt_pi[xs], color="#22c55e", lw=1.4, label="Residual after Q=210 (2,3,5,7)")
    ax3.axhspan(-2.0, 2.0, color="#64748b", alpha=0.18, label="+-2 sqrt(pi(x)) band")
    ax3.axhline(0, color="#94a3b8", lw=0.8)
    ax3.set_title("3. Frontier A: Thue-Morse Prime Bias and Modular Null-Model Residuals", color="white", fontsize=11)
    ax3.set_ylabel("Residual / sqrt(pi(x))", color="#cbd5e1")
    ax3.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="white", loc="lower left")

    ax4 = axes[3]
    ax4.plot(gammas, control_spectrum, color="#64748b", lw=0.8, alpha=0.6, label="Permutation control")
    ax4.plot(gammas, tm_spectrum, color="#fbbf24", lw=1.3, label="Thue-Morse twisted spectrum (Q=210 cleaned)")
    ax4.axhline(3.0 * noise_sigma, color="#f43f5e", ls="--", lw=0.9, label="+-3 sigma noise threshold")
    ax4.axhline(-3.0 * noise_sigma, color="#f43f5e", ls="--", lw=0.9)
    ax4.axhline(0, color="#475569", lw=0.8)
    ax4.set_title("4. Frontier B: Hybrid Logarithmic Spectrum (Global Bit Parity x ln n)", color="white", fontsize=11)
    ax4.set_xlabel("Harmonic frequency gamma", color="#cbd5e1")
    ax4.set_ylabel("Twisted amplitude", color="#cbd5e1")
    ax4.legend(facecolor="#1e293b", edgecolor="#334155", labelcolor="white", loc="upper right")

    plt.tight_layout()
    plt.savefig("frontier_ab_experiment.png", dpi=160, facecolor=fig.get_facecolor())
    if show_plot:
        plt.show()


if __name__ == "__main__":
    main()
