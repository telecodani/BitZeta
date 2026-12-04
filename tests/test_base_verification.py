import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from frontier_ab_experiment import coprime_wheel_mask, vectorized_popcount
from prime_hypercube_dfs import (
    build_k_bit_graph,
    find_connected_components,
    sieve_of_eratosthenes,
    solve_component_dfs,
    verify_chain,
)


def test_frontier_c_strict_base():
    expected = {2: 2, 3: 2, 4: 1, 5: 5, 6: 3, 7: 7}
    is_prime = sieve_of_eratosthenes(1 << 8)
    for k, target in expected.items():
        primes, adj = build_k_bit_graph(k, is_prime, strict=True)
        comps = find_connected_components(len(primes), adj)
        best = []
        for comp in comps:
            path, _, is_exact, _ = solve_component_dfs(comp, primes, adj, len(best), 200_000)
            assert is_exact, f"k={k} should certify as exact"
            if len(path) > len(best):
                best = path
        prime_path = [primes[i] for i in best]
        verify_chain(prime_path, k, is_prime, strict=True)
        assert len(prime_path) == target, f"k={k}: expected {target}, got {len(prime_path)}"


def test_frontier_c_cumulative_k4():
    is_prime = sieve_of_eratosthenes(1 << 5)
    primes, adj = build_k_bit_graph(4, is_prime, strict=False)
    comps = find_connected_components(len(primes), adj)
    best = []
    for comp in comps:
        path, _, is_exact, _ = solve_component_dfs(comp, primes, adj, len(best), 50_000)
        assert is_exact
        if len(path) > len(best):
            best = path
    prime_path = [primes[i] for i in best]
    verify_chain(prime_path, 4, is_prime, strict=False)
    assert len(prime_path) == 5, f"k=4 cumulative: expected 5, got {len(prime_path)}"


def test_frontier_ab_utilities():
    s2 = vectorized_popcount(1024)
    for n in (0, 1, 2, 3, 5, 7, 17, 31, 255, 1023, 1024):
        assert int(s2[n]) == bin(n).count("1"), f"popcount mismatch at {n}"

    cop210, Q, phi_Q = coprime_wheel_mask(210, (2, 3, 5, 7))
    assert Q == 210 and phi_Q == 48
    assert int(cop210[1:211].sum()) == 48


if __name__ == "__main__":
    test_frontier_c_strict_base()
    test_frontier_c_cumulative_k4()
    test_frontier_ab_utilities()
    print("OK: All BitZeta base verifications (Frontiers A, B, and C) passed.")
