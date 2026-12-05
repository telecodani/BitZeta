import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

from analyze_hypercube_topology import (
    alternating_bit_sum,
    hartley_t_sector,
    paulsen_chi_parity,
    verify_topology_primitives,
)
from frontier_ab_experiment import coprime_wheel_mask, vectorized_popcount
from prime_hypercube_dfs import (
    build_k_bit_graph,
    find_connected_components,
    sieve_of_eratosthenes,
    solve_component_dfs,
    verify_chain,
)
from prime_hypercube_milp import (
    add_undirected_edge,
    readback_verify_witness_txt,
    solve_component_milp,
    verify_local_simple_path,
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


def test_hartley_sector_landmarks():
    verify_topology_primitives()
    assert alternating_bit_sum(3) == 0 and hartley_t_sector(3) == 0
    assert alternating_bit_sum(277) == 4 and hartley_t_sector(277) == 1
    assert alternating_bit_sum(683) == -4 and hartley_t_sector(683) == -2
    for p in (5, 7, 11, 13, 17, 277, 683):
        assert paulsen_chi_parity(p) == ((hartley_t_sector(p) + 1) & 1)


def test_milp_fable_traps():
    # Trap 1: 15-vertex Type I pendant-tree trap (C4 + stem + two 5-node arms -> exact = 11)
    adj_t1 = [[] for _ in range(15)]
    for u, v in [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4)]:
        add_undirected_edge(adj_t1, u, v)
    for u, v in [(4, 5), (5, 6), (6, 7), (7, 8), (8, 9)]:
        add_undirected_edge(adj_t1, u, v)
    for u, v in [(4, 10), (10, 11), (11, 12), (12, 13), (13, 14)]:
        add_undirected_edge(adj_t1, u, v)
    r1 = solve_component_milp(list(range(15)), None, adj_t1, time_limit_s=15.0)
    verify_local_simple_path(r1["chain"], adj_t1)
    assert r1["exact"] and r1["opt_or_best"] == 11 and r1["type2_best"] == 10

    # Trap 2: 25-vertex hub + C10 + C10 + C4 lazy-subtour trap -> exact = 21
    adj_t2 = [[] for _ in range(25)]
    for base, length in [(1, 10), (11, 10), (21, 4)]:
        add_undirected_edge(adj_t2, 0, base)
        for i in range(length):
            add_undirected_edge(adj_t2, base + i, base + ((i + 1) % length))
    r2 = solve_component_milp(list(range(25)), None, adj_t2, time_limit_s=15.0)
    verify_local_simple_path(r2["chain"], adj_t2)
    assert r2["exact"] and r2["opt_or_best"] == 21 and r2["lazy_rounds"] >= 2


def test_witness_file_readback():
    witness_path = os.path.join(ROOT, "witnesses_strict_k1_19.txt")
    expected_seq = [0, 2, 2, 1, 5, 3, 7, 5, 15, 17, 37, 51, 82, 152, 328, 370, 1097, 1466, 3795]
    got = readback_verify_witness_txt(witness_path, expected_seq=expected_seq)
    assert got == expected_seq


if __name__ == "__main__":
    test_frontier_c_strict_base()
    test_frontier_c_cumulative_k4()
    test_frontier_ab_utilities()
    test_hartley_sector_landmarks()
    test_milp_fable_traps()
    test_witness_file_readback()
    print("OK: All BitZeta base and Phase 2/3 regression verifications passed.")
