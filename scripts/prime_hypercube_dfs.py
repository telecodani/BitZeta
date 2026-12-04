import json
import random
import time

if hasattr(int, "bit_count"):
    popcount = int.bit_count
else:
    def popcount(x: int) -> int:
        return bin(x).count("1")


# ==============================================================================
# 1. FAST SIEVE AND PRIME HYPERCUBE GRAPH CONSTRUCTION
# ==============================================================================
def sieve_of_eratosthenes(limit: int) -> bytearray:
    is_prime = bytearray(b"\x01") * (limit + 1)
    is_prime[0:2] = b"\x00\x00"
    root = int(limit**0.5)
    for p in range(2, root + 1):
        if is_prime[p]:
            start = p * p
            count = ((limit - start) // p) + 1
            is_prime[start : limit + 1 : p] = b"\x00" * count
    return is_prime


def build_k_bit_graph(k: int, is_prime: bytearray, strict: bool = True):
    p_min = (1 << (k - 1)) if strict else 2
    p_max = (1 << k) - 1
    if p_min > p_max:
        return [], []

    primes = [n for n in range(p_min, p_max + 1) if is_prime[n]]
    pos = {p: idx for idx, p in enumerate(primes)}
    adj = [[] for _ in primes]

    for idx, p in enumerate(primes):
        for bit in range(k):
            neighbor = p ^ (1 << bit)
            j = pos.get(neighbor)
            if j is not None:
                adj[idx].append(j)

    return primes, adj


def find_connected_components(n: int, adj: list) -> list:
    visited = [False] * n
    components = []
    for start in range(n):
        if not visited[start]:
            visited[start] = True
            queue = [start]
            idx = 0
            while idx < len(queue):
                u = queue[idx]
                idx += 1
                for v in adj[u]:
                    if not visited[v]:
                        visited[v] = True
                        queue.append(v)
            components.append(queue)
    return components


# ==============================================================================
# 2. MATHEMATICAL UPPER BOUND (Bipartite Parity + Leaf Lemma)
# ==============================================================================
def component_upper_bound(comp: list, primes: list, adj: list) -> int:
    n_c = len(comp)
    if n_c <= 2:
        return n_c

    evens = 0
    odds = 0
    even_leaves = 0
    odd_leaves = 0

    for u in comp:
        is_odd = popcount(primes[u]) & 1
        degree = len(adj[u])
        if is_odd:
            odds += 1
            if degree == 1:
                odd_leaves += 1
        else:
            evens += 1
            if degree == 1:
                even_leaves += 1

    # A simple path has at most 2 endpoints, so it can include at most 2 degree-1 vertices
    best_bound = 0
    for cap_even, cap_odd in ((2, 0), (1, 1), (0, 2)):
        avail_e = evens - max(0, even_leaves - cap_even)
        avail_o = odds - max(0, odd_leaves - cap_odd)
        bound = 2 * min(avail_e, avail_o) + (1 if avail_e != avail_o else 0)
        if bound > best_bound:
            best_bound = bound

    return min(n_c, best_bound)


# ==============================================================================
# 3. ENGINE 1: HEURISTIC HUNTER (Warnsdorff + Pósa Rotations)
# ==============================================================================
def hunt_with_posa(adj_local: list, neighbors_local: list, restarts: int, seed: int = 42) -> list:
    m = len(adj_local)
    if m <= 1:
        return list(range(m))

    rng = random.Random(seed)
    degrees = [len(neighbors_local[u]) for u in range(m)]
    start_candidates = sorted(range(m), key=lambda u: degrees[u])

    best_path = []

    for attempt in range(restarts):
        if attempt < len(start_candidates):
            start = start_candidates[attempt]
        else:
            start = rng.randrange(m)

        path = [start]
        visited = 1 << start
        blind_rotations = 0
        max_blind = 45

        while True:
            # Phase A: Greedy Warnsdorff extension on both endpoints
            extended = True
            while extended:
                extended = False
                for reverse_flag in (False, True):
                    if reverse_flag and len(path) > 1:
                        path.reverse()
                    endpoint = path[-1]
                    free_mask = adj_local[endpoint] & ~visited
                    if free_mask:
                        best_v = -1
                        min_score = m + 2
                        temp = free_mask
                        while temp:
                            lsb = temp & -temp
                            v = lsb.bit_length() - 1
                            rem_deg = popcount(adj_local[v] & ~visited)
                            score = (m + 1) if rem_deg == 0 else rem_deg
                            if score < min_score or (score == min_score and rng.random() < 0.45):
                                min_score = score
                                best_v = v
                            temp ^= lsb
                        path.append(best_v)
                        visited |= 1 << best_v
                        extended = True
                        blind_rotations = 0
                        break

            if len(path) == m:
                return path

            # Phase B: Pósa rotational transform when both ends are stuck
            if len(path) < 3 or blind_rotations >= max_blind:
                break

            if blind_rotations % 2 == 1:
                path.reverse()

            endpoint = path[-1]
            pos_in_path = {node: idx for idx, node in enumerate(path)}
            open_pivots = []
            closed_pivots = []

            for v in neighbors_local[endpoint]:
                idx = pos_in_path.get(v)
                if idx is not None and idx <= len(path) - 3:
                    new_endpoint = path[idx + 1]
                    if adj_local[new_endpoint] & ~visited:
                        open_pivots.append(idx)
                    else:
                        closed_pivots.append(idx)

            if open_pivots:
                pivot_idx = rng.choice(open_pivots)
                path[pivot_idx + 1 :] = reversed(path[pivot_idx + 1 :])
                blind_rotations = 0
            elif closed_pivots:
                pivot_idx = rng.choice(closed_pivots)
                path[pivot_idx + 1 :] = reversed(path[pivot_idx + 1 :])
                blind_rotations += 1
            else:
                break

        if len(path) > len(best_path):
            best_path = path[:]

    return best_path


# ==============================================================================
# 4. ENGINE 2: EXACT CERTIFIER (Bitmask Branch-and-Bound)
# ==============================================================================
def solve_component_dfs(
    comp: list, primes: list, adj: list, global_best_len: int, node_budget: int
):
    m = len(comp)
    comp_bound = component_upper_bound(comp, primes, adj)
    if comp_bound <= global_best_len:
        return [], comp_bound, True, 0

    local_map = {u_orig: i for i, u_orig in enumerate(comp)}
    adj_local = [0] * m
    neighbors_local = [[] for _ in range(m)]
    even_mask = 0
    odd_mask = 0
    parity = [0] * m

    for i, u_orig in enumerate(comp):
        is_odd = popcount(primes[u_orig]) & 1
        parity[i] = is_odd
        if is_odd:
            odd_mask |= 1 << i
        else:
            even_mask |= 1 << i
        for v_orig in adj[u_orig]:
            j = local_map[v_orig]
            adj_local[i] |= 1 << j
            neighbors_local[i].append(j)

    for i in range(m):
        neighbors_local[i].sort(key=lambda j: len(neighbors_local[j]))

    posa_restarts = min(500, max(120, 2 * m))
    local_best = hunt_with_posa(adj_local, neighbors_local, restarts=posa_restarts)

    if len(local_best) >= comp_bound or node_budget <= 0:
        orig_path = [comp[i] for i in local_best]
        is_exact = len(local_best) == comp_bound
        return orig_path, comp_bound, is_exact, 0

    all_mask = (1 << m) - 1
    nodes = 0
    exhausted = False
    current_path = []

    def suffix_bound(u: int, remaining: int, cur_len: int, target: int) -> int:
        opp_mask = odd_mask if parity[u] == 0 else even_mask
        same_mask = even_mask if parity[u] == 0 else odd_mask

        a0 = popcount(remaining & opp_mask)
        b0 = popcount(remaining & same_mask)
        ub0 = (2 * a0) if a0 <= b0 else (2 * b0 + 1)
        if cur_len + ub0 <= target:
            return ub0

        reachable = 0
        frontier = adj_local[u] & remaining
        while frontier:
            reachable |= frontier
            nxt = 0
            temp = frontier
            while temp:
                lsb = temp & -temp
                nxt |= adj_local[lsb.bit_length() - 1]
                temp ^= lsb
            frontier = (nxt & remaining) & ~reachable

        a = popcount(reachable & opp_mask)
        b = popcount(reachable & same_mask)
        ub_reach = (2 * a) if a <= b else (2 * b + 1)
        if cur_len + ub_reach <= target:
            return ub_reach

        if cur_len + ub_reach - target <= 5:
            leaves_a = 0
            leaves_b = 0
            m_mask = reachable | (1 << u)
            temp = reachable
            while temp:
                lsb = temp & -temp
                deg_m = adj_local[lsb.bit_length() - 1] & m_mask
                if (deg_m & (deg_m - 1)) == 0:
                    if lsb & opp_mask:
                        leaves_a += 1
                    else:
                        leaves_b += 1
                temp ^= lsb

            a1 = a - (leaves_a - 1 if leaves_a > 1 else 0)
            b1 = b - leaves_b
            c1 = (2 * a1) if a1 <= b1 else (2 * b1 + 1)

            a2 = a - leaves_a
            b2 = b - (leaves_b - 1 if leaves_b > 1 else 0)
            c2 = (2 * a2) if a2 <= b2 else (2 * b2 + 1)

            return c1 if c1 >= c2 else c2

        return ub_reach

    def dfs(u: int, remaining: int):
        nonlocal local_best, nodes, exhausted
        nodes += 1
        if nodes > node_budget:
            exhausted = True
            return

        cur_len = len(current_path)
        if cur_len > len(local_best):
            local_best = current_path[:]
            if cur_len == comp_bound:
                return

        target = max(global_best_len, len(local_best))
        if cur_len + suffix_bound(u, remaining, cur_len, target) <= target:
            return

        for v in neighbors_local[u]:
            bit_v = 1 << v
            if remaining & bit_v:
                current_path.append(v)
                dfs(v, remaining ^ bit_v)
                current_path.pop()
                if exhausted or len(local_best) == comp_bound:
                    return

    start_order = sorted(range(m), key=lambda i: len(neighbors_local[i]))
    for start in start_order:
        if exhausted or len(local_best) == comp_bound:
            break
        current_path = [start]
        dfs(start, all_mask ^ (1 << start))

    is_exact = (not exhausted) or (len(local_best) == comp_bound)
    final_bound = len(local_best) if is_exact else comp_bound
    return [comp[i] for i in local_best], final_bound, is_exact, nodes


# ==============================================================================
# 5. INDEPENDENT WITNESS VERIFIER
# ==============================================================================
def verify_chain(prime_path: list, k: int, is_prime: bytearray, strict: bool):
    if not prime_path:
        return
    p_min = (1 << (k - 1)) if strict else 2
    p_max = (1 << k) - 1

    if len(set(prime_path)) != len(prime_path):
        raise ValueError(f"k={k}: Duplicate primes in chain!")
    for p in prime_path:
        if not (p_min <= p <= p_max):
            raise ValueError(f"k={k}: {p} out of range [{p_min}, {p_max}]")
        if not is_prime[p]:
            raise ValueError(f"k={k}: {p} is NOT prime!")

    for a, b in zip(prime_path, prime_path[1:]):
        xor = a ^ b
        if not (xor > 0 and (xor & (xor - 1)) == 0):
            raise ValueError(f"k={k}: {a} -> {b} flips more than 1 bit!")


# ==============================================================================
# 6. MAIN CAMPAIGN RUNNER
# ==============================================================================
def run_campaign(k_max: int = 12, strict: bool = True, dfs_budget: int = 350_000):
    mode_label = "STRICT (2^(k-1) <= p < 2^k)" if strict else "CUMULATIVE (2 <= p < 2^k)"
    print(f"\n=== BITZETA PRIME HYPERCUBE HUNTER (DFS) | MODE: {mode_label} ===")
    is_prime = sieve_of_eratosthenes(1 << k_max)

    header = (
        f"{'k':>2} | {'Primes':>6} | {'MaxComp':>7} | {'Record':>6} | "
        f"{'Steps':>5} | {'UpperBnd':>8} | {'Status':>10} | {'Time':>7}"
    )
    print("-" * len(header))
    print(header)
    print("-" * len(header))

    seq_nodes = []
    seq_steps = []
    json_log = {}

    for k in range(2, k_max + 1):
        t0 = time.perf_counter()
        primes, adj = build_k_bit_graph(k, is_prime, strict=strict)
        components = find_connected_components(len(primes), adj)
        components.sort(key=lambda c: component_upper_bound(c, primes, adj), reverse=True)
        max_comp_size = max((len(c) for c in components), default=0)

        best_idx = []
        max_open_bound = 0

        for comp in components:
            comp_ub = component_upper_bound(comp, primes, adj)
            if comp_ub <= len(best_idx):
                break

            comp_path, eff_bound, is_comp_exact, _ = solve_component_dfs(
                comp, primes, adj, len(best_idx), dfs_budget
            )
            if len(comp_path) > len(best_idx):
                best_idx = comp_path
            if not is_comp_exact and eff_bound > max_open_bound:
                max_open_bound = eff_bound

        global_exact = len(best_idx) >= max_open_bound
        global_bound = len(best_idx) if global_exact else max_open_bound

        prime_path = [primes[i] for i in best_idx]
        verify_chain(prime_path, k, is_prime, strict=strict)

        dt = time.perf_counter() - t0
        n_primes = len(prime_path)
        n_steps = max(0, n_primes - 1)
        status = "EXACT" if global_exact else "LOWER BND"

        seq_nodes.append(n_primes)
        seq_steps.append(n_steps)
        json_log[str(k)] = {
            "mode": mode_label,
            "total_primes_k": len(primes),
            "record_primes": n_primes,
            "record_steps": n_steps,
            "upper_bound": global_bound,
            "exact": global_exact,
            "chain": prime_path,
        }

        print(
            f"{k:>2} | {len(primes):>6} | {max_comp_size:>7} | {n_primes:>6} | "
            f"{n_steps:>5} | {global_bound:>8} | {status:>10} | {dt:>6.2f}s"
        )

    print("-" * len(header))
    exact_nodes = [
        str(json_log[str(k)]["record_primes"])
        for k in range(2, k_max + 1)
        if json_log[str(k)]["exact"]
    ]
    print("\nOEIS-ready sequences (https://oeis.org):")
    print(f"  -> Primes (k>=2): {', '.join(map(str, seq_nodes))}")
    print(f"  -> Steps  (k>=2): {', '.join(map(str, seq_steps))}")
    print(f"  -> Certified EXACT prefix (primes): {', '.join(exact_nodes)}")

    out_json = (
        "bitzeta_dfs_strict.json" if strict else "bitzeta_dfs_cumulative.json"
    )
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(json_log, f, indent=2)
    print(f"Verified chains saved to: {out_json}")
    return json_log


if __name__ == "__main__":
    run_campaign(k_max=12, strict=True, dfs_budget=350_000)
    # run_campaign(k_max=11, strict=False, dfs_budget=350_000)
