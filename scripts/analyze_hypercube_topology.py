import json
from collections import deque

from prime_hypercube_dfs import (
    build_k_bit_graph,
    component_upper_bound,
    find_connected_components,
    popcount,
    sieve_of_eratosthenes,
)

OEIS_A353738 = [0, 2, 2, 1, 5, 3, 7, 5, 15, 15, 19, 24, 39, 48, 35, 64]

# Masks for alternating binary digit sum A(n) = popcount(n & EVEN_BITS) - popcount(n & ODD_BITS)
EVEN_BIT_MASK = 0x5555555555555555
ODD_BIT_MASK = 0xAAAAAAAAAAAAAAAA


def alternating_bit_sum(n: int) -> int:
    """Computes A(n) = (# 1-bits in even positions) - (# 1-bits in odd positions)."""
    return popcount(n & EVEN_BIT_MASK) - popcount(n & ODD_BIT_MASK)


def hartley_t_sector(n: int) -> int:
    """Computes Hartley's (2002) sector invariant t(n) = floor(A(n) / 3)."""
    return alternating_bit_sum(n) // 3


def paulsen_chi_parity(p: int) -> int:
    """Computes Paulsen's (2002) parity invariant chi(p) = 1_{p == 2 (mod 3)} XOR (s_2(p) mod 2)."""
    return (1 if (p % 3 == 2) else 0) ^ (popcount(p) & 1)


def max_shortest_path_vertices(n_vertices: int, components: list[list[int]], adj: list[list[int]]) -> int:
    """
    Computes the exact maximum shortest-path vertex count across all connected components:
    0 when |V| == 0, and (max_dist + 1) otherwise via exact all-pairs BFS.
    """
    if n_vertices == 0:
        return 0

    max_dist = 0
    dist = [-1] * n_vertices
    stamp = 0
    seen = [0] * n_vertices

    for comp in components:
        if len(comp) <= max_dist + 1:
            continue
        for src in comp:
            stamp += 1
            seen[src] = stamp
            dist[src] = 0
            q = deque([src])
            while q:
                u = q.popleft()
                du = dist[u]
                if du > max_dist:
                    max_dist = du
                nxt_d = du + 1
                for v in adj[u]:
                    if seen[v] != stamp:
                        seen[v] = stamp
                        dist[v] = nxt_d
                        q.append(v)

    return max_dist + 1


def compute_two_core_size(adj_local: list[list[int]]) -> int:
    """Iteratively peels vertices of degree < 2 to find the exact 2-core vertex count."""
    m = len(adj_local)
    deg = [len(nb) for nb in adj_local]
    removed = [False] * m
    q = deque()
    for u in range(m):
        if deg[u] < 2:
            removed[u] = True
            q.append(u)

    while q:
        u = q.popleft()
        for v in adj_local[u]:
            if not removed[v]:
                deg[v] -= 1
                if deg[v] < 2:
                    removed[v] = True
                    q.append(v)

    return sum(1 for r in removed if not r)


def tarjan_biconnected_metrics(adj_local: list[list[int]]) -> tuple[int, int, int]:
    """
    Iterative Tarjan block-cut / bridge DFS on a connected simple undirected graph.
    Returns (articulation_points_count, bridges_count, largest_bcc_vertex_count).
    """
    m = len(adj_local)
    if m == 0:
        return 0, 0, 0
    if m == 1:
        return 0, 0, 1

    disc = [-1] * m
    low = [0] * m
    parent = [-1] * m
    is_art = [False] * m
    bridges = 0
    max_bcc_verts = 0

    timer = 0
    disc[0] = low[0] = timer
    timer += 1
    root_children = 0

    edge_stack: list[tuple[int, int]] = []
    dfs_stack: list[tuple[int, int]] = [(0, 0)]

    while dfs_stack:
        u, idx = dfs_stack[-1]
        if idx < len(adj_local[u]):
            v = adj_local[u][idx]
            dfs_stack[-1] = (u, idx + 1)
            if v == parent[u]:
                continue
            if disc[v] == -1:
                parent[v] = u
                if u == 0:
                    root_children += 1
                disc[v] = low[v] = timer
                timer += 1
                edge_stack.append((u, v))
                dfs_stack.append((v, 0))
            elif disc[v] < disc[u]:
                edge_stack.append((u, v))
                if disc[v] < low[u]:
                    low[u] = disc[v]
        else:
            dfs_stack.pop()
            p = parent[u]
            if p != -1:
                if low[u] < low[p]:
                    low[p] = low[u]
                if low[u] > disc[p]:
                    bridges += 1
                if low[u] >= disc[p]:
                    bcc_nodes = set()
                    while True:
                        eu, ev = edge_stack.pop()
                        bcc_nodes.add(eu)
                        bcc_nodes.add(ev)
                        if eu == p and ev == u:
                            break
                    if len(bcc_nodes) > max_bcc_verts:
                        max_bcc_verts = len(bcc_nodes)
                    if p != 0:
                        is_art[p] = True

    if root_children >= 2:
        is_art[0] = True

    return sum(is_art), bridges, max_bcc_verts


def verify_sector_invariants(primes: list[int], adj: list[list[int]], k: int) -> tuple[bool, bool]:
    """
    Verifies for all strict k >= 3 (primes p > 3):
    1) Paulsen-Hartley relation: chi(p) == (t(p) + 1) mod 2 for every prime p > 3.
    2) Hartley (2002) sector conservation: t(p) == t(q) across every Hamming-1 edge.
    3) Paulsen (2002) parity conservation: chi(p) == chi(q) across every Hamming-1 edge.
    """
    for u, p in enumerate(primes):
        if p <= 3:
            raise ValueError(f"k={k}: unexpected prime <= 3 in strict k>=3 graph: {p}")
        t_u = hartley_t_sector(p)
        chi_u = paulsen_chi_parity(p)
        if chi_u != ((t_u + 1) & 1):
            raise ValueError(
                f"k={k}: chi(p) != (t(p)+1) mod 2 at p={p} (chi={chi_u}, t={t_u})"
            )
        for v in adj[u]:
            q = primes[v]
            t_v = hartley_t_sector(q)
            chi_v = paulsen_chi_parity(q)
            if t_u != t_v:
                raise ValueError(
                    f"k={k}: Hartley t(p) invariant violated on edge {p} (t={t_u}) <-> {q} (t={t_v})"
                )
            if chi_u != chi_v:
                raise ValueError(
                    f"k={k}: Paulsen chi(p) invariant violated on edge {p} <-> {q}"
                )
    return True, True


def verify_topology_primitives():
    """Self-test on canonical small graphs and Hartley sector landmarks."""
    p5 = [[1], [0, 2], [1, 3], [2, 4], [3]]
    if compute_two_core_size(p5) != 0 or tarjan_biconnected_metrics(p5) != (3, 4, 2):
        raise RuntimeError("Self-test failed on path P_5")

    star = [[1, 2, 3], [0], [0], [0]]
    if compute_two_core_size(star) != 0 or tarjan_biconnected_metrics(star) != (1, 3, 2):
        raise RuntimeError("Self-test failed on star K_{1,3}")

    c6 = [[1, 5], [0, 2], [1, 3], [2, 4], [3, 5], [4, 0]]
    if compute_two_core_size(c6) != 6 or tarjan_biconnected_metrics(c6) != (0, 0, 6):
        raise RuntimeError("Self-test failed on cycle C_6")

    bowtie = [[1, 3], [0, 2], [1, 3, 4, 6], [0, 2], [2, 5], [4, 6], [2, 5]]
    if compute_two_core_size(bowtie) != 7 or tarjan_biconnected_metrics(bowtie) != (1, 0, 4):
        raise RuntimeError("Self-test failed on bowtie graph")

    dumbbell = [[1, 3], [0, 2], [1, 3, 4], [0, 2], [2, 5, 7], [4, 6], [5, 7], [4, 6]]
    if compute_two_core_size(dumbbell) != 8 or tarjan_biconnected_metrics(dumbbell) != (2, 1, 4):
        raise RuntimeError("Self-test failed on dumbbell graph")

    # Hartley (2002) outer-sector prime landmarks: A(3)=0, A(277)=+4 (t=+1), A(683)=-4 (t=-2)
    if alternating_bit_sum(3) != 0:
        raise RuntimeError("A(3) landmark check failed")
    if alternating_bit_sum(277) != 4 or hartley_t_sector(277) != 1:
        raise RuntimeError("Hartley t=+1 landmark check failed on p=277")
    if alternating_bit_sum(683) != -4 or hartley_t_sector(683) != -2:
        raise RuntimeError("Hartley t=-2 landmark check failed on p=683")


def run_topology_audit(k_max: int = 16):
    verify_topology_primitives()
    is_prime = sieve_of_eratosthenes(1 << k_max)

    print("\n=== PART A: STRICT k-BIT SHORTEST-PATH DIAMETER AUDIT vs. OEIS A353738 ===", flush=True)
    header_a = f"{'k':>2} | {'Primes':>6} | {'Comps':>5} | {'MaxShortestVerts':>16} | {'OEIS A353738':>12} | {'Match':>5}"
    print("-" * len(header_a), flush=True)
    print(header_a, flush=True)
    print("-" * len(header_a), flush=True)

    shortest_seq = []
    gc_rows = []
    audit_json = {
        "oeis_a353738_match": False,
        "hartley_t_sector_invariant_verified_k3_to_16": False,
        "chi_sector_invariant_verified_k3_to_16": False,
        "shortest_path_vertices_k1_to_16": [],
        "giant_components": {},
    }

    all_hartley_ok = True
    all_chi_ok = True
    for k in range(1, k_max + 1):
        primes, adj = build_k_bit_graph(k, is_prime, strict=True)
        comps = find_connected_components(len(primes), adj)
        sp_verts = max_shortest_path_vertices(len(primes), comps, adj)
        shortest_seq.append(sp_verts)
        ref = OEIS_A353738[k - 1]
        ok = sp_verts == ref
        print(
            f"{k:>2} | {len(primes):>6} | {len(comps):>5} | {sp_verts:>16} | {ref:>12} | {'OK' if ok else 'FAIL':>5}",
            flush=True,
        )
        if not ok:
            raise ValueError(f"A353738 mismatch at k={k}: got {sp_verts}, expected {ref}")

        hartley_ok = False
        chi_ok = False
        if k >= 3:
            hartley_ok, chi_ok = verify_sector_invariants(primes, adj, k)
            all_hartley_ok = all_hartley_ok and hartley_ok
            all_chi_ok = all_chi_ok and chi_ok

        if k >= 5 and comps:
            comps_sorted = sorted(
                comps,
                key=lambda c: (len(c), component_upper_bound(c, primes, adj)),
                reverse=True,
            )
            gc = comps_sorted[0]
            gc_t = hartley_t_sector(primes[gc[0]])
            second_comp_v = len(comps_sorted[1]) if len(comps_sorted) >= 2 else 0
            second_t = (
                hartley_t_sector(primes[comps_sorted[1][0]])
                if len(comps_sorted) >= 2
                else None
            )

            local_map = {u_orig: i for i, u_orig in enumerate(gc)}
            adj_gc = [[local_map[v] for v in adj[u]] for u in gc]

            v_cnt = len(gc)
            e_cnt = sum(len(nb) for nb in adj_gc) // 2
            leaves = sum(1 for nb in adj_gc if len(nb) == 1)
            art_pts, bridges, max_bcc = tarjan_biconnected_metrics(adj_gc)
            core2 = compute_two_core_size(adj_gc)
            bip_ub = component_upper_bound(gc, primes, adj)

            row = {
                "k": k,
                "total_primes": len(primes),
                "hartley_t_sector_invariant_verified": hartley_ok,
                "chi_sector_invariant_verified": chi_ok,
                "gc_vertices": v_cnt,
                "gc_hartley_t": gc_t,
                "second_largest_comp_vertices": second_comp_v,
                "second_largest_hartley_t": second_t,
                "gc_edges": e_cnt,
                "gc_leaves": leaves,
                "articulation_points": art_pts,
                "bridges": bridges,
                "two_core_size": core2,
                "largest_bcc_vertices": max_bcc,
                "bipartite_leaf_ub": bip_ub,
            }
            gc_rows.append(row)
            audit_json["giant_components"][str(k)] = row

    print("-" * len(header_a), flush=True)
    if shortest_seq != OEIS_A353738:
        raise ValueError(f"Sequence mismatch: {shortest_seq}")

    audit_json["oeis_a353738_match"] = True
    audit_json["hartley_t_sector_invariant_verified_k3_to_16"] = all_hartley_ok
    audit_json["chi_sector_invariant_verified_k3_to_16"] = all_chi_ok
    audit_json["shortest_path_vertices_k1_to_16"] = shortest_seq
    print(f"VERIFIED: Exact match with OEIS A353738 for k=1..16: {', '.join(map(str, shortest_seq))}", flush=True)
    print(
        "VERIFIED: Hartley (2002) t(p) = floor(A(p)/3) sector invariant and chi(p) == (t(p)+1) mod 2 "
        "hold across all primes and edges for k=3..16.",
        flush=True,
    )

    print("\n=== PART B: GIANT & HARTLEY-SECTOR TOPOLOGY AUDIT (STRICT MODE, k = 5..16) ===", flush=True)
    header_b = (
        f"{'k':>2} | {'|V_gc|':>6} | {'t_gc':>4} | {'2ndCmp':>6} | {'t_2nd':>5} | {'|E_gc|':>6} | "
        f"{'Leaves':>6} | {'ArtPts':>6} | {'Bridges':>7} | {'2-Core':>6} | {'MaxBCC':>6} | {'BipLeafUB':>9}"
    )
    print("-" * len(header_b), flush=True)
    print(header_b, flush=True)
    print("-" * len(header_b), flush=True)
    for r in gc_rows:
        t2_str = "-" if r["second_largest_hartley_t"] is None else f"{r['second_largest_hartley_t']:+d}"
        print(
            f"{r['k']:>2} | {r['gc_vertices']:>6} | {r['gc_hartley_t']:>+4d} | "
            f"{r['second_largest_comp_vertices']:>6} | {t2_str:>5} | "
            f"{r['gc_edges']:>6} | {r['gc_leaves']:>6} | {r['articulation_points']:>6} | "
            f"{r['bridges']:>7} | {r['two_core_size']:>6} | {r['largest_bcc_vertices']:>6} | "
            f"{r['bipartite_leaf_ub']:>9}",
            flush=True,
        )
    print("-" * len(header_b), flush=True)

    with open("bitzeta_topology_audit.json", "w", encoding="utf-8") as f:
        json.dump(audit_json, f, indent=2)
    print("Topology audit saved to: bitzeta_topology_audit.json", flush=True)


if __name__ == "__main__":
    run_topology_audit(16)
