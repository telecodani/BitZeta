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


def verify_chi_sector_invariant(primes: list[int], adj: list[list[int]], k: int) -> bool:
    """
    Verifies that chi(p) = 1_{p == 2 (mod 3)} XOR (s_2(p) mod 2) is strictly conserved
    across every Hamming-1 edge in strict mode for k >= 3 (all primes p > 3).
    """
    for u, p in enumerate(primes):
        if p <= 3:
            raise ValueError(f"k={k}: unexpected prime <= 3 in strict k>=3 graph: {p}")
        chi_u = (1 if (p % 3 == 2) else 0) ^ (popcount(p) & 1)
        for v in adj[u]:
            q = primes[v]
            chi_v = (1 if (q % 3 == 2) else 0) ^ (popcount(q) & 1)
            if chi_u != chi_v:
                raise ValueError(f"k={k}: chi-sector invariant violated on edge {p} <-> {q}")
    return True


def verify_topology_primitives():
    """Self-test on canonical small graphs (path, star, cycle, bowtie, dumbbell)."""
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
        "chi_sector_invariant_verified_k3_to_16": False,
        "shortest_path_vertices_k1_to_16": [],
        "giant_components": {},
    }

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

        chi_ok = False
        if k >= 3:
            chi_ok = verify_chi_sector_invariant(primes, adj, k)
            all_chi_ok = all_chi_ok and chi_ok

        if k >= 5 and comps:
            comps_sorted = sorted(
                comps,
                key=lambda c: (len(c), component_upper_bound(c, primes, adj)),
                reverse=True,
            )
            gc = comps_sorted[0]
            second_comp_v = len(comps_sorted[1]) if len(comps_sorted) >= 2 else 0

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
                "chi_sector_invariant_verified": chi_ok,
                "gc_vertices": v_cnt,
                "second_largest_comp_vertices": second_comp_v,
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
    audit_json["chi_sector_invariant_verified_k3_to_16"] = all_chi_ok
    audit_json["shortest_path_vertices_k1_to_16"] = shortest_seq
    print(f"VERIFIED: Exact match with OEIS A353738 for k=1..16: {', '.join(map(str, shortest_seq))}", flush=True)
    print("VERIFIED: Exact chi(p) = 1_{p==2 mod 3} XOR (s_2(p) mod 2) sector invariant holds for k=3..16.", flush=True)

    print("\n=== PART B: GIANT & TWIN-SECTOR TOPOLOGY AUDIT (STRICT MODE, k = 5..16) ===", flush=True)
    header_b = (
        f"{'k':>2} | {'|V_gc|':>6} | {'2ndCmp':>6} | {'|E_gc|':>6} | {'Leaves':>6} | "
        f"{'ArtPts':>6} | {'Bridges':>7} | {'2-Core':>6} | {'MaxBCC':>6} | {'BipLeafUB':>9}"
    )
    print("-" * len(header_b), flush=True)
    print(header_b, flush=True)
    print("-" * len(header_b), flush=True)
    for r in gc_rows:
        print(
            f"{r['k']:>2} | {r['gc_vertices']:>6} | {r['second_largest_comp_vertices']:>6} | "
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
