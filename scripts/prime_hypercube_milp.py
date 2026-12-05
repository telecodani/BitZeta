import argparse
import json
import math
import os
import random
import time
from collections import deque

import numpy as np
import ortools
import scipy
from ortools.sat.python import cp_model
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from prime_hypercube_dfs import (
    build_k_bit_graph,
    component_upper_bound,
    find_connected_components,
    popcount,
    sieve_of_eratosthenes,
    verify_chain,
)

EVEN_BIT_MASK = 0x5555555555555555
ODD_BIT_MASK = 0xAAAAAAAAAAAAAAAA


def hartley_t_sector(n: int) -> int:
    """Hartley (2002) sector invariant t(n) = floor(A(n) / 3)."""
    a = popcount(n & EVEN_BIT_MASK) - popcount(n & ODD_BIT_MASK)
    return a // 3


# ==============================================================================
# 1. EXACT 2-CORE IDENTIFICATION & PENDANT-TREE REDUCTION
# ==============================================================================
def tree_diameter_2bfs(adj_local: list[list[int]]) -> list[int]:
    """Exact longest simple path in a connected tree via 2-pass BFS (immune to bicenter races)."""
    n = len(adj_local)
    if n == 0:
        return []
    if n == 1:
        return [0]

    def bfs_farthest(src: int) -> tuple[int, list[int]]:
        dist = [-1] * n
        parent = [-1] * n
        dist[src] = 0
        q = deque([src])
        far = src
        while q:
            u = q.popleft()
            if dist[u] > dist[far]:
                far = u
            for v in adj_local[u]:
                if dist[v] == -1:
                    dist[v] = dist[u] + 1
                    parent[v] = u
                    q.append(v)
        return far, parent

    end_a, _ = bfs_farthest(0)
    end_b, parent_from_a = bfs_farthest(end_a)

    chain = []
    cur = end_b
    while cur != -1:
        chain.append(cur)
        cur = parent_from_a[cur]
    chain.reverse()
    return chain


def reduce_component_to_2core(
    comp: list[int],
    primes: list[int] | None,
    full_adj: list[list[int]],
) -> dict:
    """
    Performs exact 2-core identification and pendant-tree DP on connected component `comp`.
    """
    n_c = len(comp)
    loc_of = {u_orig: i for i, u_orig in enumerate(comp)}
    adj_comp = [[loc_of[v_orig] for v_orig in full_adj[u_orig]] for u_orig in comp]

    bip_ceiling = (
        component_upper_bound(comp, primes, full_adj)
        if primes is not None
        else n_c
    )

    # Step 1: Iteratively peel deg <= 1 vertices ONLY to identify the 2-core set K
    deg = [len(nb) for nb in adj_comp]
    in_core = [True] * n_c
    peel_q = deque(w for w in range(n_c) if deg[w] <= 1)
    for w in peel_q:
        in_core[w] = False

    while peel_q:
        w = peel_q.popleft()
        for nb in adj_comp[w]:
            if in_core[nb]:
                deg[nb] -= 1
                if deg[nb] <= 1:
                    in_core[nb] = False
                    peel_q.append(nb)

    core_nodes = [w for w in range(n_c) if in_core[w]]

    # Step 2: Pure tree case (|K| == 0, including |C| == 1 and |C| == 2)
    if not core_nodes:
        diam_local = tree_diameter_2bfs(adj_comp)
        t1_len = len(diam_local)
        return {
            "adj_comp": adj_comp,
            "is_tree": True,
            "core_nodes": [],
            "type1_chain_local": diam_local,
            "type1_opt": t1_len,
            "core_arm1": [],
            "core_arm_chains": [],
            "B_arm": 0,
            "B_prune": t1_len,
            "bip_ceiling": bip_ceiling,
        }

    if len(core_nodes) < 3:
        raise RuntimeError(f"Invalid simple-graph 2-core of size {len(core_nodes)} < 3")

    # Step 3: Non-empty 2-core (|K| >= 3).
    # Root the forest C \ K outward from K so each w in C \ K has a unique parent toward K.
    visited = in_core[:]
    parent_toward_k = [-1] * n_c
    forest_bfs_order = []
    rq = deque(core_nodes)
    while rq:
        x = rq.popleft()
        for y in adj_comp[x]:
            if not visited[y]:
                visited[y] = True
                parent_toward_k[y] = x
                forest_bfs_order.append(y)
                rq.append(y)

    if len(core_nodes) + len(forest_bfs_order) != n_c:
        raise RuntimeError("Component disconnected during pendant-forest rooting")

    # Fresh bottom-up DP over C \ K tracking top-2 downward child branches at EVERY w in C
    best1_h = [0] * n_c
    best1_c = [-1] * n_c
    best2_h = [0] * n_c
    best2_c = [-1] * n_c

    for w in reversed(forest_bfs_order):
        p = parent_toward_k[w]
        cand_h = 1 + best1_h[w]
        if cand_h > best1_h[p]:
            best2_h[p] = best1_h[p]
            best2_c[p] = best1_c[p]
            best1_h[p] = cand_h
            best1_c[p] = w
        elif cand_h > best2_h[p]:
            best2_h[p] = cand_h
            best2_c[p] = w

    def reconstruct_downward(first_child: int) -> list[int]:
        out = []
        cur = first_child
        while cur != -1:
            out.append(cur)
            cur = best1_c[cur]
        return out

    # Exact Type I optimum across EVERY w in C \ K AND EVERY u in K
    best_w = 0
    type1_opt = 0
    for w in range(n_c):
        val = 1 + best1_h[w] + best2_h[w]
        if val > type1_opt:
            type1_opt = val
            best_w = w

    left_branch = reconstruct_downward(best1_c[best_w])
    right_branch = reconstruct_downward(best2_c[best_w])
    if len(left_branch) != best1_h[best_w] or len(right_branch) != best2_h[best_w]:
        raise RuntimeError("Pendant branch reconstruction length mismatch")

    type1_chain_local = list(reversed(left_branch)) + [best_w] + right_branch
    if len(type1_chain_local) != type1_opt or len(set(type1_chain_local)) != type1_opt:
        raise RuntimeError("Invalid Type I witness chain reconstruction")

    core_arm1 = [best1_h[u] for u in core_nodes]
    core_arm_chains = [reconstruct_downward(best1_c[u]) for u in core_nodes]

    sorted_arms = sorted(core_arm1, reverse=True)
    b_arm = len(core_nodes) + sorted_arms[0] + sorted_arms[1]
    b_prune = min(bip_ceiling, max(type1_opt, b_arm))

    return {
        "adj_comp": adj_comp,
        "is_tree": False,
        "core_nodes": core_nodes,
        "type1_chain_local": type1_chain_local,
        "type1_opt": type1_opt,
        "core_arm1": core_arm1,
        "core_arm_chains": core_arm_chains,
        "B_arm": b_arm,
        "B_prune": b_prune,
        "bip_ceiling": bip_ceiling,
    }


def verify_local_simple_path(chain_local: list[int], adj_comp: list[list[int]]):
    """Verifies uniqueness and adjacency of a local vertex chain in `adj_comp`."""
    if len(set(chain_local)) != len(chain_local):
        raise ValueError("Duplicate vertices in reconstructed local path")
    adj_sets = [set(nb) for nb in adj_comp]
    for a, b in zip(chain_local, chain_local[1:]):
        if b not in adj_sets[a]:
            raise ValueError(f"Non-adjacent step {a} -> {b} in reconstructed local path")


# ==============================================================================
# 2. SPARSE HiGHS LAZY-SUBTOUR MILP ON THE 2-CORE
# ==============================================================================
def solve_component_milp(
    comp: list[int],
    primes: list[int] | None,
    full_adj: list[list[int]],
    time_limit_s: float = 300.0,
    pre_red: dict | None = None,
) -> dict:
    """
    Solves longest simple path on connected component `comp` via exact 2-core reduction
    and sparse HiGHS lazy-subtour MILP (`scipy.optimize.milp` + `scipy.sparse.csc_matrix`).
    """
    t0 = time.perf_counter()
    red = pre_red if pre_red is not None else reduce_component_to_2core(comp, primes, full_adj)
    adj_comp = red["adj_comp"]

    if red["is_tree"]:
        chain_local = red["type1_chain_local"]
        verify_local_simple_path(chain_local, adj_comp)
        orig_chain = [comp[i] for i in chain_local]
        return {
            "chain": orig_chain,
            "opt_or_best": len(orig_chain),
            "upper_bound": len(orig_chain),
            "exact": True,
            "status": "OPTIMAL_TREE",
            "lazy_rounds": 0,
            "core_vertices": 0,
            "core_edges": 0,
            "type1_opt": red["type1_opt"],
            "type2_best": 0,
            "B_prune": red["B_prune"],
            "bip_ceiling": red["bip_ceiling"],
            "wall_time_s": time.perf_counter() - t0,
        }

    core_nodes = red["core_nodes"]
    core_arm1 = red["core_arm1"]
    core_arm_chains = red["core_arm_chains"]
    type1_chain_local = red["type1_chain_local"]
    type1_opt = red["type1_opt"]
    b_prune = red["B_prune"]

    m = len(core_nodes)
    core_map = {u_loc: idx for idx, u_loc in enumerate(core_nodes)}

    core_edges: list[tuple[int, int]] = []
    core_inc: list[list[tuple[int, int]]] = [[] for _ in range(m)]
    for u_idx, u_loc in enumerate(core_nodes):
        for v_loc in adj_comp[u_loc]:
            v_idx = core_map.get(v_loc)
            if v_idx is not None and u_idx < v_idx:
                e_id = len(core_edges)
                core_edges.append((u_idx, v_idx))
                core_inc[u_idx].append((v_idx, e_id))
                core_inc[v_idx].append((u_idx, e_id))

    p_edges = len(core_edges)
    n_vars = 2 * m + p_edges
    c = np.zeros(n_vars, dtype=np.float64)
    c[0:m] = -1.0
    c[m : 2 * m] = -np.asarray(core_arm1, dtype=np.float64)

    integrality = np.ones(n_vars, dtype=np.int8)
    var_bounds = Bounds(np.zeros(n_vars, dtype=np.float64), np.ones(n_vars, dtype=np.float64))

    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    lbs: list[float] = []
    ubs: list[float] = []

    # Row 0: sum_{u in K} end_u == 2
    for u in range(m):
        rows.append(0)
        cols.append(m + u)
        vals.append(1.0)
    lbs.append(2.0)
    ubs.append(2.0)
    n_rows = 1

    # Rows 1..m: end_u - y_u <= 0
    for u in range(m):
        rows.append(n_rows)
        cols.append(m + u)
        vals.append(1.0)
        rows.append(n_rows)
        cols.append(u)
        vals.append(-1.0)
        lbs.append(-np.inf)
        ubs.append(0.0)
        n_rows += 1

    # Rows m+1..2m: sum_{e incident u} x_e - 2*y_u + end_u == 0
    for u in range(m):
        for _, e_id in core_inc[u]:
            rows.append(n_rows)
            cols.append(2 * m + e_id)
            vals.append(1.0)
        rows.append(n_rows)
        cols.append(u)
        vals.append(-2.0)
        rows.append(n_rows)
        cols.append(m + u)
        vals.append(1.0)
        lbs.append(0.0)
        ubs.append(0.0)
        n_rows += 1

    deadline = t0 + time_limit_s
    lazy_rounds = 0
    best_valid_local_chain = type1_chain_local
    best_type2_len = 0
    tightest_dual_ub = b_prune

    while True:
        remaining_s = deadline - time.perf_counter()
        if remaining_s <= 0.0:
            return {
                "chain": [comp[i] for i in best_valid_local_chain],
                "opt_or_best": len(best_valid_local_chain),
                "upper_bound": tightest_dual_ub,
                "exact": False,
                "status": "TIME_LIMIT",
                "lazy_rounds": lazy_rounds,
                "core_vertices": m,
                "core_edges": p_edges,
                "type1_opt": type1_opt,
                "type2_best": best_type2_len,
                "B_prune": b_prune,
                "bip_ceiling": red["bip_ceiling"],
                "wall_time_s": time.perf_counter() - t0,
            }

        lazy_rounds += 1
        A_csc = coo_matrix(
            (np.asarray(vals, dtype=np.float64), (np.asarray(rows, dtype=np.int32), np.asarray(cols, dtype=np.int32))),
            shape=(n_rows, n_vars),
        ).tocsc()
        constraint = LinearConstraint(
            A_csc,
            np.asarray(lbs, dtype=np.float64),
            np.asarray(ubs, dtype=np.float64),
        )

        res = milp(
            c=c,
            integrality=integrality,
            bounds=var_bounds,
            constraints=constraint,
            options={
                "mip_rel_gap": 0.0,
                "time_limit": float(remaining_s),
                "disp": False,
            },
        )

        if res.status == 2:
            raise RuntimeError("MILP infeasible -- solver/cut bug")

        if getattr(res, "mip_dual_bound", None) is not None and math.isfinite(res.mip_dual_bound):
            type2_dual = int(math.floor(-float(res.mip_dual_bound) + 1e-6))
            cand_ub = min(b_prune, max(type1_opt, type2_dual))
            if cand_ub < tightest_dual_ub:
                tightest_dual_ub = cand_ub

        if res.status != 0:
            return {
                "chain": [comp[i] for i in best_valid_local_chain],
                "opt_or_best": len(best_valid_local_chain),
                "upper_bound": tightest_dual_ub,
                "exact": False,
                "status": "TIME_LIMIT" if res.status == 1 else f"STATUS_{res.status}",
                "lazy_rounds": lazy_rounds,
                "core_vertices": m,
                "core_edges": p_edges,
                "type1_opt": type1_opt,
                "type2_best": best_type2_len,
                "B_prune": b_prune,
                "bip_ceiling": red["bip_ceiling"],
                "wall_time_s": time.perf_counter() - t0,
            }

        sol = res.x
        if sol is None:
            raise RuntimeError("HiGHS returned status 0 without solution vector res.x")

        active_y = [u for u in range(m) if sol[u] > 0.5]
        active_ends = [u for u in range(m) if sol[m + u] > 0.5]
        if len(active_ends) != 2:
            raise RuntimeError(f"Expected 2 active endpoints, got {len(active_ends)}")
        end_set = set(active_ends)

        active_adj = [[] for _ in range(m)]
        for e_id, (u, v) in enumerate(core_edges):
            if sol[2 * m + e_id] > 0.5:
                active_adj[u].append(v)
                active_adj[v].append(u)

        vis = [False] * m
        pure_cycles: list[list[int]] = []
        path_comp: list[int] = []

        for u in active_y:
            if not vis[u]:
                vis[u] = True
                q = deque([u])
                comp_s = []
                has_end = False
                while q:
                    cur = q.popleft()
                    comp_s.append(cur)
                    if cur in end_set:
                        has_end = True
                    for nxt in active_adj[cur]:
                        if not vis[nxt]:
                            vis[nxt] = True
                            q.append(nxt)
                if has_end:
                    path_comp = comp_s
                else:
                    pure_cycles.append(comp_s)

        if pure_cycles:
            for s_nodes in pure_cycles:
                s_set = set(s_nodes)
                s_edges = [
                    e_id
                    for u in s_nodes
                    for (v, e_id) in core_inc[u]
                    if u < v and v in s_set
                ]
                if len(s_edges) < len(s_nodes):
                    raise RuntimeError("Pure cycle component has fewer induced edges than vertices")
                for e_id in s_edges:
                    rows.append(n_rows)
                    cols.append(2 * m + e_id)
                    vals.append(1.0)
                lbs.append(-np.inf)
                ubs.append(float(len(s_nodes) - 1))
                n_rows += 1
            continue

        u_start, u_end = active_ends[0], active_ends[1]
        core_walk = [u_start]
        prev = -1
        cur = u_start
        while cur != u_end:
            nxts = [w for w in active_adj[cur] if w != prev]
            if len(nxts) != 1:
                raise ValueError(
                    f"Broken degree condition while walking active core path at {cur}: neighbors={nxts}"
                )
            prev, cur = cur, nxts[0]
            core_walk.append(cur)

        if len(core_walk) != len(path_comp):
            raise ValueError("Core walk length does not match active path component size")

        core_walk_loc = [core_nodes[idx] for idx in core_walk]
        left_arm = core_arm_chains[u_start]
        right_arm = core_arm_chains[u_end]
        type2_chain_local = list(reversed(left_arm)) + core_walk_loc + right_arm

        if abs(len(type2_chain_local) - (-float(res.fun))) > 1e-5:
            raise ValueError(
                f"Reconstructed Type II chain length {len(type2_chain_local)} != HiGHS -fun {-float(res.fun):.6f}"
            )
        verify_local_simple_path(type2_chain_local, adj_comp)

        best_type2_len = len(type2_chain_local)
        if best_type2_len >= type1_opt:
            best_valid_local_chain = type2_chain_local
        else:
            best_valid_local_chain = type1_chain_local

        verify_local_simple_path(best_valid_local_chain, adj_comp)
        orig_chain = [comp[i] for i in best_valid_local_chain]
        return {
            "chain": orig_chain,
            "opt_or_best": len(orig_chain),
            "upper_bound": len(orig_chain),
            "exact": True,
            "status": "OPTIMAL",
            "lazy_rounds": lazy_rounds,
            "core_vertices": m,
            "core_edges": p_edges,
            "type1_opt": type1_opt,
            "type2_best": best_type2_len,
            "B_prune": b_prune,
            "bip_ceiling": red["bip_ceiling"],
            "wall_time_s": time.perf_counter() - t0,
        }


# ==============================================================================
# 3. INDEPENDENT 2-CORE CP-SAT CROSS-CHECK ENGINE
# ==============================================================================
def check_bipartite_2coloring(m: int, adj_k: list[list[int]]) -> tuple[bool, list[int], list[int]]:
    """Checks by BFS whether the 2-core K is bipartite, returning (is_bip, C0, C1)."""
    color = [-1] * m
    c0: list[int] = []
    c1: list[int] = []
    for start in range(m):
        if color[start] != -1:
            continue
        color[start] = 0
        c0.append(start)
        q = deque([start])
        while q:
            u = q.popleft()
            next_col = 1 - color[u]
            for v in adj_k[u]:
                if color[v] == -1:
                    color[v] = next_col
                    if next_col == 0:
                        c0.append(v)
                    else:
                        c1.append(v)
                    q.append(v)
                elif color[v] == color[u]:
                    return False, [], []
    return True, c0, c1


def solve_component_2core_cpsat(
    comp: list[int],
    primes: list[int] | None,
    full_adj: list[list[int]],
    time_limit_s: float = 180.0,
    num_workers: int = 8,
    pre_red: dict | None = None,
) -> dict:
    """
    Independent 2-core OR-Tools CP-SAT `AddCircuit` solver for cross-checking HiGHS MILP.
    Posts NO unhinted global_best cutoff and adds the parity cut ONLY if K is 2-colorable.
    """
    t0 = time.perf_counter()
    red = pre_red if pre_red is not None else reduce_component_to_2core(comp, primes, full_adj)
    adj_comp = red["adj_comp"]

    if red["is_tree"]:
        chain_local = red["type1_chain_local"]
        verify_local_simple_path(chain_local, adj_comp)
        orig_chain = [comp[i] for i in chain_local]
        val_f = float(len(orig_chain))
        return {
            "chain": orig_chain,
            "opt_or_best": len(orig_chain),
            "upper_bound": len(orig_chain),
            "objective_value": val_f,
            "best_objective_bound": val_f,
            "exact": True,
            "status": "OPTIMAL_TREE",
            "wall_time_s": time.perf_counter() - t0,
        }

    core_nodes = red["core_nodes"]
    core_arm1 = red["core_arm1"]
    core_arm_chains = red["core_arm_chains"]
    type1_chain_local = red["type1_chain_local"]
    type1_opt = red["type1_opt"]
    b_prune = red["B_prune"]

    m = len(core_nodes)
    core_map = {u_loc: idx for idx, u_loc in enumerate(core_nodes)}
    adj_k = [[] for _ in range(m)]
    for u_idx, u_loc in enumerate(core_nodes):
        for v_loc in adj_comp[u_loc]:
            v_idx = core_map.get(v_loc)
            if v_idx is not None:
                adj_k[u_idx].append(v_idx)

    model = cp_model.CpModel()
    D = m
    s = [model.NewBoolVar(f"s_{u}") for u in range(m)]
    e = [model.NewBoolVar(f"e_{u}") for u in range(m)]
    skip = [model.NewBoolVar(f"skip_{u}") for u in range(m)]

    x = {}
    arcs = []
    for u in range(m):
        arcs.append((D, u, s[u]))
        arcs.append((u, D, e[u]))
        arcs.append((u, u, skip[u]))
        model.Add(s[u] + e[u] <= 1)
        for v in adj_k[u]:
            var = model.NewBoolVar(f"x_{u}_{v}")
            x[(u, v)] = var
            arcs.append((u, v, var))

    model.AddCircuit(arcs)

    for u in range(m):
        for v in adj_k[u]:
            if u < v:
                model.Add(x[(u, v)] + x[(v, u)] <= 1)

    model.Add(sum(u * s[u] for u in range(m)) <= sum(u * e[u] for u in range(m)))

    is_bip, c0, c1 = check_bipartite_2coloring(m, adj_k)
    if is_bip:
        used_0 = len(c0) - sum(skip[u] for u in c0)
        used_1 = len(c1) - sum(skip[u] for u in c1)
        model.Add(used_0 - used_1 == sum(s[u] + e[u] for u in c0) - 1)

    core_used = m - sum(skip[u] for u in range(m))
    total_type2_obj = core_used + sum(core_arm1[u] * (s[u] + e[u]) for u in range(m))
    model.Maximize(total_type2_obj)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit_s
    solver.parameters.num_search_workers = num_workers

    status = solver.Solve(model)
    if status == cp_model.INFEASIBLE:
        raise RuntimeError("2-Core CP-SAT returned INFEASIBLE on connected 2-core")

    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        raw_obj_val = float(solver.ObjectiveValue())
        raw_obj_bnd = float(solver.BestObjectiveBound())

        u_start = next(u for u in range(m) if solver.Value(s[u]) == 1)
        core_walk = [u_start]
        cur = u_start
        while solver.Value(e[cur]) == 0:
            cur = next(v for v in adj_k[cur] if solver.Value(x[(cur, v)]) == 1)
            core_walk.append(cur)
        u_end = core_walk[-1]

        core_walk_loc = [core_nodes[idx] for idx in core_walk]
        type2_chain_local = (
            list(reversed(core_arm_chains[u_start]))
            + core_walk_loc
            + core_arm_chains[u_end]
        )

        # WARN 4: Explicit CP-SAT Type II witness length verification against solver.ObjectiveValue()
        if int(round(raw_obj_val)) != len(type2_chain_local):
            raise ValueError(
                f"CP-SAT reconstructed Type II chain length {len(type2_chain_local)} != "
                f"round(ObjectiveValue) {int(round(raw_obj_val))} (raw={raw_obj_val:.6f})"
            )
        verify_local_simple_path(type2_chain_local, adj_comp)

        best_local = type2_chain_local if len(type2_chain_local) >= type1_opt else type1_chain_local
        expected_combined = max(type1_opt, int(round(raw_obj_val)))
        if len(best_local) != expected_combined:
            raise ValueError(
                f"CP-SAT combined chain length {len(best_local)} != max(type1_opt, TypeII) = {expected_combined}"
            )
        verify_local_simple_path(best_local, adj_comp)
        orig_chain = [comp[i] for i in best_local]

        if status == cp_model.OPTIMAL:
            return {
                "chain": orig_chain,
                "opt_or_best": len(orig_chain),
                "upper_bound": len(orig_chain),
                "objective_value": raw_obj_val,
                "best_objective_bound": raw_obj_bnd,
                "exact": True,
                "status": "OPTIMAL",
                "wall_time_s": time.perf_counter() - t0,
            }

        dual_t2 = int(math.floor(raw_obj_bnd + 1e-6))
        eff_ub = min(b_prune, max(type1_opt, dual_t2))
        is_ex = len(orig_chain) >= eff_ub
        return {
            "chain": orig_chain,
            "opt_or_best": len(orig_chain),
            "upper_bound": len(orig_chain) if is_ex else eff_ub,
            "objective_value": raw_obj_val,
            "best_objective_bound": raw_obj_bnd,
            "exact": is_ex,
            "status": "OPTIMAL" if is_ex else "FEASIBLE",
            "wall_time_s": time.perf_counter() - t0,
        }

    return {
        "chain": [comp[i] for i in type1_chain_local],
        "opt_or_best": type1_opt,
        "upper_bound": b_prune,
        "objective_value": None,
        "best_objective_bound": None,
        "exact": False,
        "status": "UNKNOWN",
        "wall_time_s": time.perf_counter() - t0,
    }


# ==============================================================================
# 4. BUILT-IN ADVERSARIAL UNIT TESTS (--self-test)
# ==============================================================================
def exact_bruteforce_longest_path(adj: list[list[int]]) -> int:
    n = len(adj)
    if n == 0:
        return 0
    best = 1

    def dfs(u: int, vis: int, length: int):
        nonlocal best
        if length > best:
            best = length
        for v in adj[u]:
            if not (vis & (1 << v)):
                dfs(v, vis | (1 << v), length + 1)

    for s in range(n):
        dfs(s, 1 << s, 1)
    return best


def add_undirected_edge(adj: list[list[int]], u: int, v: int):
    adj[u].append(v)
    adj[v].append(u)


def run_adversarial_self_tests():
    print("\n=== RUNNING PHASE 3 ADVERSARIAL SELF-TESTS ===", flush=True)

    # Test 1: Fable's 15-vertex Type I pendant-tree trap -> exact = 11
    adj_t1 = [[] for _ in range(15)]
    for u, v in [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4)]:
        add_undirected_edge(adj_t1, u, v)
    for u, v in [(4, 5), (5, 6), (6, 7), (7, 8), (8, 9)]:
        add_undirected_edge(adj_t1, u, v)
    for u, v in [(4, 10), (10, 11), (11, 12), (12, 13), (13, 14)]:
        add_undirected_edge(adj_t1, u, v)

    r1 = solve_component_milp(list(range(15)), None, adj_t1, time_limit_s=30.0)
    c1 = solve_component_2core_cpsat(list(range(15)), None, adj_t1, time_limit_s=30.0, num_workers=2)
    verify_local_simple_path(r1["chain"], adj_t1)
    if not (r1["exact"] and r1["opt_or_best"] == 11 and len(r1["chain"]) == 11 and r1["type2_best"] == 10):
        raise RuntimeError(f"Test 1 FAILED (MILP): {r1}")
    if not (c1["exact"] and c1["opt_or_best"] == 11):
        raise RuntimeError(f"Test 1 FAILED (2-Core CP-SAT): {c1}")
    print("  [PASS] Test 1 (Fable 15-vertex Type I pendant trap): MILP=11, 2-Core CP-SAT=11 (Type II=10 beaten by Type I=11)", flush=True)

    # Test 2: Fable's 25-vertex hub + C10 + C10 + C4 lazy-subtour trap -> exact = 21
    adj_t2 = [[] for _ in range(25)]
    for base, length in [(1, 10), (11, 10), (21, 4)]:
        add_undirected_edge(adj_t2, 0, base)
        for i in range(length):
            u = base + i
            v = base + ((i + 1) % length)
            add_undirected_edge(adj_t2, u, v)

    r2 = solve_component_milp(list(range(25)), None, adj_t2, time_limit_s=30.0)
    c2 = solve_component_2core_cpsat(list(range(25)), None, adj_t2, time_limit_s=30.0, num_workers=2)
    verify_local_simple_path(r2["chain"], adj_t2)
    if not (r2["exact"] and r2["opt_or_best"] == 21 and len(r2["chain"]) == 21 and r2["lazy_rounds"] >= 2):
        raise RuntimeError(f"Test 2 FAILED (MILP): {r2}")
    if not (c2["exact"] and c2["opt_or_best"] == 21):
        raise RuntimeError(f"Test 2 FAILED (2-Core CP-SAT): {c2}")
    print(
        f"  [PASS] Test 2 (Fable 25-vertex hub+C10+C10+C4 subtour trap): MILP=21 (lazy_rounds={r2['lazy_rounds']}), 2-Core CP-SAT=21",
        flush=True,
    )

    # Test 3: Singleton, 2-node edge, and bicenter tree
    adj_1 = [[]]
    adj_2 = [[1], [0]]
    adj_bicenter = [[] for _ in range(8)]
    for u, v in [(0, 1), (0, 2), (0, 3), (3, 5), (1, 6), (6, 7), (1, 4)]:
        add_undirected_edge(adj_bicenter, u, v)

    for name, g in [("1-node", adj_1), ("2-node", adj_2), ("8-node bicenter tree", adj_bicenter)]:
        bf = exact_bruteforce_longest_path(g)
        rm = solve_component_milp(list(range(len(g))), None, g, time_limit_s=10.0)
        rc = solve_component_2core_cpsat(list(range(len(g))), None, g, time_limit_s=10.0, num_workers=2)
        verify_local_simple_path(rm["chain"], g)
        if not (rm["exact"] and rm["opt_or_best"] == bf and rc["exact"] and rc["opt_or_best"] == bf):
            raise RuntimeError(f"Test 3 FAILED on {name}: bf={bf}, milp={rm}, cpsat={rc}")
    print("  [PASS] Test 3 (1-node, 2-node, and bicenter tree): exact match with brute-force DFS", flush=True)

    # Test 4: 100 random connected graphs (1 <= |V| <= 10)
    rng = random.Random(20261205)
    for trial in range(100):
        n = rng.randint(1, 10)
        adj_r = [[] for _ in range(n)]
        for v in range(1, n):
            p = rng.randrange(0, v)
            add_undirected_edge(adj_r, p, v)
        p_extra = rng.uniform(0.0, 0.45)
        for u in range(n):
            for v in range(u + 1, n):
                if v not in adj_r[u] and rng.random() < p_extra:
                    add_undirected_edge(adj_r, u, v)

        bf = exact_bruteforce_longest_path(adj_r)
        rm = solve_component_milp(list(range(n)), None, adj_r, time_limit_s=15.0)
        rc = solve_component_2core_cpsat(list(range(n)), None, adj_r, time_limit_s=15.0, num_workers=2)
        verify_local_simple_path(rm["chain"], adj_r)
        verify_local_simple_path(rc["chain"], adj_r)
        if not (rm["exact"] and rm["opt_or_best"] == bf and rc["exact"] and rc["opt_or_best"] == bf):
            raise RuntimeError(
                f"Test 4 FAILED at trial {trial} (n={n}): bf={bf}, milp={rm['opt_or_best']}, cpsat={rc['opt_or_best']}"
            )
    print("  [PASS] Test 4 (100 random connected graphs, |V|<=10): 0 mismatches across Brute-Force, HiGHS MILP, and 2-Core CP-SAT!", flush=True)


# ==============================================================================
# 5. DYNAMIC WITNESS EXPORT & STANDALONE ZERO-SHARED-CODE READ-BACK VERIFIER
# ==============================================================================
def _standalone_is_prime_trial(n: int) -> bool:
    """100% standalone deterministic primality test via odd trial division (zero sieve imports)."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    limit = math.isqrt(n)
    d = 3
    while d <= limit:
        if n % d == 0:
            return False
        d += 2
    return True


def readback_verify_witness_txt(txt_path: str, expected_seq: list[int] | None = None) -> list[int]:
    """
    WARN 5: Completely standalone witness file read-back verifier using deterministic
    trial division and explicit `ValueError` guards (never disabled under `python -O`,
    and using zero helpers from `prime_hypercube_dfs.py`).
    """
    parsed_counts: dict[int, int] = {}
    header_seq: list[int] | None = None
    total_verified_primes = 0

    with open(txt_path, "r", encoding="utf-8") as f:
        for line_no, raw_line in enumerate(f, 1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith("#"):
                if ") =" in line and line.startswith("# a(1.."):
                    rhs_hdr = line.split("=", 1)[1].strip()
                    header_seq = [int(tok.strip()) for tok in rhs_hdr.split(",") if tok.strip()]
                continue

            if ":" not in line:
                raise ValueError(f"{txt_path}:{line_no}: Missing ':' separator")
            k_part, rhs = line.split(":", 1)
            k = int(k_part.strip())
            rhs = rhs.strip()
            if k in parsed_counts:
                raise ValueError(f"{txt_path}:{line_no}: Duplicate entry for k={k}")

            if k == 1:
                if rhs != "(empty, no 1-bit primes)":
                    raise ValueError(f"{txt_path}:{line_no}: Unexpected k=1 witness text: {rhs}")
                parsed_counts[1] = 0
                continue

            if k < 2:
                raise ValueError(f"{txt_path}:{line_no}: Invalid bit-width k={k}")

            chain = [int(tok.strip()) for tok in rhs.split(",") if tok.strip()]
            if not chain:
                raise ValueError(f"{txt_path}:{line_no}: Empty chain at k={k}")
            if len(set(chain)) != len(chain):
                raise ValueError(f"{txt_path}:{line_no}: Duplicate primes in witness chain at k={k}")

            lo = 1 << (k - 1)
            hi = (1 << k) - 1
            for p in chain:
                if not (lo <= p <= hi and p.bit_length() == k):
                    raise ValueError(
                        f"{txt_path}:{line_no}: Prime {p} out of strict {k}-bit range [{lo}, {hi}]"
                    )
                if not _standalone_is_prime_trial(p):
                    raise ValueError(f"{txt_path}:{line_no}: Composite integer {p} in witness at k={k}")

            for a, b in zip(chain, chain[1:]):
                xor = a ^ b
                if not (xor > 0 and (xor & (xor - 1)) == 0):
                    raise ValueError(
                        f"{txt_path}:{line_no}: Non-Hamming-1 step {a} -> {b} (xor={xor}) at k={k}"
                    )

            parsed_counts[k] = len(chain)
            total_verified_primes += len(chain)

    if not parsed_counts:
        raise ValueError(f"{txt_path}: Witness file contained no k entries")

    k_max_found = max(parsed_counts.keys())
    for k in range(1, k_max_found + 1):
        if k not in parsed_counts:
            raise ValueError(f"{txt_path}: Missing witness row for k={k}")

    got_seq = [parsed_counts[k] for k in range(1, k_max_found + 1)]
    if header_seq is not None and got_seq != header_seq:
        raise ValueError(f"{txt_path}: Header sequence {header_seq} != parsed row lengths {got_seq}")
    if expected_seq is not None and got_seq != expected_seq:
        raise ValueError(f"{txt_path}: Expected sequence {expected_seq} != parsed {got_seq}")

    print(
        f"READ-BACK VERIFIED (standalone trial division): {txt_path} parsed cleanly for k=1..{k_max_found} "
        f"(all {total_verified_primes:,d} primes, bit-widths, uniqueness, and Hamming-1 steps verified).",
        flush=True,
    )
    return got_seq


def export_and_verify_witness_txt(json_log: dict, k_max: int, out_txt: str | None = None) -> str:
    """WARN 6: Dynamically exports and standalone-verifies strict k = 1..k_max witness chains."""
    target_txt = out_txt if out_txt is not None else f"witnesses_strict_k1_{k_max}.txt"
    for k in range(2, k_max + 1):
        if str(k) not in json_log:
            raise ValueError(f"Cannot export witnesses up to k={k_max}: missing k={k} in json_log")
        if not json_log[str(k)]["exact"]:
            raise ValueError(f"Cannot export uncertified chain at k={k}")

    seq_vals = [0] + [json_log[str(k)]["record_primes"] for k in range(2, k_max + 1)]
    lines = [
        "# BitZeta — Certified Exact Longest Simple Paths in the Strict k-Bit Prime Hypercube",
        "# Graph G_k: vertices are primes p in [2^(k-1), 2^k - 1]; edges connect p, q with popcount(p ^ q) == 1.",
        f"# Sequence a(k) for k = 1..{k_max} (vertex counts, companion to geodesic shortest-path OEIS A353738):",
        f"# a(1..{k_max}) = {', '.join(map(str, seq_vals))}",
        "# Format: `k: p_1, p_2, ..., p_{a(k)}`",
        "",
        "1: (empty, no 1-bit primes)",
    ]
    for k in range(2, k_max + 1):
        chain_str = ", ".join(map(str, json_log[str(k)]["chain"]))
        lines.append(f"{k}: {chain_str}")

    with open(target_txt, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")

    readback_verify_witness_txt(target_txt, expected_seq=seq_vals)
    return target_txt


# ==============================================================================
# 6. CAMPAIGN & CROSS-CHECK RUNNERS
# ==============================================================================
def run_milp_campaign(
    k_min: int = 2,
    k_max: int = 19,
    strict: bool = True,
    time_limit_s: float = 300.0,
    crosscheck_cpsat: bool = False,
    cpsat_time_limit_s: float = 180.0,
    cpsat_workers: int = 8,
    save_json: bool = True,
):
    scipy_ver = getattr(scipy, "__version__", "unknown")
    ortools_ver = getattr(ortools, "__version__", "unknown")
    mode_label = "STRICT (2^(k-1) <= p < 2^k)" if strict else "CUMULATIVE (2 <= p < 2^k)"
    out_json = "bitzeta_milp_strict.json" if strict else "bitzeta_milp_cumulative.json"

    print(
        f"\n=== BITZETA PHASE 3 2-CORE HiGHS MILP CERTIFIER | {mode_label} | SciPy {scipy_ver} ===",
        flush=True,
    )
    is_prime = sieve_of_eratosthenes(1 << k_max)

    header = (
        f"{'k':>2} | {'Primes':>6} | {'MaxComp':>7} | {'|K_win|':>7} | {'TypeI':>5} | "
        f"{'Record':>6} | {'UpperBnd':>8} | {'Lazy':>4} | {'Status':>9} | {'Time':>7}"
    )
    print("-" * len(header), flush=True)
    print(header, flush=True)
    print("-" * len(header), flush=True)

    # WARN 2: Start completely fresh when k_min == 2 (never carrying stale cross-check blocks);
    # when k_min > 2 (partial slice run), load existing JSON only for untouched k < k_min.
    json_log = {}
    if save_json and k_min > 2 and os.path.exists(out_json):
        with open(out_json, "r", encoding="utf-8") as f:
            json_log = json.load(f)

    for k in range(k_min, k_max + 1):
        t_k = time.perf_counter()
        primes, adj = build_k_bit_graph(k, is_prime, strict=strict)
        components = find_connected_components(len(primes), adj)

        comp_records = []
        for comp in components:
            red = reduce_component_to_2core(comp, primes, adj)
            comp_records.append((red["B_prune"], len(comp), comp, red))

        comp_records.sort(key=lambda item: (item[0], item[1]), reverse=True)

        max_comp_size = max((len(c) for c in components), default=0)
        bip_ceiling_global = max((item[3]["bip_ceiling"] for item in comp_records), default=0)
        pruning_b_global = max((item[0] for item in comp_records), default=0)

        best_chain: list[int] = []
        best_meta: dict | None = None
        max_open_ub = 0
        total_lazy_rounds = 0
        solved_components_detail = []

        for b_c, c_len, comp, red in comp_records:
            if b_c <= len(best_chain):
                break

            res_c = solve_component_milp(
                comp,
                primes,
                adj,
                time_limit_s=time_limit_s,
                pre_red=red,
            )
            prime_chain_c = [primes[idx] for idx in res_c["chain"]]
            verify_chain(prime_chain_c, k, is_prime, strict=strict)
            total_lazy_rounds += res_c["lazy_rounds"]

            t_sec = hartley_t_sector(primes[comp[0]]) if (strict and k >= 3 and comp) else None
            comp_info = {
                "comp_vertices": c_len,
                "hartley_t": t_sec,
                "core_vertices": res_c["core_vertices"],
                "core_edges": res_c["core_edges"],
                "B_prune": b_c,
                "type1_opt": res_c["type1_opt"],
                "type2_best": res_c["type2_best"],
                "opt_or_best": res_c["opt_or_best"],
                "upper_bound": res_c["upper_bound"],
                "exact": res_c["exact"],
                "lazy_rounds": res_c["lazy_rounds"],
                "wall_time_s": round(res_c["wall_time_s"], 4),
            }
            solved_components_detail.append(comp_info)

            if len(prime_chain_c) > len(best_chain):
                best_chain = prime_chain_c
                best_meta = res_c

            if not res_c["exact"] and res_c["upper_bound"] > max_open_ub:
                max_open_ub = res_c["upper_bound"]

        global_exact = len(best_chain) >= max_open_ub
        global_ub = len(best_chain) if global_exact else max_open_ub
        verify_chain(best_chain, k, is_prime, strict=strict)

        dt_k = time.perf_counter() - t_k
        n_primes = len(best_chain)
        n_steps = max(0, n_primes - 1)
        win_core = best_meta["core_vertices"] if best_meta else 0
        win_t1 = best_meta["type1_opt"] if best_meta else 0
        win_lazy = best_meta["lazy_rounds"] if best_meta else 0
        status_str = "EXACT" if global_exact else "LOWER BND"

        print(
            f"{k:>2} | {len(primes):>6} | {max_comp_size:>7} | {win_core:>7} | {win_t1:>5} | "
            f"{n_primes:>6} | {global_ub:>8} | {win_lazy:>4} | {status_str:>9} | {dt_k:>6.2f}s",
            flush=True,
        )

        if len(solved_components_detail) >= 2 and k >= 12:
            for idx_d, cd in enumerate(solved_components_detail, 1):
                print(
                    f"     -> Comp #{idx_d} (t={cd['hartley_t']}): |C|={cd['comp_vertices']}, "
                    f"|K|={cd['core_vertices']}, TypeI={cd['type1_opt']}, TypeII={cd['type2_best']}, "
                    f"Opt={cd['opt_or_best']} ({'EXACT' if cd['exact'] else 'BND<=' + str(cd['upper_bound'])}), "
                    f"lazy={cd['lazy_rounds']}, time={cd['wall_time_s']:.2f}s",
                    flush=True,
                )

        cpsat_crosscheck_log = None
        if crosscheck_cpsat:
            t_cp = time.perf_counter()
            cp_best_chain: list[int] = []
            cp_max_open = 0
            cp_comp_details = []
            for b_c, c_len, comp, red in comp_records:
                if b_c <= len(cp_best_chain):
                    break
                rcp = solve_component_2core_cpsat(
                    comp,
                    primes,
                    adj,
                    time_limit_s=cpsat_time_limit_s,
                    num_workers=cpsat_workers,
                    pre_red=red,
                )
                cp_prime_chain = [primes[idx] for idx in rcp["chain"]]
                verify_chain(cp_prime_chain, k, is_prime, strict=strict)
                t_sec = hartley_t_sector(primes[comp[0]]) if (strict and k >= 3 and comp) else None

                # WARN 3: Explicitly store raw objective_value and best_objective_bound
                raw_ov = rcp["objective_value"]
                raw_ob = rcp["best_objective_bound"]
                cp_comp_details.append(
                    {
                        "comp_vertices": c_len,
                        "hartley_t": t_sec,
                        "core_vertices": len(red["core_nodes"]),
                        "objective_value": round(raw_ov, 6) if raw_ov is not None else None,
                        "best_objective_bound": round(raw_ob, 6) if raw_ob is not None else None,
                        "opt_or_best": rcp["opt_or_best"],
                        "upper_bound": rcp["upper_bound"],
                        "exact": rcp["exact"],
                        "status": rcp["status"],
                        "wall_time_s": round(rcp["wall_time_s"], 4),
                    }
                )
                if len(cp_prime_chain) > len(cp_best_chain):
                    cp_best_chain = cp_prime_chain
                if not rcp["exact"] and rcp["upper_bound"] > cp_max_open:
                    cp_max_open = rcp["upper_bound"]

            cp_rec = len(cp_best_chain)
            cp_exact = cp_rec >= cp_max_open
            cp_ub = cp_rec if cp_exact else cp_max_open
            dt_cp = time.perf_counter() - t_cp

            # WARN 1: Strict two-way primal/dual cross-solver contradiction guards
            if (
                (global_exact and cp_exact and cp_rec != n_primes)
                or (cp_ub < n_primes)
                or (global_ub < cp_rec)
            ):
                raise RuntimeError(
                    f"CRITICAL CROSS-SOLVER CONTRADICTION at k={k}: "
                    f"MILP=[{n_primes}, {global_ub}] (exact={global_exact}) vs "
                    f"2-Core CP-SAT=[{cp_rec}, {cp_ub}] (exact={cp_exact})"
                )

            cpsat_crosscheck_log = {
                "solver": "2-Core OR-Tools CP-SAT",
                "ortools_version": ortools_ver,
                "workers": cpsat_workers,
                "time_limit_s": cpsat_time_limit_s,
                "milp_record_primes": n_primes,
                "record_primes": cp_rec,
                "upper_bound": cp_ub,
                "exact": cp_exact,
                "wall_time_s": round(dt_cp, 4),
                "components_solved": cp_comp_details,
            }
            print(
                f"     [2-Core CP-SAT k={k}] best={cp_rec}, ub={cp_ub}, "
                f"exact={cp_exact}, time={dt_cp:.2f}s | comps={[(d['comp_vertices'], d['opt_or_best'], d['upper_bound'], d['exact'], d['wall_time_s']) for d in cp_comp_details]}",
                flush=True,
            )

        entry_k = {
            "mode": mode_label,
            "solver": "scipy.optimize.milp (HiGHS)",
            "scipy_version": scipy_ver,
            "status": best_meta["status"] if (best_meta and global_exact) else ("OPTIMAL" if global_exact else "TIME_LIMIT"),
            "exact": global_exact,
            "lazy_rounds": win_lazy,
            "total_lazy_rounds_all_comps": total_lazy_rounds,
            "core_vertices": win_core,
            "type1_opt": win_t1,
            "time_limit_s": time_limit_s,
            "wall_time_s": round(dt_k, 4),
            "total_primes_k": len(primes),
            "bipartite_ceiling": bip_ceiling_global,
            "pruning_bound_B": pruning_b_global,
            "record_primes": n_primes,
            "record_steps": n_steps,
            "upper_bound": global_ub,
            "solved_components": solved_components_detail,
            "chain": best_chain,
        }
        if cpsat_crosscheck_log is not None:
            entry_k["crosscheck_2core_cpsat"] = cpsat_crosscheck_log
        elif k_min > 2 and str(k) in json_log and "crosscheck_2core_cpsat" in json_log[str(k)]:
            prev_cc = json_log[str(k)]["crosscheck_2core_cpsat"]
            if (
                prev_cc.get("milp_record_primes") == n_primes
                and prev_cc.get("upper_bound", -1) >= n_primes
                and global_ub >= prev_cc.get("record_primes", n_primes + 1)
            ):
                entry_k["crosscheck_2core_cpsat"] = prev_cc

        json_log[str(k)] = entry_k
        if save_json:
            with open(out_json, "w", encoding="utf-8") as f:
                json.dump(json_log, f, indent=2)

    print("-" * len(header), flush=True)
    if k_min == 2:
        seq_nodes = [json_log[str(k)]["record_primes"] for k in range(2, k_max + 1)]
        seq_steps = [json_log[str(k)]["record_steps"] for k in range(2, k_max + 1)]
        print(f"Primes (k=2..{k_max}): {', '.join(map(str, seq_nodes))}", flush=True)
        print(f"Steps  (k=2..{k_max}): {', '.join(map(str, seq_steps))}", flush=True)
    if save_json:
        print(f"Certified MILP results saved to: {out_json}", flush=True)

    return json_log


def parse_args():
    parser = argparse.ArgumentParser(
        description="BitZeta Phase 3: Exact 2-Core Pendant-Tree Sparse HiGHS MILP Certifier."
    )
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="Run built-in adversarial unit tests (Tests 1-4) before executing.",
    )
    parser.add_argument(
        "--only-self-test",
        action="store_true",
        help="Exit immediately after passing --self-test.",
    )
    parser.add_argument(
        "--verify-witnesses",
        type=str,
        default=None,
        help="Run standalone trial-division read-back verification on a witness .txt file and exit.",
    )
    parser.add_argument(
        "--mode",
        choices=["strict", "cumulative"],
        default="strict",
        help="Graph mode: 'strict' (2^(k-1) <= p < 2^k) or 'cumulative' (2 <= p < 2^k).",
    )
    parser.add_argument(
        "--k-min",
        type=int,
        default=2,
        help="Starting bit-width k (default: 2).",
    )
    parser.add_argument(
        "--k-max",
        type=int,
        default=19,
        help="Maximum bit-width k to certify (default: 19).",
    )
    parser.add_argument(
        "--time-limit",
        type=float,
        default=300.0,
        help="HiGHS wall-clock time limit in seconds per connected component (default: 300.0).",
    )
    parser.add_argument(
        "--crosscheck-cpsat",
        action="store_true",
        help="Also run independent 2-core OR-Tools CP-SAT cross-check on solved k range.",
    )
    parser.add_argument(
        "--cpsat-time-limit",
        type=float,
        default=180.0,
        help="2-core CP-SAT time limit in seconds per component (default: 180.0).",
    )
    parser.add_argument(
        "--cpsat-workers",
        type=int,
        default=8,
        help="Number of parallel workers for 2-core CP-SAT cross-check (default: 8).",
    )
    parser.add_argument(
        "--export-witnesses",
        type=str,
        default=None,
        help="Optional explicit path for exported strict witness chains (defaults to witnesses_strict_k1_{k_max}.txt on full strict runs).",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    if args.verify_witnesses:
        readback_verify_witness_txt(args.verify_witnesses)
        raise SystemExit(0)

    if args.self_test or args.only_self_test:
        run_adversarial_self_tests()
        if args.only_self_test:
            raise SystemExit(0)

    log = run_milp_campaign(
        k_min=args.k_min,
        k_max=args.k_max,
        strict=(args.mode == "strict"),
        time_limit_s=args.time_limit,
        crosscheck_cpsat=args.crosscheck_cpsat,
        cpsat_time_limit_s=args.cpsat_time_limit,
        cpsat_workers=args.cpsat_workers,
        save_json=True,
    )

    if args.export_witnesses or (args.mode == "strict" and args.k_min == 2):
        export_and_verify_witness_txt(log, k_max=args.k_max, out_txt=args.export_witnesses)
