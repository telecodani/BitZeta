import json
import math
import os
import time
from ortools.sat.python import cp_model

from prime_hypercube_dfs import (
    build_k_bit_graph,
    component_upper_bound,
    find_connected_components,
    hunt_with_posa,
    popcount,
    sieve_of_eratosthenes,
    verify_chain,
)


def solve_component_cpsat(
    comp: list,
    primes: list,
    adj: list,
    global_best_len: int,
    time_limit_s: float = 30.0,
    num_workers: int | None = None,
):
    m = len(comp)
    comp_bound = component_upper_bound(comp, primes, adj)
    if comp_bound <= global_best_len:
        return [], comp_bound, True

    if m == 1:
        return [comp[0]], 1, True
    if m == 2:
        return comp[:], 2, True

    local_map = {u_orig: i for i, u_orig in enumerate(comp)}
    adj_local = [0] * m
    neighbors_local = [[] for _ in range(m)]
    even_nodes = []
    odd_nodes = []

    for i, u_orig in enumerate(comp):
        if popcount(primes[u_orig]) & 1:
            odd_nodes.append(i)
        else:
            even_nodes.append(i)
        for v_orig in adj[u_orig]:
            j = local_map[v_orig]
            adj_local[i] |= 1 << j
            neighbors_local[i].append(j)

    # 1. Warm start via Pósa heuristic
    posa_restarts = min(600, max(150, 2 * m))
    posa_local = hunt_with_posa(adj_local, neighbors_local, restarts=posa_restarts)

    if len(posa_local) >= comp_bound:
        return [comp[i] for i in posa_local], len(posa_local), True

    # 2. Exact CP-SAT formulation using AddCircuit with dummy start/end node D
    model = cp_model.CpModel()
    D = m

    s = [model.NewBoolVar(f"s_{u}") for u in range(m)]       # Arc D -> u
    e = [model.NewBoolVar(f"e_{u}") for u in range(m)]       # Arc u -> D
    skip = [model.NewBoolVar(f"skip_{u}") for u in range(m)] # Self-loop u -> u (unused)

    x = {}
    arcs = []
    for u in range(m):
        arcs.append((D, u, s[u]))
        arcs.append((u, D, e[u]))
        arcs.append((u, u, skip[u]))
        for v in neighbors_local[u]:
            var = model.NewBoolVar(f"x_{u}_{v}")
            x[(u, v)] = var
            arcs.append((u, v, var))

    # Single simple cycle through D (no D -> D loop forces path length >= 1)
    model.AddCircuit(arcs)

    # Explicit 2-cycle cuts to tighten LP relaxation
    for u in range(m):
        for v in neighbors_local[u]:
            if u < v:
                model.Add(x[(u, v)] + x[(v, u)] <= 1)

    # Symmetry breaking: start vertex index <= end vertex index
    start_idx = sum(u * s[u] for u in range(m))
    end_idx = sum(u * e[u] for u in range(m))
    model.Add(start_idx <= end_idx)

    # Exact bipartite parity identity: used_even - used_odd == sum_{u in E}(s_u + e_u) - 1
    used_even = len(even_nodes) - sum(skip[u] for u in even_nodes)
    used_odd = len(odd_nodes) - sum(skip[u] for u in odd_nodes)
    model.Add(used_even - used_odd == sum(s[u] + e[u] for u in even_nodes) - 1)

    # Leaf lemma: degree-1 vertices can only serve as path endpoints
    for u in range(m):
        if len(neighbors_local[u]) == 1:
            model.Add(1 - skip[u] <= s[u] + e[u])

    total_used = m - sum(skip[u] for u in range(m))
    model.Add(total_used <= comp_bound)

    if len(posa_local) > global_best_len:
        model.Add(total_used >= len(posa_local))
        hint_path = posa_local if posa_local[0] <= posa_local[-1] else list(reversed(posa_local))
        used_set = set(hint_path)
        arc_set = set(zip(hint_path, hint_path[1:]))
        for u in range(m):
            model.AddHint(skip[u], 0 if u in used_set else 1)
            model.AddHint(s[u], 1 if u == hint_path[0] else 0)
            model.AddHint(e[u], 1 if u == hint_path[-1] else 0)
        for (u, v), var in x.items():
            model.AddHint(var, 1 if (u, v) in arc_set else 0)
    else:
        model.Add(total_used >= global_best_len + 1)

    model.Maximize(total_used)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit_s
    solver.parameters.num_search_workers = num_workers or max(1, (os.cpu_count() or 4))

    status = solver.Solve(model)

    if status == cp_model.INFEASIBLE:
        return [comp[i] for i in posa_local], global_best_len, True

    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        start = next(u for u in range(m) if solver.Value(s[u]) == 1)
        local_path = [start]
        cur = start
        while solver.Value(e[cur]) == 0:
            nxt = next(v for v in neighbors_local[cur] if solver.Value(x[(cur, v)]) == 1)
            local_path.append(nxt)
            cur = nxt

        orig_path = [comp[i] for i in local_path]
        if status == cp_model.OPTIMAL:
            return orig_path, len(orig_path), True

        dual_bound = int(math.floor(solver.BestObjectiveBound() + 1e-9))
        eff_bound = min(comp_bound, max(len(orig_path), dual_bound))
        return orig_path, eff_bound, (len(orig_path) >= eff_bound)

    return [comp[i] for i in posa_local], comp_bound, False


def run_cpsat_campaign(
    k_max: int = 13,
    strict: bool = True,
    time_per_comp_s: float = 30.0,
):
    mode_label = "STRICT (2^(k-1) <= p < 2^k)" if strict else "CUMULATIVE (2 <= p < 2^k)"
    print(f"\n=== BITZETA EXACT CP-SAT CERTIFIER | MODE: {mode_label} ===")
    is_prime = sieve_of_eratosthenes(1 << k_max)

    header = (
        f"{'k':>2} | {'Primes':>6} | {'MaxComp':>7} | {'Record':>6} | "
        f"{'Steps':>5} | {'UpperBnd':>8} | {'Effic.':>6} | {'Status':>10} | {'Time':>7}"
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
        bipartite_ceiling = max(
            (component_upper_bound(c, primes, adj) for c in components), default=0
        )

        best_idx = []
        max_open_bound = 0

        for comp in components:
            comp_ub = component_upper_bound(comp, primes, adj)
            if comp_ub <= len(best_idx):
                break

            comp_path, eff_bound, is_comp_exact = solve_component_cpsat(
                comp, primes, adj, len(best_idx), time_limit_s=time_per_comp_s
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
        efficiency = (100.0 * n_primes / bipartite_ceiling) if bipartite_ceiling > 0 else 0.0
        status = "EXACT" if global_exact else "LOWER BND"

        seq_nodes.append(n_primes)
        seq_steps.append(n_steps)
        json_log[str(k)] = {
            "mode": mode_label,
            "total_primes_k": len(primes),
            "bipartite_ceiling": bipartite_ceiling,
            "record_primes": n_primes,
            "record_steps": n_steps,
            "upper_bound": global_bound,
            "efficiency_pct": round(efficiency, 2),
            "exact": global_exact,
            "chain": prime_path,
        }

        print(
            f"{k:>2} | {len(primes):>6} | {max_comp_size:>7} | {n_primes:>6} | "
            f"{n_steps:>5} | {global_bound:>8} | {efficiency:>5.1f}% | {status:>10} | {dt:>6.2f}s"
        )

    print("-" * len(header))
    out_json = (
        "bitzeta_cpsat_strict.json" if strict else "bitzeta_cpsat_cumulative.json"
    )
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(json_log, f, indent=2)
    print(f"Primes (k>=2): {', '.join(map(str, seq_nodes))}")
    print(f"Steps  (k>=2): {', '.join(map(str, seq_steps))}")
    print(f"Certified results saved to: {out_json}")
    return json_log


if __name__ == "__main__":
    run_cpsat_campaign(k_max=13, strict=True, time_per_comp_s=30.0)
    # run_cpsat_campaign(k_max=12, strict=False, time_per_comp_s=30.0)
