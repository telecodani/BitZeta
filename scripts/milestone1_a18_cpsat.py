import argparse
import ctypes
import hashlib
import json
import os
import platform
import subprocess
import time
from collections import deque

import ortools
import scipy
from ortools.sat.python import cp_model

from prime_hypercube_dfs import (
    build_k_bit_graph,
    find_connected_components,
    sieve_of_eratosthenes,
    verify_chain,
)
from prime_hypercube_milp import (
    _standalone_is_prime_trial,
    check_bipartite_2coloring,
    hartley_t_sector,
    readback_verify_witness_txt,
    reduce_component_to_2core,
    solve_component_milp,
    verify_local_simple_path,
)

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPTS_DIR)
RESULTS_DIR = os.path.join(REPO_ROOT, "results")
MILESTONE1_SCRIPT_PATH = os.path.join(SCRIPTS_DIR, "milestone1_a18_cpsat.py")
MILP_SCRIPT_PATH = os.path.join(SCRIPTS_DIR, "prime_hypercube_milp.py")

CALIBRATION_TARGETS = {15: 328, 16: 370, 17: 1097}


# ==============================================================================
# 1. HARDWARE, FILE HASHES, GIT PROVENANCE & SOLVER-FREE WITNESS HELPERS
# ==============================================================================
def compute_file_sha256(file_path: str) -> str:
    h = hashlib.sha256()
    with open(file_path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def get_script_sha256s() -> tuple[str, str]:
    return (
        compute_file_sha256(MILESTONE1_SCRIPT_PATH),
        compute_file_sha256(MILP_SCRIPT_PATH),
    )


def get_cpu_model() -> str:
    if os.name == "nt":
        try:
            import winreg

            key = winreg.OpenKey(
                winreg.HKEY_LOCAL_MACHINE,
                r"HARDWARE\DESCRIPTION\System\CentralProcessor\0",
            )
            val, _ = winreg.QueryValueEx(key, "ProcessorNameString")
            if val and str(val).strip():
                return str(val).strip()
        except Exception:
            pass
    return platform.processor() or "unknown"


def get_ram_gb() -> float:
    if os.name == "nt":
        try:
            class MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("sullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            ms = MEMORYSTATUSEX()
            ms.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms)):
                return round(ms.ullTotalPhys / (1024.0**3), 2)
        except Exception:
            pass
    return 0.0


def get_git_provenance(require_clean: bool = True) -> tuple[str, bool]:
    commit_proc = subprocess.run(
        ["git", "-C", REPO_ROOT, "rev-parse", "HEAD"],
        capture_output=True,
        text=True,
        check=True,
    )
    git_commit = commit_proc.stdout.strip()

    status_proc = subprocess.run(
        ["git", "-C", REPO_ROOT, "status", "--porcelain", "-uall"],
        capture_output=True,
        text=True,
        check=True,
    )
    git_dirty = len(status_proc.stdout.strip()) > 0

    if not git_commit or len(git_commit) != 40:
        raise RuntimeError(f"Invalid git_commit: {git_commit!r}")
    if require_clean and git_dirty:
        raise RuntimeError(
            f"Certification refused: working tree in {REPO_ROOT} is dirty:\n{status_proc.stdout}"
        )
    return git_commit, git_dirty


def solver_free_verify_prime_chain(chain: list[int], n_bits: int, expected_min_len: int):
    """100% solver-free trial-division, bit-range, uniqueness, and Hamming-1 verifier."""
    if len(chain) < expected_min_len:
        raise ValueError(f"n={n_bits}: chain length {len(chain)} < target {expected_min_len}")
    if len(set(chain)) != len(chain):
        raise ValueError(f"n={n_bits}: duplicate primes in witness chain")
    lo = 1 << (n_bits - 1)
    hi = (1 << n_bits) - 1
    for p in chain:
        if not (lo <= p <= hi and p.bit_length() == n_bits):
            raise ValueError(f"n={n_bits}: {p} out of strict {n_bits}-bit range [{lo}, {hi}]")
        if not _standalone_is_prime_trial(p):
            raise ValueError(f"n={n_bits}: composite integer {p} in witness chain")
    for a, b in zip(chain, chain[1:]):
        xor = a ^ b
        if not (xor > 0 and (xor & (xor - 1)) == 0):
            raise ValueError(f"n={n_bits}: invalid step {a} -> {b} (xor={xor})")


def load_witness_chain_for_n(witness_txt_path: str, n_bits: int) -> list[int]:
    readback_verify_witness_txt(witness_txt_path)
    with open(witness_txt_path, "r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            k_str, rhs = line.split(":", 1)
            if int(k_str.strip()) == n_bits:
                chain = [int(tok.strip()) for tok in rhs.split(",") if tok.strip()]
                solver_free_verify_prime_chain(chain, n_bits, len(chain))
                return chain
    raise ValueError(f"Witness row for n={n_bits} not found in {witness_txt_path}")


# ==============================================================================
# 2. COMPONENT INVENTORY & CASE A / CASE B EXTRACTION (WRAPPING AUDITED 2-CORE)
# ==============================================================================
def analyze_component_invariants(
    comp: list[int],
    primes: list[int],
    full_adj: list[list[int]],
) -> dict:
    r"""
    Wraps `reduce_component_to_2core` from `prime_hypercube_milp.py` and extracts:
      - component_sha256 (SHA-256 of newline-separated sorted decimal prime list)
      - band_c (Hartley sector floor(A(p)/3))
      - comp_size, core_v, core_e, cycles
      - case_a_max (m = 0 core vertices: paths strictly inside forest C_i \ V(H_i))
      - case_b_max (m = 1 core vertex: paths touching exactly 1 vertex of V(H_i))
    """
    red = reduce_component_to_2core(comp, primes, full_adj)
    adj_comp = red["adj_comp"]
    n_c = len(comp)

    sorted_primes = sorted(primes[idx] for idx in comp)
    sha256_hex = hashlib.sha256(
        "\n".join(str(p) for p in sorted_primes).encode("utf-8")
    ).hexdigest()
    band_c = hartley_t_sector(sorted_primes[0])

    if red["is_tree"]:
        return {
            "red": red,
            "band_c": band_c,
            "component_sha256": sha256_hex,
            "comp_size": n_c,
            "core_v": 0,
            "core_e": 0,
            "cycles": 0,
            "case_a_max": red["type1_opt"],
            "case_b_max": 0,
        }

    core_nodes = red["core_nodes"]
    core_set = set(core_nodes)
    core_v = len(core_nodes)
    core_e = sum(1 for u in core_nodes for v in adj_comp[u] if u < v and v in core_set)
    cycles = core_e - core_v + 1

    # Re-extract separated Case A (m=0, w in C \ V(H)) and Case B (m=1, u in V(H)) maxima
    in_core = [False] * n_c
    for u in core_nodes:
        in_core[u] = True

    vis = in_core[:]
    parent_toward_k = [-1] * n_c
    bfs_order = []
    rq = deque(core_nodes)
    while rq:
        x = rq.popleft()
        for y in adj_comp[x]:
            if not vis[y]:
                vis[y] = True
                parent_toward_k[y] = x
                bfs_order.append(y)
                rq.append(y)

    b1 = [0] * n_c
    b2 = [0] * n_c
    for w in reversed(bfs_order):
        p = parent_toward_k[w]
        h = 1 + b1[w]
        if h > b1[p]:
            b2[p] = b1[p]
            b1[p] = h
        elif h > b2[p]:
            b2[p] = h

    case_a_max = max((1 + b1[w] + b2[w] for w in range(n_c) if not in_core[w]), default=0)
    case_b_max = max((1 + b1[u] + b2[u] for u in core_nodes), default=0)

    if max(case_a_max, case_b_max) != red["type1_opt"]:
        raise RuntimeError(
            f"Case A/B split mismatch: max({case_a_max}, {case_b_max}) != type1_opt={red['type1_opt']}"
        )

    return {
        "red": red,
        "band_c": band_c,
        "component_sha256": sha256_hex,
        "comp_size": n_c,
        "core_v": core_v,
        "core_e": core_e,
        "cycles": cycles,
        "case_a_max": case_a_max,
        "case_b_max": case_b_max,
    }


def verify_p18_exhaustive_inventory(
    primes18: list[int],
    adj18: list[list[int]],
    comps18: list[list[int]],
    witness18: list[int],
    git_commit: str,
    git_dirty: bool,
    m1_sha256: str,
    milp_sha256: str,
) -> tuple[tuple[list[int], dict], tuple[list[int], dict], dict]:
    """
    Verifies exhaustive P(18, 2) component invariants against the locked Milestone 1 v2 table.
    """
    if len(primes18) != 10749:
        raise RuntimeError(f"P(18,2) prime count {len(primes18)} != 10749")
    if len(comps18) != 2070:
        raise RuntimeError(f"P(18,2) component count {len(comps18)} != 2070")

    comps_sorted = sorted(comps18, key=len, reverse=True)
    twin1_comp = comps_sorted[0]
    twin2_comp = comps_sorted[1]
    other_comps = comps_sorted[2:]

    if len(other_comps) != 2068:
        raise RuntimeError(f"Expected 2068 non-twin components, got {len(other_comps)}")
    max_other = max(len(c) for c in other_comps)
    if max_other != 246 or max_other > 1466:
        raise RuntimeError(f"Expected max non-twin component size 246 <= 1466, got {max_other}")

    inv1 = analyze_component_invariants(twin1_comp, primes18, adj18)
    inv2 = analyze_component_invariants(twin2_comp, primes18, adj18)

    expected_t1 = {
        "band_c": -1,
        "comp_size": 3487,
        "core_v": 1656,
        "core_e": 1978,
        "cycles": 323,
        "case_a_max": 16,
        "case_b_max": 16,
    }
    expected_t2 = {
        "band_c": 0,
        "comp_size": 3427,
        "core_v": 1565,
        "core_e": 1829,
        "cycles": 265,
        "case_a_max": 20,
        "case_b_max": 19,
    }
    for k_field, exp_v in expected_t1.items():
        if inv1[k_field] != exp_v:
            raise RuntimeError(f"Twin #1 {k_field} mismatch: got {inv1[k_field]}, expected {exp_v}")
    for k_field, exp_v in expected_t2.items():
        if inv2[k_field] != exp_v:
            raise RuntimeError(f"Twin #2 {k_field} mismatch: got {inv2[k_field]}, expected {exp_v}")

    if not (inv1["case_a_max"] <= 1466 and inv1["case_b_max"] <= 1466):
        raise RuntimeError("Twin #1 Case A/B clearance failed")
    if not (inv2["case_a_max"] <= 1466 and inv2["case_b_max"] <= 1466):
        raise RuntimeError("Twin #2 Case A/B clearance failed")

    # Verify the 1466-prime witness lies strictly inside Twin #1 (band -1)
    twin1_prime_set = {primes18[idx] for idx in twin1_comp}
    if len(witness18) != 1466 or not set(witness18).issubset(twin1_prime_set):
        raise RuntimeError("1466-prime witness does not lie inside Twin #1 (band -1)")

    inventory_record = {
        "n": 18,
        "objective_mode": "none",
        "total_primes": len(primes18),
        "total_components": len(comps18),
        "twin1": {k: v for k, v in inv1.items() if k != "red"},
        "twin2": {k: v for k, v in inv2.items() if k != "red"},
        "other_components_count": len(other_comps),
        "other_components_max_size": max_other,
        "other_components_trivially_below_1466": (max_other <= 1466),
        "witness_1466_verified_in_twin1": True,
        "milestone1_a18_cpsat_sha256": m1_sha256,
        "prime_hypercube_milp_sha256": milp_sha256,
        "git_commit": git_commit,
        "git_dirty": bool(git_dirty),
    }
    os.makedirs(RESULTS_DIR, exist_ok=True)
    with open(os.path.join(RESULTS_DIR, "m1_p18_inventory.json"), "w", encoding="utf-8") as f:
        json.dump(inventory_record, f, indent=2)

    print(
        f"[INVENTORY PASS] P(18,2): 2,070 components | "
        f"Twin #1 (band -1, sha256={inv1['component_sha256'][:12]}...): 3487/1656/1978/323, Case A/B=16/16 | "
        f"Twin #2 (band 0, sha256={inv2['component_sha256'][:12]}...): 3427/1565/1829/265, Case A/B=20/19 | "
        f"2,068 others <= {max_other}",
        flush=True,
    )
    return (twin1_comp, inv1), (twin2_comp, inv2), inventory_record


# ==============================================================================
# 3. AUDITED 2-CORE ADDCIRCUIT CP-SAT TARGET RUNNER + TELEMETRY WRITER
# ==============================================================================
def run_2core_cpsat_target(
    n_bits: int,
    comp: list[int],
    primes: list[int],
    is_prime: bytearray,
    inv: dict,
    target_lb: int,
    maximize_objective: bool,
    max_time_s: float,
    num_workers: int,
    random_seed: int,
    git_commit: str,
    git_dirty: bool,
    m1_sha256: str,
    milp_sha256: str,
    out_json_name: str,
    witness_hint_primes: list[int] | None = None,
    symmetry_breaking: bool = True,
    parity_constraints: bool = True,
    log_progress: bool = False,
    log_file_name: str | None = None,
    echo_log_stdout: bool = False,
) -> tuple[dict, list[int] | None]:
    """
    Wraps the audited 2-core AddCircuit CP-SAT formulation for `total_type2_obj >= target_lb`.
    - When `maximize_objective=False` (`objective_mode="satisfaction"`): pure satisfaction mode
      for FEASIBLE checks (a(n) and Step 2 hinted check), terminating on the first valid path.
    - When `maximize_objective=True` (`objective_mode="maximize_with_target_lb"`): posts both
      `total_type2_obj >= target_lb` and `Maximize(total_type2_obj)` ONLY on infeasibility runs
      (a(n)+1, Step 3, Step 4) to activate objective-LP/MaxSAT dual engines and `#Bound` logging.
    """
    red = inv["red"]
    if red["is_tree"]:
        raise RuntimeError("run_2core_cpsat_target called on pure tree component (|K| == 0)")

    if inv["case_a_max"] >= target_lb or inv["case_b_max"] >= target_lb:
        raise RuntimeError(
            f"Case A ({inv['case_a_max']}) or Case B ({inv['case_b_max']}) already >= target_lb ({target_lb})"
        )

    adj_comp = red["adj_comp"]
    core_nodes = red["core_nodes"]
    core_arm1 = red["core_arm1"]
    core_arm_chains = red["core_arm_chains"]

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
        # Type II: >= 2 core vertices (forbidding m = 0 and m = 1)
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

    if symmetry_breaking:
        model.Add(sum(u * s[u] for u in range(m)) <= sum(u * e[u] for u in range(m)))

    if parity_constraints:
        is_bip, c0, c1 = check_bipartite_2coloring(m, adj_k)
        if not is_bip:
            raise RuntimeError("Expected bipartite 2-core on prime hypercube component")
        used_0 = len(c0) - sum(skip[u] for u in c0)
        used_1 = len(c1) - sum(skip[u] for u in c1)
        model.Add(used_0 - used_1 == sum(s[u] + e[u] for u in c0) - 1)

    core_used = m - sum(skip[u] for u in range(m))
    total_type2_obj = core_used + sum(core_arm1[u] * (s[u] + e[u]) for u in range(m))
    model.Add(total_type2_obj >= target_lb)

    objective_mode = "maximize_with_target_lb" if maximize_objective else "satisfaction"
    if maximize_objective:
        model.Maximize(total_type2_obj)

    hint_used = witness_hint_primes is not None
    if hint_used:
        prime_to_loc = {primes[orig_idx]: loc_i for loc_i, orig_idx in enumerate(comp)}
        if not all(p in prime_to_loc for p in witness_hint_primes):
            raise ValueError("Hint witness contains primes outside target component")
        w_loc = [prime_to_loc[p] for p in witness_hint_primes]
        verify_local_simple_path(w_loc, adj_comp)

        core_hits = [(pos, core_map[u_loc]) for pos, u_loc in enumerate(w_loc) if u_loc in core_map]
        if len(core_hits) < 2:
            raise ValueError("Hint witness visits fewer than 2 core vertices")
        pos_first, pos_last = core_hits[0][0], core_hits[-1][0]
        if pos_last - pos_first + 1 != len(core_hits):
            raise ValueError("Hint witness core traversal is non-contiguous")

        hint_core_walk = [c_idx for _, c_idx in core_hits]
        if symmetry_breaking and hint_core_walk[0] > hint_core_walk[-1]:
            hint_core_walk.reverse()

        hint_obj = len(hint_core_walk) + core_arm1[hint_core_walk[0]] + core_arm1[hint_core_walk[-1]]
        if hint_obj < target_lb:
            raise ValueError(f"Hint core+arm objective {hint_obj} < target_lb {target_lb}")

        used_core_set = set(hint_core_walk)
        arc_core_set = set(zip(hint_core_walk, hint_core_walk[1:]))
        for u in range(m):
            model.AddHint(skip[u], 0 if u in used_core_set else 1)
            model.AddHint(s[u], 1 if u == hint_core_walk[0] else 0)
            model.AddHint(e[u], 1 if u == hint_core_walk[-1] else 0)
        for (u, v), var in x.items():
            model.AddHint(var, 1 if (u, v) in arc_core_set else 0)

    proto = model.Proto()
    num_vars = len(proto.variables)
    num_constraints = len(proto.constraints)

    os.makedirs(RESULTS_DIR, exist_ok=True)
    out_path = os.path.join(RESULTS_DIR, out_json_name)
    cpu_model_str = get_cpu_model()
    ram_gb_val = get_ram_gb()
    ortools_ver = getattr(ortools, "__version__", "unknown")
    py_ver = platform.python_version()

    def _build_record(status_val: str, wall_val: float, branches_val: int, conflicts_val: int) -> dict:
        return {
            "n": int(n_bits),
            "band_c": int(inv["band_c"]),
            "component_sha256": inv["component_sha256"],
            "comp_size": int(inv["comp_size"]),
            "core_v": int(inv["core_v"]),
            "core_e": int(inv["core_e"]),
            "cycles": int(inv["cycles"]),
            "case_a_max": int(inv["case_a_max"]),
            "case_b_max": int(inv["case_b_max"]),
            "target_lb": int(target_lb),
            "objective_mode": objective_mode,
            "hint_used": bool(hint_used),
            "symmetry_breaking": bool(symmetry_breaking),
            "parity_constraints": bool(parity_constraints),
            "num_vars": int(num_vars),
            "num_constraints": int(num_constraints),
            "solver": "ortools-cp-sat",
            "ortools_version": ortools_ver,
            "python_version": py_ver,
            "cpu_model": cpu_model_str,
            "ram_gb": ram_gb_val,
            "num_workers": int(num_workers),
            "random_seed": int(random_seed),
            "max_time_s": int(round(max_time_s)),
            "status": status_val,
            "wall_sec": round(float(wall_val), 4),
            "branches": int(branches_val),
            "conflicts": int(conflicts_val),
            "milestone1_a18_cpsat_sha256": m1_sha256,
            "prime_hypercube_milp_sha256": milp_sha256,
            "git_commit": git_commit,
            "git_dirty": bool(git_dirty),
        }

    # Write pre-solve header record immediately so long runs expose provenance while RUNNING
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(_build_record("RUNNING", 0.0, 0, 0), f, indent=2)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = float(max_time_s)
    solver.parameters.num_search_workers = int(num_workers)
    solver.parameters.random_seed = int(random_seed)

    log_fp = None
    if log_progress:
        log_path = os.path.join(RESULTS_DIR, log_file_name or (out_json_name.replace(".json", ".log")))
        log_fp = open(log_path, "w", encoding="utf-8")
        solver.parameters.log_search_progress = True
        solver.parameters.log_to_stdout = False

        def _tee_cb(msg: str):
            log_fp.write(msg + "\n")
            log_fp.flush()
            if echo_log_stdout:
                print(msg, flush=True)

        solver.log_callback = _tee_cb

    t0 = time.perf_counter()
    try:
        raw_status = solver.Solve(model)
    finally:
        wall_sec = time.perf_counter() - t0
        if log_fp is not None:
            log_fp.close()

    if raw_status == cp_model.MODEL_INVALID:
        raise RuntimeError(f"CP-SAT MODEL_INVALID: {solver.ValidateCpModel(proto)}")

    extracted_primes: list[int] | None = None
    if raw_status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        status_str = "FEASIBLE"
        u_start = next(u for u in range(m) if solver.Value(s[u]) == 1)
        core_walk = [u_start]
        cur = u_start
        while solver.Value(e[cur]) == 0:
            cur = next(v for v in adj_k[cur] if solver.Value(x[(cur, v)]) == 1)
            core_walk.append(cur)
        u_end = core_walk[-1]

        core_walk_loc = [core_nodes[idx] for idx in core_walk]
        full_local = (
            list(reversed(core_arm_chains[u_start]))
            + core_walk_loc
            + core_arm_chains[u_end]
        )
        verify_local_simple_path(full_local, adj_comp)
        extracted_primes = [primes[comp[i]] for i in full_local]
        verify_chain(extracted_primes, n_bits, is_prime, strict=True)
        solver_free_verify_prime_chain(extracted_primes, n_bits, target_lb)
    elif raw_status == cp_model.INFEASIBLE:
        status_str = "INFEASIBLE"
    elif raw_status == cp_model.UNKNOWN:
        status_str = "UNKNOWN"
    else:
        raise RuntimeError(f"Unexpected CP-SAT status code: {raw_status}")

    telemetry = _build_record(
        status_str,
        wall_sec,
        solver.NumBranches(),
        solver.NumConflicts(),
    )
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(telemetry, f, indent=2)

    return telemetry, extracted_primes


# ==============================================================================
# 4. PHASE RUNNERS (STEPS 1-3 PREFLIGHT, STEP 4 TWIN #1 UNSAT, STEP 5 HiGHS)
# ==============================================================================
def run_preflight_steps_1_to_3(num_workers: int, random_seed: int, cal_time_s: float, twin2_time_s: float):
    git_commit, git_dirty = get_git_provenance(require_clean=True)
    m1_sha256, milp_sha256 = get_script_sha256s()
    print(
        f"=== MILESTONE 1 (v2, Round 2) PREFLIGHT (STEPS 1-3) | commit={git_commit[:12]} | dirty={git_dirty} ===",
        flush=True,
    )
    print(
        f"    milestone1_a18_cpsat_sha256={m1_sha256}\n    prime_hypercube_milp_sha256={milp_sha256}",
        flush=True,
    )

    witness_path = os.path.join(REPO_ROOT, "witnesses_strict_k1_19.txt")
    is_prime = sieve_of_eratosthenes(1 << 18)

    # ------------------------------------------------------------------
    # STEP 1: Calibration Gate (n = 15, 16, 17 at a(n) and a(n) + 1)
    # ------------------------------------------------------------------
    print("\n--- STEP 1: CALIBRATION GATE (n = 15, 16, 17) ---", flush=True)
    for n_cal, a_n in CALIBRATION_TARGETS.items():
        w_chain = load_witness_chain_for_n(witness_path, n_cal)
        if len(w_chain) != a_n:
            raise RuntimeError(f"n={n_cal}: archived witness length {len(w_chain)} != {a_n}")

        primes_n, adj_n = build_k_bit_graph(n_cal, is_prime, strict=True)
        comps_n = find_connected_components(len(primes_n), adj_n)
        cand_comps = sorted([c for c in comps_n if len(c) > a_n], key=len, reverse=True)
        if not cand_comps:
            raise RuntimeError(f"n={n_cal}: no component with |C| > {a_n}")

        # 1a. FEASIBLE at target = a(n) on largest component (pure satisfaction mode)
        win_comp = cand_comps[0]
        win_inv = analyze_component_invariants(win_comp, primes_n, adj_n)
        tel_feas, ext_chain = run_2core_cpsat_target(
            n_bits=n_cal,
            comp=win_comp,
            primes=primes_n,
            is_prime=is_prime,
            inv=win_inv,
            target_lb=a_n,
            maximize_objective=False,
            max_time_s=cal_time_s,
            num_workers=num_workers,
            random_seed=random_seed,
            git_commit=git_commit,
            git_dirty=git_dirty,
            m1_sha256=m1_sha256,
            milp_sha256=milp_sha256,
            out_json_name=f"m1_cal_n{n_cal}_band{win_inv['band_c']}_lb{a_n}_feas.json",
            witness_hint_primes=None,
            log_progress=False,
        )
        if tel_feas["status"] != "FEASIBLE" or ext_chain is None or len(ext_chain) != a_n:
            raise RuntimeError(f"Calibration FEASIBLE failed at n={n_cal}: {tel_feas}")
        print(
            f"  [PASS] n={n_cal} target>={a_n} mode={tel_feas['objective_mode']} "
            f"(band={win_inv['band_c']}, |C|={win_inv['comp_size']}, |K|={win_inv['core_v']}, "
            f"|E(K)|={win_inv['core_e']}, cycles={win_inv['cycles']}, "
            f"case_a={win_inv['case_a_max']}, case_b={win_inv['case_b_max']}): "
            f"status={tel_feas['status']} (verified {len(ext_chain)}-prime witness), wall={tel_feas['wall_sec']:.2f}s, "
            f"branches={tel_feas['branches']:,d}, conflicts={tel_feas['conflicts']:,d}",
            flush=True,
        )

        # 1b. INFEASIBLE at target = a(n) + 1 on EVERY component with |C_i| > a(n) (Maximize + >= target_lb)
        for rank_i, c_i in enumerate(cand_comps, 1):
            inv_i = analyze_component_invariants(c_i, primes_n, adj_n)
            if inv_i["case_a_max"] > a_n or inv_i["case_b_max"] > a_n:
                raise RuntimeError(f"n={n_cal} comp#{rank_i}: Case A/B exceeds a(n)")
            unsat_base = f"m1_cal_n{n_cal}_comp{rank_i}_band{inv_i['band_c']}_lb{a_n + 1}_unsat"
            tel_unsat, _ = run_2core_cpsat_target(
                n_bits=n_cal,
                comp=c_i,
                primes=primes_n,
                is_prime=is_prime,
                inv=inv_i,
                target_lb=a_n + 1,
                maximize_objective=True,
                max_time_s=cal_time_s,
                num_workers=num_workers,
                random_seed=random_seed,
                git_commit=git_commit,
                git_dirty=git_dirty,
                m1_sha256=m1_sha256,
                milp_sha256=milp_sha256,
                out_json_name=f"{unsat_base}.json",
                witness_hint_primes=None,
                log_progress=True,
                log_file_name=f"{unsat_base}.log",
            )
            if tel_unsat["status"] != "INFEASIBLE":
                raise RuntimeError(f"Calibration INFEASIBLE failed at n={n_cal} comp#{rank_i}: {tel_unsat}")
            print(
                f"  [PASS] n={n_cal} comp#{rank_i} target>={a_n + 1} mode={tel_unsat['objective_mode']} "
                f"(band={inv_i['band_c']}, |C|={inv_i['comp_size']}, |K|={inv_i['core_v']}, "
                f"|E(K)|={inv_i['core_e']}, cycles={inv_i['cycles']}, "
                f"case_a={inv_i['case_a_max']}, case_b={inv_i['case_b_max']}): "
                f"status={tel_unsat['status']}, wall={tel_unsat['wall_sec']:.2f}s, "
                f"branches={tel_unsat['branches']:,d}, conflicts={tel_unsat['conflicts']:,d}",
                flush=True,
            )

    # ------------------------------------------------------------------
    # Exhaustive P(18, 2) Component Inventory & Witness Membership Check
    # ------------------------------------------------------------------
    print("\n--- EXHAUSTIVE P(18, 2) COMPONENT INVENTORY ---", flush=True)
    witness18 = load_witness_chain_for_n(witness_path, 18)
    primes18, adj18 = build_k_bit_graph(18, is_prime, strict=True)
    comps18 = find_connected_components(len(primes18), adj18)
    (twin1_comp, inv1), (twin2_comp, inv2), _ = verify_p18_exhaustive_inventory(
        primes18, adj18, comps18, witness18, git_commit, git_dirty, m1_sha256, milp_sha256
    )

    # ------------------------------------------------------------------
    # STEP 2: Twin #1 Model-Admissibility Check (n = 18, target >= 1466, hinted, pure satisfaction)
    # ------------------------------------------------------------------
    print("\n--- STEP 2: TWIN #1 MODEL-ADMISSIBILITY CHECK (n = 18, band = -1, target >= 1466, hinted) ---", flush=True)
    tel_t1_hint, ext18 = run_2core_cpsat_target(
        n_bits=18,
        comp=twin1_comp,
        primes=primes18,
        is_prime=is_prime,
        inv=inv1,
        target_lb=1466,
        maximize_objective=False,
        max_time_s=120.0,
        num_workers=num_workers,
        random_seed=random_seed,
        git_commit=git_commit,
        git_dirty=git_dirty,
        m1_sha256=m1_sha256,
        milp_sha256=milp_sha256,
        out_json_name="m1_n18_twin1_band-1_lb1466_hint_feas.json",
        witness_hint_primes=witness18,
        log_progress=True,
        log_file_name="m1_n18_twin1_band-1_lb1466_hint_feas.log",
    )
    if tel_t1_hint["status"] != "FEASIBLE" or ext18 is None or len(ext18) != 1466:
        raise RuntimeError(f"Twin #1 >= 1466 admissibility check FAILED: {tel_t1_hint}")
    print(
        f"  [PASS] Twin #1 (band=-1, sha256={inv1['component_sha256'][:12]}...) target>=1466 hinted "
        f"mode={tel_t1_hint['objective_mode']}: status={tel_t1_hint['status']}, wall={tel_t1_hint['wall_sec']:.4f}s, "
        f"vars={tel_t1_hint['num_vars']}, constraints={tel_t1_hint['num_constraints']}",
        flush=True,
    )

    # ------------------------------------------------------------------
    # STEP 3: Twin #2 Infeasibility Run (n = 18, band = 0, target >= 1467, Maximize + >= target_lb)
    # ------------------------------------------------------------------
    print("\n--- STEP 3: TWIN #2 INFEASIBILITY RUN (n = 18, band = 0, target >= 1467) ---", flush=True)
    tel_t2_unsat, _ = run_2core_cpsat_target(
        n_bits=18,
        comp=twin2_comp,
        primes=primes18,
        is_prime=is_prime,
        inv=inv2,
        target_lb=1467,
        maximize_objective=True,
        max_time_s=twin2_time_s,
        num_workers=num_workers,
        random_seed=random_seed,
        git_commit=git_commit,
        git_dirty=git_dirty,
        m1_sha256=m1_sha256,
        milp_sha256=milp_sha256,
        out_json_name="m1_n18_twin2_band0_lb1467_unsat.json",
        witness_hint_primes=None,
        log_progress=True,
        log_file_name="m1_n18_twin2_band0_lb1467_unsat.log",
    )
    if tel_t2_unsat["status"] != "INFEASIBLE":
        raise RuntimeError(f"Twin #2 >= 1467 infeasibility check FAILED: {tel_t2_unsat}")
    print(
        f"  [PASS] Twin #2 (band=0, sha256={inv2['component_sha256'][:12]}...) target>=1467 "
        f"mode={tel_t2_unsat['objective_mode']}: status={tel_t2_unsat['status']}, wall={tel_t2_unsat['wall_sec']:.4f}s, "
        f"branches={tel_t2_unsat['branches']:,d}, conflicts={tel_t2_unsat['conflicts']:,d}",
        flush=True,
    )

    # Re-verify worktree remained clean after writing all results/ files
    _, post_dirty = get_git_provenance(require_clean=True)
    print(f"\n[PREFLIGHT COMPLETE] Steps 1-3 PASSED. Worktree clean (git_dirty={post_dirty}).", flush=True)


def run_step4_twin1_unsat(num_workers: int, random_seed: int, max_time_s: float):
    git_commit, git_dirty = get_git_provenance(require_clean=True)
    m1_sha256, milp_sha256 = get_script_sha256s()
    print(
        f"=== MILESTONE 1 (v2, Round 2) STEP 4: TWIN #1 INFEASIBILITY (n=18, band=-1, target>=1467, max_time_s={int(max_time_s)}) ===",
        flush=True,
    )
    print(
        f"    git_commit={git_commit} | git_dirty={git_dirty} | workers={num_workers} | seed={random_seed}\n"
        f"    milestone1_a18_cpsat_sha256={m1_sha256}\n    prime_hypercube_milp_sha256={milp_sha256}",
        flush=True,
    )

    witness_path = os.path.join(REPO_ROOT, "witnesses_strict_k1_19.txt")
    witness18 = load_witness_chain_for_n(witness_path, 18)
    is_prime = sieve_of_eratosthenes(1 << 18)
    primes18, adj18 = build_k_bit_graph(18, is_prime, strict=True)
    comps18 = find_connected_components(len(primes18), adj18)
    (twin1_comp, inv1), _, _ = verify_p18_exhaustive_inventory(
        primes18, adj18, comps18, witness18, git_commit, git_dirty, m1_sha256, milp_sha256
    )

    tel_t1_unsat, _ = run_2core_cpsat_target(
        n_bits=18,
        comp=twin1_comp,
        primes=primes18,
        is_prime=is_prime,
        inv=inv1,
        target_lb=1467,
        maximize_objective=True,
        max_time_s=max_time_s,
        num_workers=num_workers,
        random_seed=random_seed,
        git_commit=git_commit,
        git_dirty=git_dirty,
        m1_sha256=m1_sha256,
        milp_sha256=milp_sha256,
        out_json_name="m1_n18_twin1_band-1_lb1467_unsat.json",
        witness_hint_primes=None,
        log_progress=True,
        log_file_name="m1_n18_twin1_band-1_lb1467_unsat.log",
        echo_log_stdout=True,
    )
    print(
        f"\n=== STEP 4 TERMINATED: status={tel_t1_unsat['status']} | mode={tel_t1_unsat['objective_mode']} | "
        f"wall={tel_t1_unsat['wall_sec']:.2f}s | branches={tel_t1_unsat['branches']:,d} | "
        f"conflicts={tel_t1_unsat['conflicts']:,d} ===",
        flush=True,
    )


def run_step5_highs_telemetry(time_limit_s: float = 300.0):
    git_commit, git_dirty = get_git_provenance(require_clean=True)
    m1_sha256, milp_sha256 = get_script_sha256s()
    print(f"=== MILESTONE 1 (v2, Round 2) STEP 5: HiGHS TELEMETRY (n = 17..19) | commit={git_commit[:12]} ===", flush=True)
    is_prime = sieve_of_eratosthenes(1 << 19)
    records = []

    for n_bits in (17, 18, 19):
        primes_n, adj_n = build_k_bit_graph(n_bits, is_prime, strict=True)
        comps_n = find_connected_components(len(primes_n), adj_n)
        comp_invs = [
            (c, analyze_component_invariants(c, primes_n, adj_n))
            for c in comps_n
        ]
        comp_invs.sort(key=lambda item: (item[1]["red"]["B_prune"], item[1]["comp_size"]), reverse=True)

        best_len = 0
        for comp, inv in comp_invs:
            if inv["red"]["B_prune"] <= best_len:
                break
            res_m = solve_component_milp(comp, primes_n, adj_n, time_limit_s=time_limit_s, pre_red=inv["red"])
            p_chain = [primes_n[idx] for idx in res_m["chain"]]
            verify_chain(p_chain, n_bits, is_prime, strict=True)
            solver_free_verify_prime_chain(p_chain, n_bits, len(p_chain))
            if len(p_chain) > best_len:
                best_len = len(p_chain)

            rec = {
                "n": int(n_bits),
                "band_c": int(inv["band_c"]),
                "component_sha256": inv["component_sha256"],
                "comp_size": int(inv["comp_size"]),
                "core_v": int(inv["core_v"]),
                "core_e": int(inv["core_e"]),
                "cycles": int(inv["cycles"]),
                "case_a_max": int(inv["case_a_max"]),
                "case_b_max": int(inv["case_b_max"]),
                "objective_mode": "maximize",
                "opt_or_best": int(res_m["opt_or_best"]),
                "exact": bool(res_m["exact"]),
                "lazy_rounds": int(res_m["lazy_rounds"]),
                "wall_sec": round(float(res_m["wall_time_s"]), 4),
                "solver": "scipy.optimize.milp (HiGHS)",
                "scipy_version": getattr(scipy, "__version__", "unknown"),
                "python_version": platform.python_version(),
                "cpu_model": get_cpu_model(),
                "ram_gb": get_ram_gb(),
                "milestone1_a18_cpsat_sha256": m1_sha256,
                "prime_hypercube_milp_sha256": milp_sha256,
                "git_commit": git_commit,
                "git_dirty": bool(git_dirty),
            }
            records.append(rec)
            print(
                f"  n={n_bits} band={rec['band_c']:+d} |C|={rec['comp_size']} |K|={rec['core_v']} "
                f"case_a={rec['case_a_max']} case_b={rec['case_b_max']}: "
                f"opt={rec['opt_or_best']} exact={rec['exact']} lazy={rec['lazy_rounds']} wall={rec['wall_sec']:.2f}s",
                flush=True,
            )

    os.makedirs(RESULTS_DIR, exist_ok=True)
    with open(os.path.join(RESULTS_DIR, "m1_highs_telemetry_n17_19.json"), "w", encoding="utf-8") as f:
        json.dump(records, f, indent=2)

    _, post_dirty = get_git_provenance(require_clean=True)
    print(f"[STEP 5 COMPLETE] HiGHS telemetry saved. Worktree clean (git_dirty={post_dirty}).", flush=True)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Milestone 1 (v2, Round 2) Locked Certification Runner for a(18) = 1466."
    )
    parser.add_argument(
        "--phase",
        choices=["preflight", "twin1-unsat", "highs-telemetry"],
        required=True,
        help="Execution phase: 'preflight' (Steps 1-3), 'twin1-unsat' (Step 4), or 'highs-telemetry' (Step 5).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=max(1, (os.cpu_count() or 8)),
        help="Number of parallel CP-SAT workers (default: os.cpu_count()).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=0,
        help="CP-SAT random_seed parameter (default: 0).",
    )
    parser.add_argument(
        "--cal-time",
        type=float,
        default=600.0,
        help="Per-run max_time_s for Step 1 calibration gate (default: 600s).",
    )
    parser.add_argument(
        "--twin2-time",
        type=float,
        default=3600.0,
        help="Per-run max_time_s for Step 3 Twin #2 >= 1467 infeasibility run (default: 3600s).",
    )
    parser.add_argument(
        "--max-time",
        type=float,
        default=86400.0,
        help="Explicit hard time budget in seconds for Step 4 Twin #1 >= 1467 (default: 86400s).",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_args()
    if args.phase == "preflight":
        run_preflight_steps_1_to_3(
            num_workers=args.workers,
            random_seed=args.seed,
            cal_time_s=args.cal_time,
            twin2_time_s=args.twin2_time,
        )
    elif args.phase == "twin1-unsat":
        run_step4_twin1_unsat(
            num_workers=args.workers,
            random_seed=args.seed,
            max_time_s=args.max_time,
        )
    elif args.phase == "highs-telemetry":
        run_step5_highs_telemetry()
