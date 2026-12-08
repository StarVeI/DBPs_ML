"""Select whole-molecule removals on a finite, supplied formation-response grid.

Each member supplies an initial molar concentration, elemental atom counts and
one yield vector per grid point. This program solves the resulting discrete
allocation. It does not train a model or generate the concentration-dependent
grid. The saved manuscript results are verified by reproduce_key_tables.py.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix, hstack, vstack


ELEMENTS = ("C", "N", "Br")
GROUPS = (("TCM", "DCBM", "DBCM", "TBM"), ("MCAA", "DCAA", "TCAA", "MBAA", "DBAA"), ("NDMA",))
CARBON_ATOMIC_WEIGHT = 12.011
PROTECTIONS = ("product", "group", "none")
OBJECTIVES = ("amount", "potency", "balanced", "rec95")


def _numbers(values, what, *, nonnegative=True):
    arr = np.asarray(values, dtype=float)
    if not np.isfinite(arr).all() or (nonnegative and np.any(arr < 0)):
        raise ValueError(f"{what} must be finite" + (" and nonnegative" if nonnegative else ""))
    return arr


def _atoms(entry):
    supplied = entry.get("atoms", {})
    result = _numbers([supplied.get(e, 0) for e in ELEMENTS], "Elemental atom counts")
    if np.any(result != np.floor(result)):
        raise ValueError("Elemental atom counts must be whole numbers")
    return result


def _load(problem):
    grid = _numbers(problem["removal_fractions"], "Removal fractions")
    if grid.ndim != 1 or len(grid) < 2 or grid[0] != 0 or grid[-1] != 1 or np.any(np.diff(grid) <= 0):
        raise ValueError("Provide a strictly increasing common grid spanning 0 to 1")
    products = problem["endpoints"]
    names = [p["endpoint"] for p in products]
    members = sorted(problem["members"], key=lambda m: m["id"])
    if not products or not members or len(set(names)) != len(names) or len({m["id"] for m in members}) != len(members):
        raise ValueError("Supply nonempty, unique endpoint and member identities")
    active = np.asarray([p["endpoint"] != "TIM" and p.get("eligible_for_burden", True) for p in products], dtype=bool)
    if not active.any():
        raise ValueError("No eligible non-iodinated endpoint")
    excluded = [m["endpoint"] for m, qualifies in zip(products, active) if not qualifies]
    endpoint_atoms = np.stack([_atoms(p) for p in products])
    if np.any(endpoint_atoms[active, 0] <= 0):
        raise ValueError("Eligible endpoints must have a positive carbon count")
    weights = np.zeros(len(products))
    for j, p in enumerate(products):
        lc50 = p.get("cho_lc50_mol_L")
        if lc50 is not None:
            lc50 = float(lc50)
            if not math.isfinite(lc50) or lc50 <= 0:
                raise ValueError("CHO LC50 values must be positive mol/L or null")
        if active[j] and lc50 is not None:
            weights[j] = 1e-6 / lc50
    if not weights.any():
        raise ValueError("At least one eligible endpoint needs a compatible CHO LC50 weight")

    if problem.get("disinfectant", "free chlorine") != "free chlorine" or float(problem.get("external_inorganic_n_umol_L", 0)) != 0:
        raise ValueError("This published elemental guard assumes free chlorine and zero external inorganic nitrogen")
    bromide = float(_numbers(problem.get("shared_inorganic_bromide_umol_L", 0), "Shared inorganic bromide"))
    shared = np.asarray([0., 0., bromide])
    initial = _numbers([m["initial_umol_L"] for m in members], "Initial member concentration")
    member_atoms = np.stack([_atoms(m) for m in members])
    if np.any(initial <= 0) or np.any(member_atoms[:, 0] <= 0):
        raise ValueError("Each allocation member needs positive initial concentration and a positive carbon count")
    yields = _numbers([m["molar_yields"] for m in members], "Molar yields", nonnegative=False)
    if yields.shape != (len(members), len(grid), len(products)):
        raise ValueError("molar_yields must contain one full endpoint vector per member per grid point")

    residual = initial[:, None] * (1 - grid)
    concentrations = np.maximum(yields, 0) * residual[:, :, None]
    carbon = initial * member_atoms[:, 0] * CARBON_ATOMIC_WEIGHT / 1000
    removed = carbon[:, None] * grid
    own_atoms = residual[:, :, None] * member_atoms[:, None, :]
    atom_use = concentrations[:, :, active] @ endpoint_atoms[active, :]
    excess = atom_use - own_atoms
    signed_qualified = (yields[:, :, active] >= -1e-12).all(axis=2) | (residual == 0)
    member_valid = (excess <= shared + np.maximum(1e-9 * np.maximum(atom_use, own_atoms + shared), 1e-24)).all(axis=2)
    member_valid &= signed_qualified
    return dict(names=names, members=members, products=products, active=active, excluded=excluded, grid=grid,
                weights=weights, concentrations=concentrations, removed=removed, carbon=carbon,
                excess=excess, shared=shared, qualified=member_valid, signed_qualified=signed_qualified)


def _guard(p, protection):
    if protection == "product":
        return np.eye(len(p["names"]))[:, p["active"]], [n for n, eligible in zip(p["names"], p["active"]) if eligible]
    if protection == "group":
        matrix = np.zeros((len(p["names"]), len(GROUPS)))
        for k, group in enumerate(GROUPS):
            for name in group:
                if name not in p["names"]:
                    raise ValueError(f"Group protection requires endpoint {name}")
                i = p["names"].index(name)
                if not p["active"][i]:
                    raise ValueError(f"Group protection requires eligible endpoint {name}")
                mass = float(p["products"][i]["molar_mass_g_mol"])
                if not math.isfinite(mass) or mass <= 0:
                    raise ValueError(f"Positive molar mass required for {name}")
                matrix[i, k] = mass
        return matrix, ["THM4 mass", "HAA5 mass", "NDMA mass"]
    return np.zeros((len(p["names"]), 0)), []


def _interp_uniform(p, removal):
    concentrations = p["concentrations"].sum(axis=0)
    return np.asarray([np.interp(removal, p["grid"], y) for y in concentrations.T])


def _passes(actual, cap, scale):
    return bool(np.all(actual <= cap + np.maximum(2e-9 * scale, 1e-24)))


def _uniform_inventory(p, fraction):
    member = np.asarray([[np.interp(fraction, p["grid"], y) for y in candidate.T] for candidate in p["excess"]])
    pooled = member.sum(axis=0)
    local_pass = _passes(member, p["shared"], np.maximum(abs(member), p["shared"]))
    pool_pass = _passes(pooled, p["shared"], np.maximum(abs(pooled), p["shared"]))
    return local_pass, pool_pass


def _uniform_signed(p, fraction):
    grid = p["grid"]
    k = int(np.searchsorted(grid, fraction))
    endpoints = [k] if k == 0 or grid[k] == fraction else [k - 1, k]
    return bool(p["signed_qualified"][:, endpoints].all())


def _solve(cost, assignment, values, caps, valid, seconds, *, auxiliary_min=None):
    size = len(valid)
    auxiliary = auxiliary_min is not None
    cols = size + int(auxiliary)
    values, caps = np.asarray(values, dtype=float).reshape((-1, cols)), np.asarray(caps, dtype=float)
    if auxiliary:
        assignment = hstack([assignment, csr_matrix((assignment.shape[0], 1))])
    row_scale = np.maximum(abs(caps), np.max(abs(values), axis=1))
    row_scale[row_scale == 0] = 1
    constraints = vstack([assignment, csr_matrix(values / row_scale[:, None] * 1e4)], format="csc")
    min_bounds = np.r_[np.zeros(size), auxiliary_min] if auxiliary else np.zeros(size)
    max_bounds = np.r_[valid.astype(float), 1.] if auxiliary else valid.astype(float)
    integrality = np.r_[np.ones(size), 0] if auxiliary else np.ones(size)
    cost = np.asarray(cost, dtype=float)
    scale = np.max(np.abs(cost))
    result = milp(cost / scale if scale else cost, integrality=integrality, bounds=Bounds(min_bounds, max_bounds),
                  constraints=LinearConstraint(constraints, np.r_[np.ones(assignment.shape[0]), np.full(len(caps), -np.inf)],
                                               np.r_[np.ones(assignment.shape[0]), caps / row_scale * 1e4]),
                  options={"time_limit": seconds, "mip_rel_gap": 1e-9})
    answer = dict(solver_status=int(result.status), message=result.message, selection=None)
    if result.x is None:
        return answer
    selects = np.rint(result.x[:size])
    option = np.flatnonzero(selects).tolist()
    full = np.r_[selects, result.x[-1]] if auxiliary else selects
    if (np.all(np.abs(result.x[:size] - selects) <= 1e-6) and np.all(valid[option])
            and np.all(assignment @ full == 1) and _passes(values @ full, caps, row_scale)):
        answer["selection"] = option
        if auxiliary:
            answer["auxiliary"] = float(result.x[-1])
    return answer


def optimize(problem, *, cap=0.20, protection="product", objective="balanced", seconds=60):
    """Solve a supplied finite grid and independently check the selected options.

    ``shared_inorganic_bromide_umol_L`` is an atom inventory for the mixture.
    It limits the options locally and enters the pooled inequality only once.
    Product and group guards are fixed at Uniform at the declared carbon cap.
    Actual-carbon Uniform is interpolated separately for the returned comparison.
    """
    if protection not in PROTECTIONS or objective not in OBJECTIVES:
        raise ValueError(f"Choose protection from {PROTECTIONS} and objective from {OBJECTIVES}")
    if not 0 <= cap <= 1 or not math.isfinite(seconds) or seconds <= 0:
        raise ValueError("The cap must be between 0 and 1 and seconds must be positive")
    p = _load(problem)
    guard, guard_names = _guard(p, protection)
    uniform = _interp_uniform(p, cap)
    uniform_local_pass, uniform_pool_pass = _uniform_inventory(p, cap)
    uniform_signed_pass = _uniform_signed(p, cap)
    n, ng, ne = p["concentrations"].shape
    size = n * ng
    values = p["concentrations"].reshape((size, ne))
    b = values[:, p["active"]].sum(axis=1)
    t = values @ p["weights"]
    b_uniform = float(uniform[p["active"]].sum())
    t_uniform = float(uniform @ p["weights"])
    removed = p["removed"].ravel()
    total = float(sum(p["carbon"]))
    constraints = np.vstack((removed / total, p["excess"].reshape((size, 3)).T, (values @ guard).T))
    limits = np.r_[cap, p["shared"], uniform @ guard]
    valid = p["qualified"].ravel()
    member_index = np.repeat(np.arange(n), ng)
    assignment = csr_matrix((np.ones(size), (member_index, np.arange(size))), shape=(n, size))
    log = []

    def solve(label, score, extra=None, caps=None, floor=None):
        base = np.pad(constraints, ((0, 0), (0, 1))) if floor is not None else constraints
        v = base if extra is None else np.vstack((base, extra))
        limits2 = limits if caps is None else np.r_[limits, caps]
        result = _solve(score, assignment, v, limits2, valid, seconds, auxiliary_min=floor)
        log.append({"phase": label, "solver_status": result["solver_status"], "postchecked": result["selection"] is not None})
        return result

    def complete(result):
        return result["solver_status"] == 0 and result["selection"] is not None

    prefix = dict(objective=objective, protection=protection, carbon_cap_fraction=cap,
                  cap_uniform=dict(B_umol_L=b_uniform, T=t_uniform, member_inventory_pass=uniform_local_pass,
                                   pooled_inventory_pass=uniform_pool_pass, signed_grid_pass=uniform_signed_pass),
                  fixed_guard_caps=dict(zip(guard_names, (uniform @ guard).tolist())),
                  excluded_from_burden_and_product_guards=p["excluded"],
                  endpoints_without_cho_weight=[j for j, eligible, value in zip(p["names"], p["active"], p["weights"]) if eligible and value == 0],
                  scope="Optimization on supplied response grid under declared chemistry assumptions")
    b_min = t_min = None
    if objective == "amount":
        result = solve("amount", b)
    elif objective == "potency":
        result = solve("potency", t)
    else:
        amount, toxic = solve("amount anchor", b), solve("potency anchor", t)
        anchor_ok = complete(amount) and complete(toxic) and uniform_local_pass and uniform_pool_pass and uniform_signed_pass
        if not anchor_ok:
            return dict(**prefix, status="unqualified uniform or optimization anchor", solver=log)
        b_min, t_min = float(b[amount["selection"]].sum()), float(t[toxic["selection"]].sum())
        available_b, available_t = b_uniform - b_min, t_uniform - t_min
        if available_t <= 0 or (objective == "balanced" and available_b <= 0):
            return dict(**prefix, status="no positive anchor opportunity", solver=log)
        if objective == "rec95":
            t_cap = t_min + 0.05 * available_t
            result = solve("95% toxicity improvement", b, [t], [t_cap])
        else:
            b_upper = b.reshape(n, ng).max(axis=1).sum()
            t_upper = t.reshape(n, ng).max(axis=1).sum()
            floor = min(0., (b_uniform - b_upper) / available_b, (t_uniform - t_upper) / available_t)
            maximin = solve("maximize minimum opportunity", np.r_[np.zeros(size), -1.],
                            [np.r_[b, available_b], np.r_[t, available_t]], [b_uniform, t_uniform], floor)
            result = maximin
            if complete(maximin):
                minimum = maximin["auxiliary"] - 1e-8
                b_limit, t_limit = b_uniform - minimum * available_b, t_uniform - minimum * available_t
                utility_score = b / available_b + t / available_t
                summed = solve("maximize combined opportunity", utility_score, [b, t], [b_limit, t_limit])
                if complete(summed):
                    utility_cap = float(utility_score[summed["selection"]].sum()) + 1e-8
                    best = solve("minimize carbon on tied opportunity", removed / total,
                                 [b, t, utility_score], [b_limit, t_limit, utility_cap])
                    result = best if complete(best) else summed
                    if complete(best):
                        ties = [b, t, utility_score, removed / total]
                        tie_limits = [b_limit, t_limit, utility_cap, float(removed[best["selection"]].sum() / total) + 1e-10]
                        for i in range(n):
                            rank = np.zeros(size)
                            rank[i * ng:(i + 1) * ng] = p["grid"]
                            ordered = solve(f"member {i + 1} canonical grid tie", rank, ties, tie_limits)
                            if not complete(ordered):
                                break
                            result = ordered
                            ties.append(rank)
                            tie_limits.append(float(rank[result["selection"]].sum()) + 1e-10)
                else:
                    result = maximin

    chosen = result.get("selection")
    if chosen is None:
        return dict(**prefix, status="no postchecked solution", solver=log)
    option = np.asarray(chosen)
    chosen_remove = float(removed[option].sum())
    matched_uniform = _interp_uniform(p, chosen_remove / total)
    selected_products = values[option].sum(axis=0)
    b_actual = float(b[option].sum())
    t_actual = float(t[option].sum())
    b_matched = float(matched_uniform[p["active"]].sum())
    t_matched = float(matched_uniform @ p["weights"])
    matched_local_pass, matched_pool_pass = _uniform_inventory(p, chosen_remove / total)
    return dict(**prefix, status="optimal within solver tolerances" if all(x["solver_status"] == 0 and x["postchecked"] for x in log) else "postchecked incumbent",
                allocation=[dict(member=p["members"][o // ng]["id"], removal_fraction=float(p["grid"][o % ng])) for o in option],
                removed_carbon_mg_L=chosen_remove, total_characterized_carbon_mg_L=total,
                pooled_atom_demand_minus_residual_umol_L=dict(zip(ELEMENTS, p["excess"].reshape((size, 3))[option].sum(axis=0).tolist())),
                shared_bromide_counted_once_umol_L=float(p["shared"][2]),
                selected_product_umol_L=dict(zip(p["names"], selected_products.tolist())),
                actual_carbon_uniform=dict(B_umol_L=b_matched, T=t_matched, member_inventory_pass=matched_local_pass,
                                           pooled_inventory_pass=matched_pool_pass,
                                           signed_grid_pass=_uniform_signed(p, min(chosen_remove / total, 1.)),
                                           selected_respects_guard=_passes(selected_products @ guard, matched_uniform @ guard, abs(matched_uniform @ guard))),
                selected=dict(B_umol_L=b_actual, T=t_actual, inventory_budget_and_fixed_guard_pass=True),
                anchors=None if b_min is None else dict(minimum_B_umol_L=b_min, minimum_T=t_min), solver=log)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("problem", type=Path, help="JSON with endpoints, members, molar_yields and a common removal_fractions grid")
    parser.add_argument("--carbon-cap", type=float, default=0.20)
    parser.add_argument("--protection", choices=PROTECTIONS, default="product")
    parser.add_argument("--objective", choices=OBJECTIVES, default="balanced")
    parser.add_argument("--seconds", type=float, default=60)
    args = parser.parse_args()
    problem = json.loads(args.problem.read_text(encoding="utf-8"))
    result = optimize(problem, cap=args.carbon_cap, protection=args.protection, objective=args.objective, seconds=args.seconds)
    print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False, default=float))


if __name__ == "__main__":
    main()
