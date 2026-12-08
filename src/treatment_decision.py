"""Offline portfolio rules and frozen synthetic-application comparisons.

Portfolio and tuning rows are evidence-qualified options. Comparisons sum the
saved member responses for the selected synthetic case. This module does not
predict arbitrary process conditions, DBPs after disinfection, or complete cost.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
ARCHETYPES = {
    "I": "Aromatic or humic enriched",
    "II": "Polar nitrogenous or algal enriched",
    "III": "Bromide influenced",
    "IV": "Micropollutant or reactive-precursor pulse",
}
FAMILIES = {
    "COAG": "Coagulation",
    "PAC": "Powdered activated carbon",
    "GAC": "Granular activated carbon",
    "IX": "Anion exchange",
    "NF": "Nanofiltration or reverse osmosis",
    "O3AOP": "Ozonation or advanced oxidation",
    "BIO": "Biofiltration or biologically active carbon",
}
ALIASES = {"NFRO": "NF", "NF/RO": "NF", "RO": "NF", "BIOBAC": "BIO", "BAC": "BIO"}


def _read(name, root=None):
    with (Path(root) if root else ROOT).joinpath("data", name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def _facilities(facilities):
    facilities = FAMILIES if facilities is None else facilities
    facilities = [facilities] if isinstance(facilities, str) else facilities
    selected = {ALIASES.get(key.upper(), key.upper()) for key in facilities}
    if selected - (FAMILIES.keys() | {"O3", "AOP"}):
        raise ValueError(f"Unknown facilities: {sorted(selected - (FAMILIES.keys() | {'O3', 'AOP'}))}")
    return selected


def _available(family, selected):
    family = ALIASES.get(family, family)
    if family in {"", "ALL", "NONE", "DISINFECTION", "CT"}:
        return True
    if family in {"O3", "AOP"}:
        return family in selected or "O3AOP" in selected
    if family == "O3AOP":
        return bool({"O3", "AOP", "O3AOP"} & selected)
    return family in selected


def public_ui_rules(root=None):
    """Provide the same rule rows to the static interface and Python callers."""
    rules = _read("Treatment_Rules.csv", root)
    portfolio = [row for row in rules if row["row_type"] == "portfolio"]
    steps = [row for row in rules if row["row_type"] == "step"]
    pairs = {(row["archetype"], row["family"]) for row in portfolio}
    if pairs != {(a, f) for a in ARCHETYPES for f in FAMILIES}:
        raise ValueError("The four-archetype, seven-family portfolio matrix is incomplete")
    expected_steps = {"1", "2", "3", "4a", "4b", "4c", "4d", "5"}
    if {row["step"] for row in steps} != expected_steps or len(steps) != len(expected_steps):
        raise ValueError("Treatment rules must include all five tuning steps and four step 4 options")
    return {
        "archetypes": [{"id": a, "label": label} for a, label in ARCHETYPES.items()],
        "families": [{"id": f, "label": label} for f, label in FAMILIES.items()],
        "portfolio": portfolio,
        "steps": sorted(steps, key=lambda row: row["step"]),
    }


def level1(archetype, facilities=None, *, root=None):
    """Return all seven rules for an archetype with a separate availability flag."""
    if archetype not in ARCHETYPES:
        raise ValueError(f"Select one of: {', '.join(ARCHETYPES)}")
    avail = _facilities(facilities)
    return [dict(row, available=_available(row["family"], avail))
            for row in public_ui_rules(root)["portfolio"] if row["archetype"] == archetype]


def level2(facilities=None, *, root=None):
    """Return ordered published tuning windows and checks for enabled facilities."""
    avail = _facilities(facilities)
    return [dict(row, available=_available(row["family"], avail))
            for row in public_ui_rules(root)["steps"]]


def read_demo_scenarios(root=None):
    result = {}
    member_fields = {"member_id", "smiles", "cin_ug_L", "name"}
    for row in _read("Treatment_Demo_Scenarios.csv", root):
        sid = row["scenario_id"]
        context = {k: v for k, v in row.items() if k not in member_fields | {"scenario_id", "profile"} and v}
        info = result.setdefault(sid, {"profile": row.get("profile") or sid, "members": [], "context": context})
        if info["context"] != context:
            raise ValueError(f"Conflicting scenario conditions: {sid}")
        info["members"].append({"member_id": row["member_id"], "smiles": row["smiles"],
                                "cin_ug_L": float(row["cin_ug_L"]), "name": row.get("name") or row["member_id"]})
    for sid, info in result.items():
        if len({m["member_id"] for m in info["members"]}) != len(info["members"]):
            raise ValueError(f"Duplicate member: {sid}")
    return result


def _state(water):
    members = sorted((m["member_id"], m["smiles"], float(m["cin_ug_L"])) for m in water["members"])
    context = {k: str(v) for k, v in water.get("context", {}).items()}
    return members, context


def evaluate(scenario_id, facilities=None, metric="mean", cap=0.5, variant="PRIOR", *, root=None, water=None):
    """Recompute mean/worst residuals from one exact, saved synthetic member menu.

    A caller can supply ``water`` to verify member structures, loads and declared
    context. Altering those inputs requires a separately qualified computation.
    """
    if metric not in {"mean", "worst"} or not 0 <= cap <= 1:
        raise ValueError("metric must be mean or worst and cap must be between 0 and 1")
    selected = _facilities(facilities)
    states = read_demo_scenarios(root)
    if scenario_id not in states:
        raise ValueError(f"No saved scenario: {scenario_id}")
    frozen = states[scenario_id]
    if water is not None and _state(water) != _state(frozen):
        raise ValueError("NO_EXACT_SAVED_STATE: member identity, load or context differs")
    frozen_loads = {m["member_id"]: m["cin_ug_L"] for m in frozen["members"]}
    groups = defaultdict(list)
    for row in _read("Treatment_Demo_Responses.csv", root):
        if row["scenario_id"] == scenario_id and row["variant"] == variant:
            groups[(row["action_id"], row["family"])].append(row)
    if not groups:
        raise ValueError(f"No saved model variant {variant} for {scenario_id}")

    menu = []
    for (action, family), rows in groups.items():
        if not _available(family, selected):
            continue
        physical = [{"member_id": row["member_id"], "cin_ug_L": float(row["cin_ug_L"]),
                     "cout_ug_L": float(row["cout_ug_L"]), "ratio": float(row["ratio"]),
                     "native": float(row["native"])} for row in sorted(rows, key=lambda r: r["member_id"])]
        if len(physical) != len(frozen_loads) or {v["member_id"]: v["cin_ug_L"] for v in physical} != frozen_loads:
            raise ValueError(f"Saved response membership or inlet loads differ for {action}")
        for d in physical:
            if not math.isclose(d["cout_ug_L"], d["ratio"] * d["cin_ug_L"], rel_tol=1e-12, abs_tol=1e-14):
                raise ValueError(f"Saved concentration and residual ratio disagree for {action}")
        inlet = math.fsum(d["cin_ug_L"] for d in physical)
        mean = math.fsum(d["cout_ug_L"] for d in physical) / inlet
        worst = max(d["ratio"] for d in physical)
        ranked = sorted(physical, key=lambda p: (-p["ratio"], p["member_id"]))
        digest = hashlib.sha256(json.dumps(physical, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()
        menu.append({"scenario_id": scenario_id, "action_id": action, "family": family, "variant": variant,
                     "mean": mean, "worst": worst, "target_pass": (mean if metric == "mean" else worst) <= cap + 1e-12,
                     "hard_members": [{"member_id": p["member_id"], "ratio": p["ratio"]} for p in ranked[:3]],
                     "physical_hash": digest, "scope": "Saved conditional parent residuals"})
    return menu


def select_minimum_pac(rows):
    """Apply the within-material PAC dose tie-break to qualifying actions only."""
    eligible = []
    for row in rows:
        if row["family"] == "PAC" and row["target_pass"]:
            dose = re.fullmatch(r"PAC\s*(\d+(?:\.\d+)?)", row["action_id"])
            if dose:
                eligible.append((float(dose[1]), row["action_id"]))
    return min(eligible)[1] if eligible else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archetype", choices=ARCHETYPES, default="II")
    parser.add_argument("--facilities", nargs="*")
    parser.add_argument("--scenario")
    parser.add_argument("--metric", choices=("mean", "worst"), default="mean")
    parser.add_argument("--cap", type=float, default=0.5)
    parser.add_argument("--variant", default="PRIOR")
    args = parser.parse_args()
    report = {"portfolio": level1(args.archetype, args.facilities), "tuning": level2(args.facilities)}
    if args.scenario:
        report["menu"] = evaluate(args.scenario, args.facilities, args.metric, args.cap, args.variant)
        report["minimum_qualifying_pac"] = select_minimum_pac(report["menu"])
    print(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()
