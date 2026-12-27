#!/usr/bin/env python3
"""Update selected reviewed comparisons using a complete captured audit."""

import argparse
import json
from pathlib import Path
import sys

import check_formal_artifact as gate


def refresh(log, labels, all_rows):
    path = gate.HERE / "claims.json"
    data = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=gate.unique)
    records = data["claims"] + data["standalone"]
    locations = gate.source_inventory()
    types = gate.observed_types(log, gate.NAMESPACE)
    axioms = gate.observed_axioms(log)
    gate.check_inventory("types", locations, types)
    gate.check_inventory("axioms", locations, axioms)
    keys = {row.get("manuscript_label", row["module"]) for row in records}
    chosen = keys if all_rows else set(labels)
    gate.require(chosen and chosen <= keys, f"unknown comparison {chosen - keys}")
    if not all_rows:
        old_types = gate.expected_types()
        old_axioms = gate.expected_axioms()
        for key in set(old_types) | set(old_axioms) | set(locations):
            if key in locations and any(
                r["module"] == locations[key][0] and r.get("manuscript_label", r["module"]) in chosen
                for r in records
            ):
                continue
            gate.require(types.get(key) == old_types.get(key) and axioms.get(key) == old_axioms.get(key),
                         f"{key}: change outside selected rows")
    for row in records:
        if row.get("manuscript_label", row["module"]) not in chosen:
            continue
        module = row["module"]
        names = list(row["declarations"])
        for aux in data["machinery"]:
            name = aux["declaration"]
            if locations[name][0] == module:
                aux["terminal_digest"] = gate.terminal_digest([name], types)
                names.append(name)
        gate.require(set(names) == {n for n, v in locations.items() if v[0] == module},
                     f"{module}: check the list of declarations")
        if "manuscript_label" in row:
            row["statement_digest"] = gate.digest(gate.statement(row))
        row["source_sha256"] = gate.digest(gate.module_path(module).read_text(encoding="utf-8"))
        row["terminal_digest"] = gate.terminal_digest(row["declarations"], types)

    gate.validate_records(data, locations, types, axioms)

    def dump(obj):
        return json.dumps(obj, indent=2, ensure_ascii=False) + "\n"

    lines = ["# Fully qualified declaration: exact kernel-reported axiom list"]
    lines.extend(f"{k}: {', '.join(v) or 'none'}" for k, v in sorted(axioms.items()))
    gate.EXPECTED_AXIOMS.write_text("\n".join(lines) + "\n", encoding="utf-8")
    gate.EXPECTED_TYPES.write_text(dump(dict(sorted(types.items()))), encoding="utf-8")
    path.write_text(dump(data), encoding="utf-8")
    gate.check(log)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axiom-log", required=True, type=Path)
    parser.add_argument("--all", action="store_true", help="establish a fully reviewed baseline")
    parser.add_argument("labels", nargs="*", help="semantic label or separate module name")
    args = parser.parse_args()
    if args.all == bool(args.labels):
        parser.error("supply labels or --all")
    try:
        refresh(args.axiom_log, args.labels, args.all)
    except (ValueError, OSError, KeyError) as error:
        sys.exit(str(error))
