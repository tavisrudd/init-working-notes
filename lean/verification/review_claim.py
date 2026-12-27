#!/usr/bin/env python3
"""Read a chapter comparison or a separate result together with its source locations."""

import argparse

import check_formal_artifact as gate


def render(label, show_types):
    gate.check()
    records = {r.get("manuscript_label", r["module"]): r for r in gate.rows()}
    if label is None:
        return "\n".join(records)
    if label not in records:
        raise SystemExit(f"Unknown comparison {label}")
    row = records[label]
    lines = [row["module"]]
    if "source" in row:
        lines.extend([f"{row['source']}  {label}  ({row['coverage']})",
                      f"Statement SHA-256  {row['statement_digest']}", gate.statement(row)])
    for field in ("objects", "hypotheses", "conclusion", "proof_route", "cautions", "machinery_role"):
        lines.append(f"\n{field.replace('_', ' ').capitalize()}\n{row[field]}")
    locations = gate.source_inventory()
    types = gate.expected_types()
    for key in ["declarations", "machinery"]:
        lines.append("\n" + key.capitalize())
        names = row[key] if key == "declarations" else [
            aux["declaration"] for aux in gate.manifest()["machinery"]
            if locations[aux["declaration"]][0] == row["module"]
        ]
        for name in names:
            module, number, _ = locations[name]
            lines.append(f"{name}  {gate.module_path(module).relative_to(gate.ROOT)}:{number}")
            if show_types:
                lines.append(types[name])
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("label", nargs="?")
    parser.add_argument("--types", action="store_true")
    args = parser.parse_args()
    print(render(args.label, args.types))
