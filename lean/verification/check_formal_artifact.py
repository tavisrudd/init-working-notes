#!/usr/bin/env python3
"""Check the selected comparisons and the complete named declaration inventory."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
NAMESPACE = "TavisRudd.Papers.InitWorkingNotes"
SOURCES = ROOT.joinpath(*NAMESPACE.split("."))
EXPECTED_AXIOMS = HERE / "expected_axioms.txt"
EXPECTED_TYPES = HERE / "elaborated_types.json"
PUBLIC_DECLARATION = re.compile(
    r"^(?:noncomputable +)?(theorem|lemma|def|abbrev|inductive|structure|instance) +([\w.]+)(?=\s|:|$)"
)


def fail(message: str) -> None:
    raise ValueError(message)


def require(condition, message):
    if not condition:
        fail(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate JSON key")
    return result


def digest(payload: str) -> str:
    return hashlib.sha256(payload.encode()).hexdigest()


def statement(row: dict) -> str:
    path = ROOT.parent / row["source"]
    require(path.resolve().is_relative_to(ROOT.parent / "chapters"), "invalid chapter path")
    text = re.sub(r"(?m)(?<!\\)%.*$", "", path.read_text(encoding="utf-8"))
    pattern = re.compile(
        r"\\begin\{(theorem|proposition|corollary|lemma)\}.*?\\end\{\1\}", re.DOTALL
    )
    marker = r"\label{" + row["manuscript_label"] + "}"
    bodies = [m[0] for m in pattern.finditer(text) if marker in m[0]]
    require(len(bodies) == 1 and text.count(marker) == 1, f"{path}: ambiguous or absent {marker}")
    return " ".join(bodies[0].split())


def check_public_docstrings(source: Path, text: str) -> None:
    lines = text.splitlines()
    comment_depth = 0
    for index, line in enumerate(lines):
        if comment_depth:
            comment_depth += line.count("/-") - line.count("-/")
            continue
        if line.lstrip().startswith("--"):
            continue
        opening_comments = line.count("/-")
        closing_comments = line.count("-/")
        if opening_comments > closing_comments:
            comment_depth += opening_comments - closing_comments
            continue
        match = PUBLIC_DECLARATION.match(line)
        if match is None:
            continue
        previous = index - 1
        while previous >= 0 and (
            not lines[previous].strip()
            or lines[previous].lstrip().startswith("@[")
        ):
            previous -= 1
        if previous < 0 or not lines[previous].rstrip().endswith("-/"):
            fail(
                f"{source.relative_to(ROOT)}:{index + 1} public declaration "
                f"{match.group(2)} has no immediately preceding docstring"
            )
        opening = previous
        while opening >= 0 and "/-" not in lines[opening]:
            opening -= 1
        if opening < 0 or not lines[opening].lstrip().startswith("/--"):
            fail(
                f"{source.relative_to(ROOT)}:{index + 1} public declaration "
                f"{match.group(2)} has a non-doc comment"
            )


def axiom_list(payload: str, declaration: str) -> tuple[str, ...]:
    names = tuple(part.strip() for part in payload.split(","))
    if len(names) != len(set(names)) or set(names) - {"propext", "Classical.choice", "Quot.sound"}:
        fail(f"unapproved or repeated axiom in {declaration}: {names}")
    return names


def expected_axioms() -> dict[str, tuple[str, ...]]:
    result: dict[str, tuple[str, ...]] = {}
    for line_number, raw in enumerate(EXPECTED_AXIOMS.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if ":" not in line:
            fail(f"expected_axioms.txt:{line_number} has no colon")
        declaration, payload = (part.strip() for part in line.split(":", 1))
        if declaration in result:
            fail(f"duplicate expected-axiom row for {declaration}")
        result[declaration] = () if payload == "none" else axiom_list(payload, declaration)
    return result


def observed_types(path: Path, namespace: str) -> dict[str, str]:
    """Read wrapped #check output from either the build log or Lean stdout."""
    text = re.sub(r"(?m)^info: [^\n]*?AxiomAudit\.lean:\d+:\d+: ", "",
                  path.read_text(encoding="utf-8"))
    lines: dict[str, list[str]] = {}
    active = None
    prefix = re.compile(r"^@?(" + re.escape(namespace) + r"\.[\w.]+)\s*:\s*(.*)$")
    for line in text.splitlines():
        match = prefix.match(line)
        if match:
            active, first = match.groups()
            if active in lines:
                fail(f"repeated elaborated type for {active}")
            lines[active] = [first]
        # A let/have body can resume at column zero. Preserve the whole
        # message up to the next query, diagnostic or Lake footer.
        elif active and not line.startswith(("info: ", "warning: ", "error: ",
                                              "Build completed successfully", "'"+namespace+".")):
            lines[active].append(line)
        else:
            active = None
    return {name: " ".join(" ".join(parts).split()) for name, parts in lines.items()}


def expected_types() -> dict[str, str]:
    def unique(pairs):
        values = dict(pairs)
        if len(values) != len(pairs):
            fail("duplicate entry in elaborated type inventory")
        return values

    types = json.loads(EXPECTED_TYPES.read_text(encoding="utf-8"), object_pairs_hook=unique)
    if not isinstance(types, dict) or not all(
        isinstance(value, str) and value.strip() for value in types.values()
    ):
        fail("invalid elaborated type inventory")
    return types


def observed_axioms(path: Path) -> dict[str, tuple[str, ...]]:
    text = path.read_text(encoding="utf-8")
    if re.search(r"(?im)^(?:.*?:\s*)?(?:error|fatal error|panic|uncaught exception):|^Some required targets logged failures", text):
        fail("error diagnostic in audit output")
    result: dict[str, tuple[str, ...]] = {}
    pattern = re.compile(
        r"'([^']+)' (does not depend on any axioms|depends on axioms:\s*\[([^\]]*)\])",
        re.DOTALL,
    )
    for match in pattern.finditer(text):
        declaration = match.group(1)
        payload = match.group(3)
        axioms = () if payload is None else axiom_list(payload, declaration)
        if declaration in result:
            fail(f"axiom log repeats {declaration}")
        result[declaration] = axioms
    return result


def module_path(module: str) -> Path:
    return ROOT.joinpath(*module.split(".")).with_suffix(".lean")


def lean_code(text):
    """Ignore line and nested block comments when checking reserved words."""
    depth = 0
    for line in text.splitlines():
        cursor = 0
        output = []
        for token in re.finditer(r"/-|-/|--", line):
            if not depth:
                output.append(line[cursor:token.start()])
                if token[0] == "--":
                    cursor = len(line)
                    break
            if token[0] == "/-":
                depth += 1
                output.append(" ")
            elif token[0] == "-/" and depth:
                depth -= 1
            cursor = token.end()
        if not depth:
            output.append(line[cursor:])
        yield "".join(output)
    require(not depth, "unterminated Lean comment")


def source_inventory():
    """Enumerate the import-only interface and explicit names in its six modules."""
    interface = SOURCES / "PaperInterface.lean"
    audit = SOURCES / "Verification" / "AxiomAudit.lean"
    text = interface.read_text(encoding="utf-8")
    modules = re.findall(r"^import ([\w.]+)$", text, re.M)
    require(len(set(modules)) == len(modules) == 6, "interface must import six distinct modules")
    require(not re.sub(r"(?ms)/-.*?-/|^import [\w.]+$", "", text).strip(),
            "interface must contain only imports and documentation")
    files = {module_path(m) for m in modules} | {interface, audit}
    require(files == set((ROOT / "TavisRudd").rglob("*.lean")), "incorrect local source inventory")
    locations = {}
    for module in modules:
        require(module.startswith(NAMESPACE + "."), f"unexpected module {module}")
        path = module_path(module)
        text = path.read_text(encoding="utf-8")
        namespace = NAMESPACE + "." + path.stem
        require(re.findall(r"^namespace (.*)$", text, re.M) == [namespace],
                f"{module}: unexpected namespace")
        for name in re.findall(r"^import (.*)$", text, re.M):
            require(name.startswith("Mathlib.") or name in modules, f"{module}: unknown import {name}")
        code = "\n".join(lean_code(text))
        forbidden = re.search(r"\b(sorry|admit|axiom|unsafe|native_decide|opaque|extern|implemented_by|run_tac|sorryAx)\b|^partial ", code, re.M)
        if forbidden:
            fail(f"{module}: forbidden token {forbidden[0]}")
        check_public_docstrings(path, text)
        for line_number, line in enumerate(code.splitlines(), 1):
            match = PUBLIC_DECLARATION.match(line)
            if match:
                name = namespace + "." + match[2]
                require(name not in locations, f"duplicate declaration {name}")
                locations[name] = (module, line_number, match[1])
    commands = [f"import {NAMESPACE}.PaperInterface"]
    commands.extend(f"#print axioms {name}" for name in locations)
    commands.append("set_option pp.deepTerms true")
    commands.extend(f"#check @{name}" for name in locations)
    code = re.sub(r"/-.*?-/", "", audit.read_text(encoding="utf-8"), flags=re.S)
    require([s for s in code.splitlines() if s.strip()] == commands,
            "audit commands must cover every explicit declaration in source order")
    return locations


def manifest():
    data = json.loads((HERE / "claims.json").read_text(encoding="utf-8"), object_pairs_hook=unique)
    validate_metadata(data)
    return data


def validate_metadata(data):
    require(data["schema"] == "init-working-notes-lean-claims-v1", "wrong schema")
    require(len(data["claims"]) == 4 and len(data["standalone"]) == 2,
            "expected four comparisons and two separate results")
    require(data["reviewer_module"] == NAMESPACE + ".PaperInterface"
            and data["axiom_audit_module"] == NAMESPACE + ".Verification.AxiomAudit"
            and data["terminal_namespace"] == NAMESPACE, "invalid module metadata")


def rows():
    data = manifest()
    return data["claims"] + data["standalone"]


def terminal_digest(names, types):
    return digest("\n".join(types[name] for name in names))


def compare(title, expected, actual):
    for name in sorted(set(expected) | set(actual)):
        if name not in actual:
            fail(f"{title} mismatch for {name}: missing entry")
        if name not in expected:
            fail(f"{title} mismatch for {name}: unexpected entry")
        if expected[name] != actual[name]:
            fail(f"{title} mismatch for {name}")


def check_inventory(title, locations, observed):
    missing = sorted(set(locations) - set(observed))
    extra = sorted(set(observed) - set(locations))
    if missing or extra:
        fail(f"incomplete or unexpected {title}: {len(missing)} missing {missing[:2]}, "
             f"{len(extra)} extra {extra[:2]}")


def validate_records(data, locations, types, axioms):
    """Require the same checks on a proposed baseline and on its stored form."""
    validate_metadata(data)
    check_inventory("types", locations, types)
    check_inventory("axioms", locations, axioms)
    for name, value in types.items():
        # The standard printer hides proofs inside a local homomorphism.
        # Keep the four proof positions in the recorded text and its digest.
        visible = value
        if name == NAMESPACE + ".MinimalKillingModule.pullback_fixed_quotient":
            visible = visible.replace(
                "⟨ι m, ⋯⟩, map_zero' := ⋯, map_add' := ⋯ }; have hι₀_eq := ⋯;", "", 1
            )
        require(value.strip() and "⋯" not in visible, f"{name}: empty or truncated elaborated type")
    require(data["reviewer_modules"] == list(dict.fromkeys(v[0] for v in locations.values())),
            "wrong module list")
    machinery = set()
    for entry in data["machinery"]:
        name = entry["declaration"]
        require(name in locations and name not in machinery and entry["reason"].strip(),
                f"invalid machinery entry {name}")
        require(entry["terminal_digest"] == terminal_digest([name], types),
                f"{name}: signature changed")
        machinery.add(name)
    records = data["claims"] + data["standalone"]
    require(len({r["manuscript_label"] for r in data["claims"]}) == len(data["claims"]),
            "duplicate comparison label")
    require(len(records) == 6 and {r["module"] for r in records} == {v[0] for v in locations.values()},
            "each module requires one comparison or separate result")
    for i, row in enumerate(records):
        module = row["module"]
        for field in ("objects", "hypotheses", "conclusion", "proof_route", "cautions", "machinery_role"):
            require(row[field].strip(), f"{module}: missing {field}")
        if i < 4:
            require(row["coverage"] == "fragment", f"{module}: only fragment comparisons")
            require(row["statement_digest"] == digest(statement(row)), f"{module}: statement changed")
        else:
            require({"coverage", "manuscript_label", "source", "statement_digest"}.isdisjoint(row),
                    f"{module}: separate result cannot claim coverage")
        principal = row["declarations"]
        names = principal + [n for n in machinery if locations[n][0] == module]
        require(principal and len(names) == len(set(names)) and
                set(names) == {n for n, v in locations.items() if v[0] == module},
                f"{module}: unregistered or repeated declaration")
        require(all(locations[n][2] == "theorem" for n in principal),
                f"{module}: comparison requires theorems")
        require(row["terminal_digest"] == terminal_digest(principal, types), f"{module}: signature changed")
        require(row["source_sha256"] == digest(module_path(module).read_text(encoding="utf-8")),
                f"{module}: source changed")


def check(log=None):
    locations = source_inventory()
    axioms = expected_axioms()
    types = expected_types()
    validate_records(manifest(), locations, types, axioms)
    if log is not None:
        compare("axiom list", axioms, observed_axioms(log))
        compare("elaborated type", types, observed_types(log, NAMESPACE))
    return len(locations)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--source-only", action="store_true")
    mode.add_argument("--axiom-log", type=Path)
    args = parser.parse_args()
    try:
        count = check(args.axiom_log)
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        sys.exit(f"Formal check failed: {exc}")
    mode_name = "source only" if args.source_only else "source and captured audit"
    print(f"Checked {count} named declarations, four fragment comparisons and two separate results ({mode_name}).")
