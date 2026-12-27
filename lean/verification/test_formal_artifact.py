#!/usr/bin/env python3
"""In-memory controls for source correspondence and captured audit checks."""

import contextlib
from pathlib import Path
import unittest
from unittest.mock import patch

import check_formal_artifact as gate
from refresh_claim_digests import refresh
from review_claim import render


class Controls(unittest.TestCase):
    def setUp(self):
        # A synthetic capture exercises parsing only. Nothing is written to disk.
        self.actual_types = gate.expected_types()
        self.files = {}
        read = Path.read_text

        def read_text(path, *args, **kwargs):
            if path in self.files:
                return self.files[path]
            return read(path, *args, **kwargs)

        def write_text(path, text, **kwargs):
            self.files[path] = text
            return len(text)

        self.enterContext(patch.object(Path, "read_text", read_text))
        self.enterContext(patch.object(Path, "write_text", write_text))
        self.names = list(gate.source_inventory())
        self.claims = gate.HERE / "claims.json"
        self.audit = gate.SOURCES / "Verification" / "AxiomAudit.lean"
        self.log = Path("synthetic-audit")
        self.source = gate.module_path(gate.rows()[0]["module"])
        prefix = "info: TavisRudd/Verification/AxiomAudit.lean:7:0: "
        self.files[self.log] = "\n".join(
            [f"{prefix}'{name}' depends on axioms: [propext]" for name in self.names[:-1]]
            + [f"{prefix}'{self.names[-1]}' does not depend on any axioms"]
            + [f"{prefix}@{name} : ∀ (n : ℕ),\n  n = n" for name in self.names]
            + ["Build completed successfully."]
        )
        refresh(self.log, [], True)

    @contextlib.contextmanager
    def changed(self, path, before, after):
        original = path.read_text()
        self.assertIn(before, original)
        with patch.dict(self.files, {path: original.replace(before, after, 1)}):
            yield

    def reject(self, path, before, after, message):
        with self.changed(path, before, after), self.assertRaisesRegex(ValueError, message):
            gate.check(self.log)

    def test_modes_and_readout(self):
        self.assertEqual(gate.check(), len(self.names))
        self.assertEqual(gate.check(self.log), len(self.names))
        for row in gate.rows():
            key = row.get("manuscript_label", row["module"])
            self.assertIn(row["declarations"][0], render(key, True))

    def test_source(self):
        self.reject(self.audit, "#print axioms", "-- #print axioms", "audit commands")
        self.reject(self.audit, "#check @", "#check ", "audit commands")
        self.reject(self.source, "/--", "/-", "non-doc comment")
        self.reject(self.source, "theorem ", "axiom ", "forbidden token")
        self.reject(self.source, "import ", "\nimport ", "source changed")
        self.reject(self.claims, '"fragment"', '"complete"', "only fragment")
        self.reject(self.claims, self.names[0], self.names[1], "invalid machinery entry|signature changed")
        row = gate.rows()[0]
        self.reject(gate.ROOT.parent / row["source"], r"\label{" + row["manuscript_label"] + "}",
                    r"\label{" + row["manuscript_label"] + "} changed", "statement changed")

    def test_inventory(self):
        self.reject(gate.EXPECTED_TYPES, "n = n", "n = 0", "signature changed")
        self.reject(gate.EXPECTED_TYPES, self.names[0], self.names[1], "duplicate")
        self.reject(gate.EXPECTED_AXIOMS, "propext", "unknown", "unapproved")
        self.reject(gate.EXPECTED_AXIOMS, self.names[0], self.names[1], "duplicate")

    def test_capture(self):
        self.reject(self.log, "propext", "Classical.choice", "axiom list mismatch")
        self.reject(self.log, "propext", "sorryAx", "unapproved")
        self.reject(self.log, "propext", "propext, propext", "repeated")
        self.reject(self.log, "n = n", "n = 0", "elaborated type mismatch")
        self.reject(self.log, "info:", "error:", "error diagnostic")
        self.reject(self.log, f"'{self.names[0]}'", f"'{self.names[1]}'", "log repeats")
        self.reject(self.log, f"@{self.names[0]}", f"@{self.names[1]}", "repeated elaborated")
        self.reject(self.log, "does not depend on any axioms", "", "axiom list mismatch")
        self.reject(self.log, f"@{self.names[0]}", "unrelated", "elaborated type mismatch")

    def test_invalid_refresh_never_replaces_baseline(self):
        for path, before, after, message in [
            (self.log, "n = n", "⋯", "truncated"),
            (self.claims, '"fragment"', '"complete"', "only fragment"),
        ]:
            with self.changed(path, before, after):
                snapshot = self.files.copy()
                with self.assertRaisesRegex(ValueError, message):
                    refresh(self.log, [], True)
                self.assertEqual(snapshot, self.files)

    def test_proof_elisions_only(self):
        name = gate.NAMESPACE + ".MinimalKillingModule.pullback_fixed_quotient"
        printed = self.actual_types[name]
        self.assertEqual(printed.count("⋯"), 4)
        self.assertEqual([k for k, t in self.actual_types.items() if "⋯" in t], [name])
        query = f"@{name} : ∀ (n : ℕ),\n  n = n"
        with self.changed(self.log, query, f"@{name} : {printed}"):
            refresh(self.log, [], True)
            self.reject(self.log, "map_zero' := ⋯", "map_zero' := rfl", "elaborated type mismatch")
            self.reject(self.log, printed, printed + " ⋯", "elaborated type mismatch")
            with self.changed(self.log, printed, printed + " ⋯"):
                with self.assertRaisesRegex(ValueError, "truncated"):
                    refresh(self.log, [], True)

    def test_selected_refresh(self):
        record = gate.rows()[0]
        refresh(self.log, [record["manuscript_label"]], False)
        with self.changed(self.log, f"@{self.names[-1]}", "unrelated"):
            with self.assertRaisesRegex(ValueError, "incomplete"):
                refresh(self.log, [], True)


if __name__ == "__main__":
    unittest.main()
