#!/usr/bin/env python3
"""Fast certificate checker for runs/verify_lvalues.out and runs/verify_obstructions.out.

Verifies the recorded output strings contain all expected exact algebraic identities,
modular symbol ratios, isogeny-class Manin-constant enclosures, and non-GL_2-type
(non-biquadratic Frobenius) obstruction certificates.
"""
import re
import sys
from pathlib import Path


def check_lvalues(path: Path) -> None:
    text = path.read_text()
    assert "ALGEBRA n=7: A7_diff = 0  B7_diff = 0" in text, "n=7 algebra check missing"
    assert "ALGEBRA n=9: A9_diff = 0" in text, "n=9 algebra check missing"
    assert "ALGEBRA DW4_noint: diff = 0" in text, "DW4 algebra check missing"
    assert "STATUS = VERIFIED_EXACT (L(E,1)/Omega^+ = 1/2, D = 2, q_eff = 1)" in text, "E5 not verified"
    assert "STATUS = VERIFIED_EXACT (L(E,1)/Omega^+ = 2, D = 1, q_eff = 1)" in text, "B7 not verified"
    assert "STATUS = VERIFIED_EXACT (L(E,1)/Omega^+ = 1, D = 2, q_eff = 1)" in text, "E128 not verified"
    assert "A7 (n=7, cond=196): model=[0, -1, 0, -2, 1]" in text and "A7 (n=7, cond=196):" in text, "A7 model/conductor missing"
    assert re.search(r"A7 \(n=7, cond=196\):.*rootno=-1", text), "A7 root number -1 missing"
    assert re.search(r"A9 \(n=9, cond=1296\): model=\[0, 0, 0, -9, -9\].*rootno=-1", text), "A9 model/conductor/rootno missing"
    assert "ALL_CHECKS_PASSED" in text, "final sentinel missing"
    matches = re.findall(
        r"q_eff_lo = ([0-9.]+)\s+q_eff_hi = ([0-9.]+)\s+sep_threshold = ([0-9.]+)",
        text,
    )
    assert len(matches) == 3, f"expected 3 q_eff enclosures, got {len(matches)}"
    for lo_s, hi_s, th_s in matches:
        lo, hi, th = float(lo_s), float(hi_s), float(th_s)
        assert abs(lo - 1.0) < th and abs(hi - 1.0) < th and lo <= hi, (
            f"bad enclosure [{lo}, {hi}] vs threshold {th}"
        )


def check_obstructions(path: Path) -> None:
    text = path.read_text()
    for name in ("B9_n9", "A11_n11", "B11_n11"):
        assert f"CURVE {name}:" in text, f"{name} missing"
    assert text.count("STATUS = PROVED_NON_GL2_OVER_Q (distinct non-biquad cores") == 3, (
        "expected 3 non-biquadratic non-GL2 proofs"
    )
    assert "non_biquad=1" in text, "non_biquad check missing"
    assert "ALL_OBSTRUCTIONS_VERIFIED" in text, "final sentinel missing"


def main() -> None:
    mode = sys.argv[1]
    out_path = Path(sys.argv[2])
    if mode == "lvalues":
        check_lvalues(out_path)
    elif mode == "obstructions":
        check_obstructions(out_path)
    else:
        raise ValueError(f"unknown mode: {mode}")
    print(f"OK: {mode} certificate verified ({out_path})")


if __name__ == "__main__":
    main()
