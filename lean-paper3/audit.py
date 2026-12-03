"""Validate the Lean axiom report against the explicit pilot source inventory.

This is a deliberately restricted source convention, not a general Lean parser.
The pilot must use top-level, one-line 'theorem name' declaration headers.
"""
import re
import sys
from pathlib import Path

ALLOW = {"propext", "Classical.choice", "Quot.sound"}
PREFIX = "StructuralSpectralRigidity."
SOURCE = Path("src/StructuralSpectralRigidity.lean")

def inventory(source):
    names = re.findall(r"^theorem\s+([A-Za-z_]\w*)\b", source, re.M)
    # Reject unsupported declaration forms rather than silently ignoring them.
    stripped = re.sub(r"/-.*?-/", "", source, flags=re.S)
    stripped = re.sub(r"--[^\n]*", "", stripped)
    headers = re.findall(r"\b(?:theorem|lemma)\s+([A-Za-z_]\w*)", stripped)
    if not names or len(names) != len(set(names)) or sorted(names) != sorted(headers):
        raise ValueError("unsupported or duplicate theorem declaration")
    return {PREFIX + n for n in names}

def validate(expected, report):
    pattern = r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]"
    matches = re.findall(pattern, report, re.S)
    matches += [(n, "") for n in re.findall(r"'([^']+)' does not depend on any axioms", report)]
    seen = {}
    for name, raw in matches:
        if name in seen:
            raise ValueError("duplicate audit: " + name)
        deps = {a.strip() for a in raw.split(",") if a.strip()}
        if deps - ALLOW:
            raise ValueError(f"{name}: forbidden axioms {sorted(deps - ALLOW)}")
        seen[name] = deps
    if set(seen) != expected:
        raise ValueError(f"missing={sorted(expected-set(seen))}; unexpected={sorted(set(seen)-expected)}")
    return seen

def self_test():
    name = PREFIX + "fixture"
    expected = {name}
    good = f"'{name}' depends on axioms: [propext,\n Classical.choice, Quot.sound]"
    validate(expected, good)
    for bad in ("", good + "\n" + good,
                good.replace("propext", "sorryAx"),
                good.replace("propext", "Fixture.custom")):
        try:
            validate(expected, bad)
        except ValueError:
            continue
        raise AssertionError("negative audit fixture unexpectedly accepted")
    print("Audit parser negative fixtures passed")

if __name__ == "__main__":
    self_test()
    if len(sys.argv) != 2:
        raise SystemExit("usage: python3 audit.py AXIOM_REPORT")
    expected = inventory(SOURCE.read_text())
    seen = validate(expected, Path(sys.argv[1]).read_text())
    print(f"PASS: {len(seen)}/{len(expected)} source-inventoried theorems; standard axioms only")
