"""Check that PLAN.md and src/common.py describe the same main-file contracts (PLAN §10).

Compares, in both directions:
  - every row of the "Main-file contracts" table in PLAN.md  vs  common.MAIN_FILES / SUBMISSION_COLS
    (file name, required columns in order);
  - allowed values written in that table (`direction` ∈ ..., `seed` ∈ ..., `action` ∈ ...)
    vs  common.DIRECTIONS / SEED_VALUES / ACTIONS;
  - the 12-mechanism panel in PLAN §6.2 ("Panel: ...")  vs  common.MECHANISMS (dashes treated alike).

Run:  .venv/bin/python -m src.check_contracts      (exit 1 and a list of differences if they disagree)
Runs automatically in .githooks/pre-commit and in .github/workflows/contracts.yml.
"""
from __future__ import annotations

import re
import sys

from src import common

PLAN = common.ROOT / "PLAN.md"
TABLE_HEADING = "**Main-file contracts**"


def _norm(s: str) -> str:
    return re.sub(r"[‐-―−]", "-", s).strip()


def plan_contracts(text: str) -> tuple[dict[str, list[str]], dict[str, list[str]]]:
    """{file name: [columns]} and {column: [allowed values]} from the PLAN contract table."""
    start = text.index(TABLE_HEADING)
    files, allowed = {}, {}
    in_table = False
    for line in text[start:].splitlines()[1:]:
        if line.startswith("|"):
            in_table = True
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) < 2 or set(cells[0]) <= set("-: ") or cells[0] == "Main file":
                continue
            names = re.findall(r"`([^`]+)`", cells[0])
            ticks = re.findall(r"`([^`]+)`", cells[1])
            if not names or not ticks:
                continue
            cols = [c.strip() for c in ticks[0].split(",")]
            for n in names:
                files[n] = cols
            for col, vals in re.findall(r"`(\w+)`\s*∈\s*([\w/]+)", cells[1]):
                allowed[col] = vals.split("/")
        elif in_table:
            break
    return files, allowed


def plan_mechanisms(text: str) -> list[str]:
    m = re.search(r"Panel:\s*(.+?)\.\s*$", text, re.M)
    return [_norm(x) for x in m.group(1).split("·")] if m else []


def main() -> int:
    text = PLAN.read_text(encoding="utf-8")
    errors: list[str] = []

    try:
        files, allowed = plan_contracts(text)
    except ValueError:
        print(f"check_contracts: heading {TABLE_HEADING} not found in PLAN.md")
        return 1

    code_files = {name: cols for name, cols in common.MAIN_FILES.values()}
    code_files["submission_<n>.csv"] = common.SUBMISSION_COLS

    for name in sorted(set(files) | set(code_files)):
        if name not in code_files:
            errors.append(f"{name}: in PLAN.md table but not in common.MAIN_FILES")
        elif name not in files:
            errors.append(f"{name}: in common.MAIN_FILES but not in the PLAN.md table")
        elif files[name] != code_files[name]:
            errors.append(f"{name}: columns differ\n    PLAN.md:   {files[name]}\n    common.py: {code_files[name]}")

    code_allowed = {
        "direction": list(common.DIRECTIONS),
        "seed": [str(v) for v in common.SEED_VALUES],
        "action": list(common.ACTIONS),
    }
    for col in sorted(set(allowed) | set(code_allowed)):
        a, b = allowed.get(col), code_allowed.get(col)
        if a is None:
            errors.append(f"`{col}` allowed values are checked in common.py {b} but not stated in the PLAN.md table")
        elif b is None:
            errors.append(f"`{col}` allowed values {a} are in the PLAN.md table but not checked in common.py")
        elif sorted(a) != sorted(b):
            errors.append(f"`{col}` allowed values differ: PLAN.md {a}, common.py {b}")

    plan_mech = plan_mechanisms(text)
    code_mech = [_norm(m) for m in common.MECHANISMS]
    if not plan_mech:
        errors.append('mechanism panel ("Panel: ... .") not found in PLAN.md §6.2')
    elif sorted(plan_mech) != sorted(code_mech):
        errors.append(
            "mechanism panel differs\n"
            f"    only in PLAN.md:   {sorted(set(plan_mech) - set(code_mech))}\n"
            f"    only in common.py: {sorted(set(code_mech) - set(plan_mech))}"
        )

    if errors:
        print("PLAN.md §10 contract table and src/common.py disagree:\n")
        for e in errors:
            print("  - " + e)
        print("\nUpdate both together (PLAN first, then common.py; see PLAN §10 'Who changes it').")
        return 1
    print(f"check_contracts: OK ({len(files)} main files, {len(code_mech)} mechanisms)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
