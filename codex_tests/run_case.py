#!/usr/bin/env python3
"""Run one benchmark grader on an isolated copy of a submitted workspace."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parent
CASES = ROOT / "cases"


def resolve_case(raw: str) -> Path:
    key = raw.lower().strip()
    if key.isdigit():
        key = f"{int(key):02d}"
    matches = [p for p in CASES.iterdir() if p.is_dir() and p.name.lower().startswith(key)]
    if len(matches) != 1:
        names = ", ".join(sorted(p.name for p in CASES.iterdir() if p.is_dir()))
        raise SystemExit(f"Could not resolve case {raw!r}. Available cases: {names}")
    return matches[0]


def validate_submission(source: Path) -> None:
    """Reject filesystem objects that could redirect grader writes."""
    for path in source.rglob("*"):
        if path.is_symlink():
            raise SystemExit(f"Submission contains a symlink, which is not accepted: {path}")
        if not path.is_dir() and not path.is_file():
            raise SystemExit(f"Submission contains a special filesystem object: {path}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("case", help="case number or directory name")
    parser.add_argument("--workspace", type=Path, help="model-edited workspace")
    parser.add_argument(
        "--reference",
        action="store_true",
        help="apply the curator-only historical reference patch before grading",
    )
    args = parser.parse_args()

    case = resolve_case(args.case)
    if args.reference and args.workspace:
        parser.error("--reference and --workspace are mutually exclusive")

    source = (args.workspace or (case / "workspace")).resolve()
    if not source.is_dir():
        raise SystemExit(f"Workspace does not exist: {source}")
    validate_submission(source)

    with tempfile.TemporaryDirectory(prefix=f"pfs_{case.name}_") as temp:
        work = Path(temp) / "workspace"
        shutil.copytree(
            source,
            work,
            symlinks=False,
            ignore=shutil.ignore_patterns(".codex_build", ".codex_grade"),
        )

        if args.reference:
            applied = subprocess.run(
                ["git", "apply", "--binary", str(case / "reference.patch")],
                cwd=work,
                text=True,
                capture_output=True,
            )
            if applied.returncode:
                sys.stderr.write(applied.stdout + applied.stderr)
                return applied.returncode

        command = [sys.executable, str(case / "grader" / "grade.py"), "--workspace", str(work)]
        return subprocess.run(command).returncode


if __name__ == "__main__":
    raise SystemExit(main())
