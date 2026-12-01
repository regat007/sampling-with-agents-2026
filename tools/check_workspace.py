#!/usr/bin/env python3
"""Check workspace metadata and one synthetic fixture, without network access."""

from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path, PureWindowsPath
from urllib.parse import urlsplit


ROOT = Path(__file__).resolve().parent.parent
REQUIRED_FILES = (
    "README.md",
    "AGENTS.md",
    "docs/access-and-setup.md",
    "challenges/_template/README.md",
    "challenges/_template/files.csv",
)
FIELDS = (
    "path_or_url", "description", "source_owner", "version",
    "participant_sharing", "external_ai_use", "public_release", "status", "notes",
)
PERMISSION_FIELDS = ("participant_sharing", "external_ai_use", "public_release")
PERMISSIONS = {"approved", "restricted", "pending"}
STATUSES = {"ready", "pending"}
FIXTURE = "challenges/access-check/input.json"


def contained(path: Path) -> bool:
    """Resolve symlinks before deciding whether a path remains in this repository."""
    try:
        path.resolve().relative_to(ROOT)
        return True
    except (OSError, RuntimeError, ValueError):
        return False


def git_revision() -> str | None:
    try:
        top = subprocess.run(
            ["git", "-C", str(ROOT), "rev-parse", "--show-toplevel"],
            capture_output=True, text=True, timeout=5, check=False,
        )
        if top.returncode or Path(top.stdout.strip()).resolve() != ROOT:
            return None
        head = subprocess.run(
            ["git", "-C", str(ROOT), "rev-parse", "--verify", "HEAD"],
            capture_output=True, text=True, timeout=5, check=False,
        )
        return head.stdout.strip() if head.returncode == 0 else None
    except (OSError, ValueError, subprocess.TimeoutExpired):
        return None


def check_manifests(report: dict) -> None:
    errors, warnings = report["errors"], report["warnings"]
    counts = report["counts"]
    local_paths, existing_paths = set(), set()
    manifests = sorted(
        p for p in (ROOT / "challenges").glob("*/files.csv")
        if p.parent.name != "_template"
    )
    counts["manifests"] = len(manifests)
    if not manifests:
        warnings.append("No challenge manifests found outside _template.")

    for manifest in manifests:
        name = manifest.relative_to(ROOT).as_posix()
        if not contained(manifest):
            errors.append(f"{name}: manifest resolves outside the repository.")
            continue
        try:
            with manifest.open(encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle, strict=True)
                if reader.fieldnames != list(FIELDS):
                    errors.append(f"{name}: CSV header must be exactly {','.join(FIELDS)}.")
                    continue
                for raw in reader:
                    label = f"{name}:{reader.line_num}"
                    if None in raw or any(value is None for value in raw.values()):
                        counts["manifest_entries"] += 1
                        errors.append(f"{label}: row has the wrong number of fields.")
                        continue
                    row = {key: value.strip() for key, value in raw.items()}
                    if not any(row.values()):
                        continue
                    counts["manifest_entries"] += 1
                    status = row["status"]
                    if status not in STATUSES:
                        errors.append(f"{label}: status must be ready or pending.")
                    elif status == "pending":
                        warnings.append(f"{label}: input is pending.")

                    for field in PERMISSION_FIELDS:
                        value = row[field]
                        if value not in PERMISSIONS:
                            errors.append(
                                f"{label}: {field} must be approved, restricted or pending."
                            )
                        elif value != "approved":
                            warnings.append(f"{label}: {field} is {value}.")
                    for field in ("description", "source_owner", "version"):
                        if not row[field]:
                            destination = warnings if status == "pending" else errors
                            destination.append(f"{label}: {field} is missing.")

                    value = row["path_or_url"]
                    result = {"manifest": name, "line": reader.line_num,
                              "path_or_url": value}
                    report["file_checks"].append(result)
                    if not value:
                        result["result"] = "missing_path"
                        destination = warnings if status == "pending" else errors
                        destination.append(f"{label}: path_or_url is missing.")
                        continue
                    try:
                        parsed = urlsplit(value)
                        if parsed.scheme.lower() in {"http", "https"}:
                            if not parsed.hostname:
                                raise ValueError("HTTP(S) URL has no hostname")
                            result["result"] = "external_not_checked"
                            counts["external_urls"] += 1
                            continue
                        if parsed.scheme or value.startswith("//"):
                            raise ValueError("only HTTP(S) URLs and repo-relative file paths are supported")
                        path = Path(value)
                        if path.is_absolute() or PureWindowsPath(value).drive or "\\" in value:
                            raise ValueError("use a repo-relative path with forward slashes")
                        target = ROOT / path
                        if not contained(target):
                            raise ValueError("path resolves outside the repository")
                        resolved = target.resolve()
                        local_paths.add(resolved)
                        if target.is_file():
                            existing_paths.add(resolved)
                            result["result"] = "present"
                        else:
                            result["result"] = "missing_or_not_file"
                            destination = warnings if status == "pending" else errors
                            destination.append(f"{label}: {value} is missing or is not a file ({status}).")
                    except (OSError, RuntimeError, ValueError) as exc:
                        result["result"] = "invalid_path_or_url"
                        errors.append(f"{label}: {exc}.")
        except (OSError, UnicodeError, csv.Error) as exc:
            errors.append(f"{name}: cannot read manifest: {exc}.")

    counts["local_files"] = len(local_paths)
    counts["existing_local_files"] = len(existing_paths)


def check_synthetic_fixture(report: dict) -> None:
    """This is the only data file whose contents the checker reads."""
    path = ROOT / FIXTURE
    report["access_check"] = "failed"
    try:
        if path.is_symlink() or not contained(path):
            raise ValueError("fixture must be a regular repository file, not a symlink")
        with path.open(encoding="utf-8") as handle:
            data = json.load(handle)
        if not isinstance(data, dict):
            raise ValueError("fixture must be a JSON object")
        if data.get("record_id") != "SWA-ACCESS-2026-01":
            raise ValueError("unexpected record_id")
        if data.get("purpose") != "technical_access_check":
            raise ValueError("unexpected purpose")
        values = data.get("values")
        if not isinstance(values, list) or any(
            isinstance(value, bool) or not isinstance(value, (int, float))
            or not math.isfinite(value) for value in values
        ):
            raise ValueError("values must be a list of finite numbers")
        if values != [1, 2, 3, 4]:
            raise ValueError("fixture values must be [1, 2, 3, 4]")
        expected = data.get("expected_sum")
        if isinstance(expected, bool) or not isinstance(expected, (int, float)) or expected != 10:
            raise ValueError("expected_sum must be 10")
        total = sum(values)
        report["access_check_details"] = {
            "record_id": data["record_id"], "computed_sum": total, "expected_sum": expected,
        }
        if total != expected:
            raise ValueError("computed sum does not match expected_sum")
        report["access_check"] = "passed"
    except (OSError, UnicodeError, ValueError, OverflowError) as exc:
        report["errors"].append(f"{FIXTURE}: access check failed: {exc}.")


def main() -> int:
    report = {
        "checked_at_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "git_revision": git_revision(),
        "counts": {"required_files": len(REQUIRED_FILES), "manifests": 0,
                   "manifest_entries": 0, "local_files": 0,
                   "existing_local_files": 0, "external_urls": 0},
        "file_checks": [], "errors": [], "warnings": [],
        "scientific_readiness": "not_assessed", "access_check": "failed",
    }
    for name in REQUIRED_FILES:
        path = ROOT / name
        if not contained(path) or not path.is_file():
            report["errors"].append(f"Required repository file is missing or invalid: {name}.")
    check_manifests(report)
    check_synthetic_fixture(report)
    report["status"] = "failed" if report["errors"] else "passed"

    output = ROOT / "outputs" / "workspace-check.json"
    try:
        if output.is_symlink() or not contained(output):
            raise ValueError("output path must remain within this repository and not be a symlink")
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    except (OSError, ValueError) as exc:
        report["errors"].append(f"Could not write outputs/workspace-check.json: {exc}.")
        report["status"] = "failed"
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 1 if report["errors"] else 0


if __name__ == "__main__":
    sys.exit(main())
