#!/usr/bin/env python3
"""Replay both frozen exact checkers without modifying the delivered files."""

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if not __debug__ or sys.flags.optimize:
        raise RuntimeError("Run without -O or -OO")
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / "manifest.json").read_text())
    if manifest.get("format") != "sha256-payload-v1":
        raise ValueError("Unknown manifest format")
    for name, expected in manifest["files"].items():
        path = root / name
        if path.resolve().parent != root or not path.is_file():
            raise ValueError(f"Invalid or missing payload path: {name}")
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Payload hash mismatch: {name}")
    expected_reverse = json.loads((root / "independent_exact_receipt.json").read_text())
    expected_forward = json.loads((root / "author_certificate.json").read_text())
    with tempfile.TemporaryDirectory(prefix="five-product-exact-") as directory:
        work = Path(directory)
        for name in ["refined_seed.json", "independent_exact_check.py", "certify_forward.py"]:
            shutil.copyfile(root / name, work / name)
        for name in ["independent_exact_check.py", "certify_forward.py"]:
            result = subprocess.run(
                [sys.executable, "-I", "-B", str(work / name)],
                cwd=work, capture_output=True, text=True, timeout=300,
            )
            if result.returncode:
                raise RuntimeError(f"{name} failed:\n{result.stdout}\n{result.stderr}")
        reverse = json.loads((work / "independent_exact_receipt.json").read_text())
        forward = json.loads((work / "author_certificate.json").read_text())
        for key, expected in expected_reverse.items():
            if key != "wall_seconds" and reverse.get(key) != expected:
                raise ValueError(f"Reverse mathematical receipt mismatch: {key}")
        for key, expected in expected_forward.items():
            if key not in ["cpu_seconds", "diagnostics_NOT_PROOF"] and forward.get(key) != expected:
                raise ValueError(f"Forward mathematical receipt mismatch: {key}")
        pairs = [
            ("F_canonical_sha256", "F24"),
            ("J_canonical_sha256", "J24x24"),
            ("full_output_canonical_sha256", "full33"),
        ]
        for rkey, fkey in pairs:
            if reverse[rkey] != forward["canonical_hashes"][fkey]:
                raise ValueError(f"Independent array disagreement: {fkey}")
        output_hash = hashlib.sha256((work / "full_output_exact.json").read_bytes()).hexdigest()
        if output_hash != expected_forward["full_output_file_sha256"]:
            raise ValueError("Full exact output file mismatch")
    print(json.dumps({
        "result": "PASS",
        "payload_files_checked": len(manifest["files"]),
        "independent_exact_checkers": 2,
        "all_mathematical_receipt_fields_match": True,
        "complete_rational_arrays_match": ["F24", "J24x24", "full33"],
        "seed_sha256": reverse["seed_sha256"],
        "scope": "Exact order23 contact and nonsingular differential; see manuscript for full-coefficient closure and upper bound.",
    }, indent=2))


if __name__ == "__main__":
    main()
