"""Verify the tracked files against the SHA-256 manifest after extraction."""
import hashlib
from pathlib import Path


def verify():
    root = Path(__file__).resolve().parent
    lines = (root / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    verified = set()
    for line in lines:
        expected, name = line.split("  ", 1)
        path = (root / name).resolve()
        if not path.is_relative_to(root) or name in verified:
            raise ValueError(f"Invalid entry: {name}")
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Missing or changed file: {name}")
        verified.add(name)
    if "processor/inference_model.mat" not in verified:
        raise ValueError("The manifest does not include the frozen checkpoint.")
    print(f"PASS | {len(verified)} files verified, including processor/inference_model.mat.")


if __name__ == "__main__":
    try:
        verify()
    except (ValueError, OSError) as exc:
        raise SystemExit(str(exc)) from exc
