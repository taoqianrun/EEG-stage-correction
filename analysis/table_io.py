"""CSV validation shared by the study replay and the synthetic examples."""
import csv
import re
from pathlib import Path


def read_csv(path, required):
    """Read a UTF-8 CSV, allowing extra named fields but never shifted columns."""
    path = Path(path)
    if not path.is_file():
        raise ValueError(
            f"Missing input: {path}. See ANALYSIS.md for access and column names. "
            "For a data-free check run python run_demo.py from the repository root."
        )
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, strict=True)
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or any(not k.strip() for k in header):
            raise ValueError(f"{path.name}: empty or duplicate column name.")
        missing = set(required) - set(header)
        if missing:
            raise ValueError(f"{path.name}: missing columns: {', '.join(sorted(missing))}.")
        data = []
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path.name}: wrong number of fields at line {reader.line_num}.")
            data.append({k: value.strip() for k, value in row.items()})
    if not data:
        raise ValueError(f"{path.name}: no observations.")
    return data


def check_id(value, synthetic, *, event=False):
    if not value:
        raise ValueError("Empty case or alias.")
    if value.upper().startswith("SYN") != synthetic:
        raise ValueError(
            "Mixed or mislabeled data. Use --synthetic only for SYN-prefixed example IDs."
        )
    if synthetic:
        if not re.fullmatch(r"SYN[0-9]{3}", value) or value == "SYN000":
            raise ValueError("Use a three-digit SYN code starting with SYN001.")
    elif event:
        if not re.fullmatch(r"C(?:0[1-9]|[1-3][0-9]|4[01])", value):
            raise ValueError("Expected an ordered event case code C01 through C41.")
    elif not re.fullmatch(r"R[0-9]{3}", value) or value == "R000":
        raise ValueError("Expected the original three-digit R code for each recording.")


def label(synthetic):
    if synthetic:
        print("SYNTHETIC ONLY | Generated examples for software checks.")
