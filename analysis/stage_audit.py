"""Participant-level contrasts on a common scale, with optional projections."""
import argparse
import csv
import math
from pathlib import Path
from statistics import mean, median

if __package__:
    from .table_io import check_id, label, read_csv
else:
    from table_io import check_id, label, read_csv

DEFAULT = Path(__file__).with_name("stage_terms.csv")
TERMS = ("own_R0", "P", "R0", "cross", "total", "net")
PROJECTIONS = ("beta_P", "beta_R0", "beta_T")


def number(value, column):
    try:
        result = float(value)
    except ValueError:
        raise ValueError(f"Expected a number in {column}.") from None
    if not math.isfinite(result):
        raise ValueError(f"Expected a finite value in {column}.")
    return result


def load_events(path=DEFAULT, *, synthetic=False, primary_only=False):
    """Check each pairing. Table 2 only requires individual shifted contrasts."""
    numeric = ("own_R0",) if primary_only else TERMS
    required = ["case", "method", "control", *numeric]
    if not primary_only:
        required.append("events")
    records = read_csv(path, required)
    groups = {}
    counts = {}
    for row in records:
        case, method, control = (row[k] for k in ("case", "method", "control"))
        check_id(case, synthetic, event=True)
        if method not in ("A", "B") or control not in ("shift", "ordinary"):
            raise ValueError("Expected method A/B and control shift/ordinary.")
        if primary_only and control != "shift":
            continue
        group = groups.setdefault((method, control), {})
        if case in group:
            raise ValueError("Duplicate case, method and control.")
        for key in numeric:
            row[key] = number(row[key], key)
        if "events" in row:
            n = number(row["events"], "events")
            if not n.is_integer() or n < 5 or counts.setdefault(case, int(n)) != n:
                raise ValueError("Expected a consistent event count >= 5 per case.")
            row["events"] = int(n)
        group[case] = row

    controls = ("shift",) if primary_only else ("shift", "ordinary")
    ids = set(groups.get(("A", "shift"), {}))
    if len(ids) < 2 or any(set(groups.get((m, c), {})) != ids
                           for m in ("A", "B") for c in controls):
        raise ValueError("At least two cases and the same case IDs in all groups are required.")
    if not synthetic:
        if len(ids) != 41 or (counts and sum(counts.values()) != 957):
            raise ValueError("Study replay expects 41 evaluation cases and 957 unique events.")
    return groups


def projection_summary(groups):
    """Use projections only when all three exist for every paired comparison."""
    records = [row for group in groups.values() for row in group.values()]
    if any(not row.get(k) for row in records for k in PROJECTIONS):
        print("Projections skipped: the full beta_P, beta_R0, beta_T triplet is "
              "unavailable. These columns require the separate known-addition assay.")
        return
    for method in ("A", "B"):
        shift = groups[method, "shift"]
        values = []
        for case, row in shift.items():
            other = groups[method, "ordinary"][case]
            triple = [number(row[k], k) for k in PROJECTIONS]
            if any(abs(v - number(other[k], k)) >= 1e-9 for k, v in zip(PROJECTIONS, triple)):
                raise ValueError("Projection values differ between controls.")
            if abs(triple[0] + triple[1] - triple[2]) >= 1e-9:
                raise ValueError("Expected beta_P + beta_R0 = beta_T.")
            values.append(triple)
        print(method, "native mean signed projections P, R0, T",
              *(f"{mean(col):.6f}" for col in zip(*values)))
        print("|beta_P| > |beta_R0|", sum(abs(p) > abs(r) for p, r, _ in values), "/", len(values))


def audit(path=DEFAULT, *, synthetic=False, projections=True):
    groups = load_events(path, synthetic=synthetic)
    for method in ("A", "B"):
        for control in ("shift", "ordinary"):
            records = list(groups[method, control].values())
            for row in records:
                if abs(row["P"] + row["R0"] + row["cross"] - row["total"]) >= 1e-9:
                    raise ValueError("Expected P + R0 + cross = total on the common scale.")
                if abs(row["total"] - row["P"] - row["net"]) >= 1e-9:
                    raise ValueError("Expected total - P = net.")
                if ((row["R0"] > 0) != (row["own_R0"] > 0) or
                        (row["R0"] < 0) != (row["own_R0"] < 0)):
                    raise ValueError("Inconsistent signs across R0 denominators.")
            positive = [r for r in records if r["R0"] > 0]
            print(method, control, "participants", len(records),
                  "events", sum(r["events"] for r in records))
            print("own_R0, P, R0, K, T, T-P means",
                  *(f"{mean(r[k] for r in records):.6f}" for k in TERMS))
            x = [r["cross"] for r in records]
            loo = [(sum(x) - v) / (len(x) - 1) for v in x]
            print("K median %.6f, range of means omitting one person %.6f to %.6f"
                  % (median(x), min(loo), max(loo)))
            print("T < P among positive R0 contrasts",
                  sum(r["total"] < r["P"] for r in positive), "/", len(positive))
    if projections:
        projection_summary(groups)
    else:
        print("Projections skipped by request (--events-only).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path, nargs="?", default=DEFAULT,
                        help="Path to stage_terms.csv (default: next to this script).")
    parser.add_argument("--synthetic", action="store_true", help="Require SYN example IDs.")
    parser.add_argument("--events-only", action="store_true", help="Ignore all beta columns.")
    args = parser.parse_args()
    label(args.synthetic)
    try:
        audit(args.table, synthetic=args.synthetic, projections=not args.events_only)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
