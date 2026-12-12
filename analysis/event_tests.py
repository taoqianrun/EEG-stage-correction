"""Table 2: two paired-method samples, each tested against a zero contrast."""
import argparse
import csv
import random
from statistics import mean

if __package__:
    from .stage_audit import DEFAULT, load_events
    from .table_io import label
else:
    from stage_audit import DEFAULT, load_events
    from table_io import label


def percentile(values, q):
    ordered = sorted(values)
    rank = (len(ordered) - 1) * q
    low = int(rank)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (rank - low) * (ordered[high] - ordered[low])


def primary(path=DEFAULT, *, synthetic=False):
    groups = load_events(path, synthetic=synthetic, primary_only=True)
    rng = random.Random(20261113)
    results = {}
    # One RNG stream in A-then-B order, matching the archived computation.
    for method in ("A", "B"):
        group = groups[method, "shift"]
        x = [group[key]["own_R0"] for key in sorted(group)]
        n = len(x)
        boot = [sum(rng.choices(x, k=n)) / n for _ in range(5000)]
        threshold = abs(sum(x)) - 1e-14
        hits = sum(abs(sum(k * rng.choice([-1, 1]) for k in x)) >= threshold
                   for _ in range(10000))
        results[method] = dict(mean=mean(x), positive=sum(k > 0 for k in x),
                               lower=percentile(boot, .025), upper=percentile(boot, .975),
                               raw=(hits + 1) / 10001)
    adjusted = 0
    for j, method in enumerate(sorted(results, key=lambda m: results[m]["raw"])):
        adjusted = max(adjusted, min(1, (2 - j) * results[method]["raw"]))
        results[method]["holm"] = adjusted
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", default=DEFAULT,
                        help="Path to stage_terms.csv (default: next to this script).")
    parser.add_argument("--synthetic", action="store_true", help="Require SYN example IDs.")
    args = parser.parse_args()
    label(args.synthetic)
    try:
        for method, metrics in primary(args.table, synthetic=args.synthetic).items():
            print(method, metrics)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
