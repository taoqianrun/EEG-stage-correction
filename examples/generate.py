"""Create the bundled, artificial CSVs in a NEW directory. Standard library only."""
import argparse
import csv
import random
from pathlib import Path


def write(out, name, columns, records):
    with (out / f"synthetic_{name}.csv").open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(records)


def generate(out):
    out.mkdir(exist_ok=False)
    rng = random.Random(731)
    ids = [f"SYN{k:03d}" for k in range(1, 21)]
    # These are invented tabular examples, unrelated to the MATLAB test pulse.
    features, metadata, combined = [], [], []
    for i, key in enumerate(ids):
        age = 20 + rng.randrange(30) if i else ""
        sex = rng.randrange(2)
        years = 10 + rng.randrange(10)
        power = round(.01 * rng.random(), 7) if i else 0
        slope = round(.3 * rng.random(), 7) if i else 0
        target = i % 2
        features.append((key, power, slope))
        metadata.append((key, age, sex, years, target))
        combined.append((key, age, sex, years, power, slope, target))
    write(out, "features", ("alias", "old_power", "old_slope"), features)
    write(out, "metadata", ("alias", "age", "sex_male", "education_years", "mdd"),
          reversed(metadata))
    write(out, "inputs", ("alias", "age", "sex_male", "education_years",
                          "old_power", "old_slope", "mdd"), combined)
    splits = []
    for scope in ("20261115", "20261116", "20261117"):
        for group in (ids[::2], ids[1::2]):
            rng.shuffle(group)
            splits.extend((scope, i % 5 + 1, key) for i, key in enumerate(group))
    write(out, "splits", ("scope", "fold", "alias"), splits)

    # Algebraic examples, including a zero R0 case. No injection coefficients.
    rows = []
    for i, key in enumerate(ids[:12]):
        for method in ("A", "B"):
            for control in ("shift", "ordinary"):
                p = rng.randint(-30, 90) / 100
                r = rng.randint(-35, 40) / 100 if i else 0
                cross = rng.randint(-20, 20) / 100 if i else 0
                own = 4 * r
                rows.append((key, method, control, 5 + i % 4, round(own, 4), p, r,
                             cross, round(p + r + cross, 4), round(r + cross, 4)))
    write(out, "stage_terms", ("case", "method", "control", "events", "own_R0",
                               "P", "R0", "cross", "total", "net"), rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="New destination for synthetic data.")
    args = parser.parse_args()
    try:
        generate(args.directory)
    except OSError as exc:
        parser.error(str(exc))
