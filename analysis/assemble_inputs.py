"""Join primary Method B measurements to authorized participant metadata by alias."""
import argparse
import csv
from pathlib import Path

if __package__:
    from .clinical_validation import FEATURES, as_measurement
    from .table_io import check_id, label, read_csv
else:
    from clinical_validation import FEATURES, as_measurement
    from table_io import check_id, label, read_csv


def indexed(path, columns, synthetic):
    result = {}
    for row in read_csv(path, ["alias", *columns]):
        alias = row["alias"]
        check_id(alias, synthetic)
        if alias in result:
            raise ValueError("Each source must contain one row per alias.")
        result[alias] = {k: row[k] for k in columns}
    return result


def assemble(features, metadata, output, *, synthetic=False):
    values = indexed(features, FEATURES[3:], synthetic)
    meta = indexed(metadata, [*FEATURES[:3], "mdd"], synthetic)
    if values.keys() != meta.keys():
        raise ValueError("Feature and metadata alias sets differ. No rows have been dropped.")
    if not synthetic and len(meta) != 47:
        raise ValueError("Expected all 47 rows for study replay.")
    records = []
    for key in sorted(meta):
        record = {"alias": key, **meta[key], **values[key]}
        if record["mdd"] not in ("0", "1"):
            raise ValueError("mdd is required and must be 0 or 1.")
        for column in FEATURES:
            as_measurement(record[column], column)
        records.append(record)
    if not synthetic and sum(int(r["mdd"]) for r in records) != 20:
        raise ValueError("The study metadata must include 20 cases and 27 controls.")
    with Path(output).open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["alias", *FEATURES, "mdd"])
        writer.writeheader()
        writer.writerows(records)
    return len(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("features")
    parser.add_argument("metadata")
    parser.add_argument("output", help="New private path for the joined input CSV.")
    parser.add_argument("--synthetic", action="store_true", help="Require SYN example IDs.")
    args = parser.parse_args()
    label(args.synthetic)
    try:
        count = assemble(args.features, args.metadata, args.output, synthetic=args.synthetic)
        print(f"Wrote {count} participants using matched aliases.")
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))
