"""Replay three participant-held-out logistic models on a fixed set of folds."""
import argparse
import csv
import math
from pathlib import Path

if __package__:
    from .table_io import check_id, label, read_csv
else:
    from table_io import check_id, label, read_csv

FEATURES = ("age", "sex_male", "education_years", "old_power", "old_slope")
SCOPES = ("20261115", "20261116", "20261117")
MODELS = (("D", [0, 1, 2]), ("O", [3, 4]), ("D+O", [0, 1, 2, 3, 4]))
HEADER = ("scope", "fold", "alias", "config", "prediction", "score")


def as_measurement(value, column):
    """Mark missing or non-finite measurements. Never estimate a population median here."""
    try:
        x = float(value or "nan")
    except ValueError:
        raise ValueError(f"Invalid numeric value in {column}.") from None
    if not math.isfinite(x):
        return math.nan
    if column == "sex_male" and x not in (0, 1):
        raise ValueError("Use 0/1 or a missing value for sex_male.")
    return x


def prepare(inputs, assignments, *, synthetic=False):
    people = sorted(read_csv(inputs, ["alias", *FEATURES, "mdd"]), key=lambda r: r["alias"])
    ids = [r["alias"] for r in people]
    for key in ids:
        check_id(key, synthetic)
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("Expected exactly one row per participant alias.")
    if any(r["mdd"] not in ("0", "1") for r in people):
        raise ValueError("mdd is required and must be 0 or 1.")
    y = [int(r["mdd"]) for r in people]
    if not synthetic and (len(ids) != 47 or sum(y) != 20):
        raise ValueError("The fixed study replay requires 47 participants, including 20 cases.")
    X = [[as_measurement(r[f], f) for f in FEATURES] for r in people]
    assignments_by_scope = {scope: {} for scope in SCOPES}
    for row in read_csv(assignments, ["scope", "fold", "alias"]):
        scope, fold, key = (row[k] for k in ("scope", "fold", "alias"))
        check_id(key, synthetic)
        if scope not in assignments_by_scope or key not in ids or not fold:
            raise ValueError("Unexpected scope, missing fold or unknown alias in splits.")
        lookup = assignments_by_scope[scope]
        if key in lookup:
            raise ValueError("Duplicate scope and alias in splits. Each person needs one fold.")
        lookup[key] = fold

    partitions = {"LOSO": ids}
    for scope, lookup in assignments_by_scope.items():
        if set(lookup) != set(ids) or len(set(lookup.values())) != 5:
            raise ValueError(f"{scope} needs five folds and one assignment for every alias.")
        partitions[scope] = [lookup[key] for key in ids]
    for scope, groups in partitions.items():
        for fold in sorted(set(groups)):
            train = [i for i, g in enumerate(groups) if g != fold]
            test = [i for i, g in enumerate(groups) if g == fold]
            if {y[i] for i in train} != {0, 1}:
                raise ValueError(f"{scope}: each training split must contain both classes.")
            if scope != "LOSO" and {y[i] for i in test} != {0, 1}:
                raise ValueError(f"{scope}: a five-fold test set lacks a class. AUROC undefined.")
            for j, feature in enumerate(FEATURES):
                if not any(math.isfinite(X[i][j]) for i in train):
                    raise ValueError(f"{scope}: all training values are missing for {feature}.")
    return ids, X, y, partitions


def replay(inputs, assignments, *, synthetic=False):
    ids, raw_X, labels, partitions = prepare(inputs, assignments, synthetic=synthetic)
    try:
        import numpy as np
        from sklearn.impute import SimpleImputer
        from sklearn.linear_model import LogisticRegression
        from sklearn.metrics import roc_auc_score
        from sklearn.pipeline import make_pipeline
        from sklearn.preprocessing import StandardScaler
    except ImportError as exc:
        raise RuntimeError("Install the classification dependencies with "
                           "python -m pip install -r requirements.txt in the project root. "
                           "The event-only demo uses Python's standard library.") from exc
    X, y = np.array(raw_X), np.array(labels)
    output = []
    for name, cols in MODELS:
        fold_aucs = []
        for scope, groups in partitions.items():
            group = np.asarray(groups)
            prediction = np.full(len(ids), np.nan)
            for fold in sorted(set(group)):
                test = group == fold
                model = make_pipeline(
                    SimpleImputer(strategy="median"), StandardScaler(),
                    LogisticRegression(C=1, class_weight="balanced", solver="lbfgs",
                                       tol=1e-10, max_iter=2000, random_state=20261106))
                model.fit(X[~test][:, cols], y[~test])
                prediction[test] = model.predict_proba(X[test][:, cols])[:, 1]
                if scope != "LOSO":
                    fold_aucs.append(roc_auc_score(y[test], prediction[test]))
            if not np.isfinite(prediction).all():
                raise ValueError("Missing or non-finite out-of-fold prediction.")
            for key, fold, score in zip(ids, group, prediction):
                output.append([scope, fold, key, name, int(score >= 0.5), score])
            if scope == "LOSO":
                print(name, "LOSO correct", int(sum((prediction >= 0.5) == y)),
                      "pooled AUROC %.4f" % roc_auc_score(y, prediction))
        print(name, "mean within-fold AUROC %.4f" % np.mean(fold_aucs))
    return output


def write_predictions(path, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(HEADER)
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", help="Authorized inputs.csv or the synthetic example.")
    parser.add_argument("splits", help="Fixed participant-level five-fold assignments.")
    parser.add_argument("output", type=Path, help="New path for predicted scores (never overwritten).")
    parser.add_argument("--synthetic", action="store_true", help="Require SYN example IDs.")
    args = parser.parse_args()
    label(args.synthetic)
    if args.output.exists():
        parser.error("Output exists. Choose a new path for the predictions.")
    try:
        rows = replay(args.inputs, args.splits, synthetic=args.synthetic)
        write_predictions(args.output, rows)
        print(f"Wrote {len(rows)} held-out predictions.")
    except (ValueError, OSError, csv.Error, RuntimeError) as exc:
        parser.error(str(exc))
