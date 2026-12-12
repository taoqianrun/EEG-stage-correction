"""Compare authorized replays with the printed results. No outputs are saved."""
import argparse
import csv
import math
from statistics import mean

from analysis.clinical_validation import MODELS, SCOPES, replay
from analysis.event_tests import primary
from analysis.stage_audit import audit, load_events
from analysis.table_io import read_csv


def check(name, actual, expected, decimals=None):
    """Use half the final printed unit, or require exact equality for counts."""
    if decimals is None:
        ok = actual == expected
    else:
        ok = math.isclose(actual, expected, rel_tol=0, abs_tol=0.5 * 10**(-decimals) + 1e-12)
    if not ok:
        raise ValueError(f"{name}: observed {actual}, expected {expected}. "
                         "Check file version, coding, order, precision and environment.")


def verify_events(table):
    groups = load_events(table)
    stats = primary(table)
    # Printed reference values are used only after estimation.
    reference = {
        "A": (-0.210, -0.536, 0.194, 0.29107, 10),
        "B": (2.433, 1.273, 3.906, 0.00020, 32),
    }
    for method, expected in reference.items():
        metrics = stats[method]
        for key, target, digits in zip(("mean", "lower", "upper", "holm", "positive"),
                                       expected, (3, 3, 3, 5, None)):
            check(f"Table 2 {method} {key}", metrics[key], target, digits)
    print("PASS | Table 2: both means, intervals, Holm p-values and positive counts.")
    audit(table)
    decomposition = {
        ("A", "shift"): (1.6681, .0116, .0062, 1.6859, .0178, 0, 10),
        ("A", "ordinary"): (1.8963, .0257, .0062, 1.9282, .0319, 0, 10),
        ("B", "shift"): (.9605, .4265, -.1248, 1.2622, .3017, 5, 32),
        ("B", "ordinary"): (1.1060, .4800, -.1281, 1.4579, .3519, 4, 33),
    }
    for key, expected in decomposition.items():
        rows = list(groups[key].values())
        for col, target in zip(("P", "R0", "cross", "total", "net"), expected[:5]):
            check(f"Table S31 {key} {col}", mean(r[col] for r in rows), target, 4)
        pos = [r for r in rows if r["R0"] > 0]
        check(f"Table S31 {key} count", sum(r["total"] < r["P"] for r in pos), expected[5])
        check(f"Table S31 {key} denominator", len(pos), expected[6])
    print("PASS | Table S31: all four rows of contrasts and counts.")


def verify_clinical(inputs, splits):
    rows = replay(inputs, splits)
    from sklearn.metrics import roc_auc_score
    labels = {r["alias"]: int(r["mdd"]) for r in read_csv(inputs, ["alias", "mdd"])}
    check("Number of participant predictions", len(rows), 564)
    check("Unique held-out predictions", len({(r[0], r[2], r[3]) for r in rows}), 564)
    # Config: TP, TN, FP, FN, balanced accuracy (%), LOSO AUROC, split AUROCs and mean.
    reference = {
        "D": (12, 20, 7, 8, 67.04, .6796, .7383, .7075, .7008, .7156),
        "O": (7, 22, 5, 13, 58.24, .4944, .5967, .5583, .6067, .5872),
        "D+O": (15, 21, 6, 5, 76.39, .7296, .7817, .7350, .7633, .7600),
    }

    def auc(subset):
        return roc_auc_score([labels[r[2]] for r in subset], [r[5] for r in subset])

    for model, _ in MODELS:
        subset = [r for r in rows if r[3] == model]
        loso = [r for r in subset if r[0] == "LOSO"]
        target = reference[model]
        counts = tuple(sum((labels[r[2]], r[4]) == pair for r in loso)
                       for pair in ((1, 1), (0, 0), (0, 1), (1, 0)))
        check(f"Table 3 {model} TP/TN/FP/FN", counts, target[:4])
        tp, tn, fp, fn = counts
        ba = 50 * (tp / (tp + fn) + tn / (tn + fp))
        check(f"Table 3 {model} balanced accuracy", ba, target[4], 2)
        check(f"Table 3 {model} AUROC", auc(loso), target[5], 4)
        fold_aucs = []
        for scope, expected in zip(SCOPES, target[6:9]):
            partition = [r for r in subset if r[0] == scope]
            values = [auc([r for r in partition if r[1] == fold])
                      for fold in sorted({r[1] for r in partition})]
            check(f"Table S28 {model} {scope}", mean(values), expected, 4)
            fold_aucs.extend(values)
        check(f"Table S28 {model} mean", mean(fold_aucs), target[9], 4)
    print("PASS | Table 3 (D, O, D+O) and Table S28. 564 predictions for 47 people.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events", help="Full authorized stage_terms.csv for Tables 2 and S31.")
    parser.add_argument("--inputs", help="Authorized inputs.csv for the three primary models.")
    parser.add_argument("--splits", help="Original splits.csv for the three primary models.")
    args = parser.parse_args()
    if bool(args.inputs) != bool(args.splits):
        parser.error("Specify both --inputs and --splits for the classification checks.")
    if not (args.events or args.inputs):
        parser.error("Give --events or --inputs with --splits. For synthetic data use run_demo.py.")
    try:
        if args.events:
            verify_events(args.events)
        if args.inputs:
            verify_clinical(args.inputs, args.splits)
    except (ValueError, RuntimeError, OSError, csv.Error) as exc:
        parser.error(str(exc))
