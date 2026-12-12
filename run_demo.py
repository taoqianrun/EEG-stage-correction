"""Exercise analysis entry points on bundled artificial examples only."""
import argparse
import csv
import math
import tempfile
from pathlib import Path

from analysis.assemble_inputs import assemble
from analysis.clinical_validation import replay, write_predictions
from analysis.event_tests import primary
from analysis.stage_audit import audit
from analysis.table_io import label, read_csv

EXAMPLES = Path(__file__).resolve().parent / "examples"


def demo(events_only=False):
    label(True)
    stage = EXAMPLES / "synthetic_stage_terms.csv"
    print("12 artificial cases. No EEG or clinical files are opened.")
    results = primary(stage, synthetic=True)
    for method, metrics in results.items():
        print(method, metrics)
        if not (0 < metrics["raw"] <= metrics["holm"] <= 1):
            raise ValueError("Unexpected p-value range.")
    audit(stage, synthetic=True)
    if events_only:
        print("PASS | Synthetic events only.")
        return

    with tempfile.TemporaryDirectory(prefix="synthetic-eeg-") as tmp:
        inputs = Path(tmp) / "synthetic_inputs.csv"
        predictions = Path(tmp) / "synthetic_predictions.csv"
        n = assemble(EXAMPLES / "synthetic_features.csv", EXAMPLES / "synthetic_metadata.csv",
                     inputs, synthetic=True)
        if n != 20 or read_csv(inputs, []) != read_csv(EXAMPLES / inputs.name, []):
            raise ValueError("The alias join changed the synthetic inputs.")
        print("20 artificial rows. Scores below test the program only.")
        rows = replay(inputs, EXAMPLES / "synthetic_splits.csv", synthetic=True)
        write_predictions(predictions, rows)
        reread = read_csv(predictions, ["scope", "alias", "config", "score"])
        keys = {(r["scope"], r["alias"], r["config"]) for r in reread}
        if len(keys) != 240 or len(reread) != 240:
            raise ValueError("Expected 20 rows x 4 partitions x 3 models.")
        if any(not math.isfinite(float(r["score"])) or not 0 <= float(r["score"]) <= 1
               for r in reread):
            raise ValueError("Invalid classification score.")
    print("PASS | Synthetic events and 240 held-out predictions. No study data used.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events-only", action="store_true",
                        help="Use only the Python standard library and skip classification.")
    args = parser.parse_args()
    try:
        demo(args.events_only)
    except (OSError, ValueError, RuntimeError, csv.Error) as exc:
        parser.error(str(exc))
