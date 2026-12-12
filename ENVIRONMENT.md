# Running the checks

Use an extracted copy of the repository. Run shell commands from its root. The MATLAB and Python entry points can run independently.

## Python

The checksum, event-only and unit-test commands use the Python standard library. They were tested without installed site packages in Python 3.12.16. The scripts use Python 3.9 or later.

```text
python verify_files.py
python run_demo.py --events-only
python -m unittest discover -s tests -v
```

The event demo should report 12 artificial cases, 78 events per method and control, and shifted mean contrasts of approximately 0.086667 for A and 0.080000 for B. It skips projections because the demo has no injected signal. The final line starts with `PASS`. The test suite covers pairing, missing and duplicate inputs, zero values, invalid decompositions, scope/alias checks, class availability and projection handling.

### Classification

Use a dedicated Python environment. The following commands create an isolated environment on Windows without requiring a shell activation script.

```text
python -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements.txt
.venv\Scripts\python.exe run_demo.py
```

On macOS or Linux use `.venv/bin/python` for the last two commands. If your existing environment already has the required packages, run `python run_demo.py` directly.

The Windows classification replay used Python 3.14.2, NumPy 2.5.5, SciPy 1.18.1, scikit-learn 1.9.1, joblib 1.6.0 and threadpoolctl 3.8.0. [requirements-tested.txt](requirements-tested.txt) records those versions for a matching environment. [requirements.txt](requirements.txt) leaves version selection to the installer. The recorded versions describe the tested installation and do not establish minimum supported versions.

The full demo matches the feature and metadata aliases, checks the merged input table and verifies 240 unique held-out predictions. It writes temporary files only. The final line should read:

```text
PASS | Synthetic events and 240 held-out predictions. No study data used.
```

To regenerate the artificial CSVs in a new folder, run `python examples/generate.py ../synthetic-copy`. The generator uses only a local pseudo-random stream. It never reads study files. The shipped CSVs are the reference inputs for the demo.

## MATLAB

Use the repository root as MATLAB's current directory. Keep the `processor/+ser` folder intact. MATLAB R2025a on Windows was used for the checks, with Signal Processing Toolbox and Statistics and Machine Learning Toolbox. The checkpoint contains MATLAB compact regression objects. Loading the MAT with a generic array reader is insufficient for prediction.

```matlab
run_smoke_test
[features,terms] = run_synthetic_record();
```

The short check uses the original 16 s input and two 8 s inputs. On the original input, the upstream step changes the signal and the terminal fit can stay inactive. The weak and strong pulses separately exercise the two gate states. The following values summarize one reference run. They are regression diagnostics for these artificial inputs.

| Test | Method A | Method B |
| --- | ---: | ---: |
| Weak pulse, Frobenius norm of R0 | 0 | 0 |
| Strong pulse, Frobenius norm of R0 | 707.91 | 639.87 |
| Strong pulse, relative error in T = P + R0 | 1.29 × 10⁻¹⁶ | 1.04 × 10⁻¹⁶ |

The longer test processes 128 × 65,000 generated samples. The reference run found 10 candidate peaks and returned Method B power near 0.042287 and slope near 0.17805 s⁻¹. The function checks that both methods share the same candidates and controls, that the features are positive, and that the stage terms add up. These artificial pulses are software probes. No event detection accuracy is inferred from them.

## Reproducibility notes

The study checks compare counts exactly and numerical summaries to the last reported decimal using half-unit tolerances. The study results are separate from the synthetic tests. Solvers and floating-point libraries may vary across installations. Preserve the original input precision, participant order for sampling, fold assignments and normalization reference. Resolve any discrepancy before interpreting a changed result.

The checksum script checks every file listed in `SHA256SUMS.txt`, including the checkpoint. The manifest omits itself and does not inspect extra files. Run it on a fresh extraction. If a check fails after editing a file, compare with the original archive before running inference.
