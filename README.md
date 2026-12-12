# Stage-specific EEG correction

**Version 1.1.0** · MATLAB inference and Python analysis · Frozen checkpoint shared by Methods A and B

Code accompanying *A stage-specific residual of adaptive EEG correction in eyes-closed recordings from participants with depression and healthy controls*.

The processor saves the signal immediately before the final transient fit. This lets you measure the last correction separately and ask how it combines with earlier changes. Method A uses sparse-group estimation with bootstrap-informed strength control. Method B uses locally adaptive sparse-group unfolding.

## Start here

Extract the repository, keep the folder hierarchy intact and run commands from the project root. All examples below use generated inputs. No MODMA files, network connection or login are needed to run them once the software is installed.

| Goal | Command | Expected result |
| --- | --- | --- |
| Check the archive, including the trained weights | `python verify_files.py` | All listed files match the SHA-256 manifest |
| Test event statistics with standard Python | `python run_demo.py --events-only` | 12 synthetic cases, 78 unique candidate events and an explicit skip for absent projections |
| Test the event and classification scripts together | `python run_demo.py` | Matching IDs and 240 held-out predictions across three models on 20 artificial records |
| Check both MATLAB methods | `run_smoke_test` in MATLAB | Both methods pass the weak and strong pulse tests |
| Run the signal processing and measurement steps on one 260 s synthetic record | `[features,terms] = run_synthetic_record();` in MATLAB | One feature row and four event rows for the same recording |

The Python examples and MATLAB recording exercise different parts of the software. The artificial CSVs are independent of the MATLAB signal. The demo classifier scores have no clinical interpretation.

The event-only commands need Python 3.9 or later and use the standard library. Classification also needs NumPy, SciPy and scikit-learn. Install the classification packages in your chosen environment with `python -m pip install -r requirements.txt`. The MATLAB tests used R2025a, Signal Processing Toolbox and Statistics and Machine Learning Toolbox. See [environment and checks](ENVIRONMENT.md) for exact versions, test commands and expected output.

## Reproduce selected manuscript results

Use [the analysis guide](ANALYSIS.md) for the data dictionary, access conditions, missing-input messages and record-to-table workflow. For example, if you have the authorized event table, run the following command with its actual path.

```text
python verify_study.py --events ../private/stage_terms.csv
```

With all three authorized tables, use one command.

```text
python verify_study.py --events ../private/stage_terms.csv --inputs ../private/inputs.csv --splits ../private/splits.csv
```

The verifier computes results before comparing them with the printed values. It checks Table 2 and Table S31 for the event analysis, the D, R0 and D + R0 rows of Table 3 (coded D, O and D+O in the software), and the three models in Table S28. It reads local inputs and prints summary checks. It writes no individual predictions. The supplied examples use `SYN` identifiers and cannot be submitted to the study verifier as study records.

## What the processor returns

| Symbol | Definition |
| --- | --- |
| X | Prepared input EEG |
| Y4 | EEG after upstream correction, before the terminal fit |
| Y | EEG after the terminal fit |
| P | Upstream correction, X − Y4 |
| R0 | Terminal increment, Y4 − Y |
| T | Total correction, X − Y = P + R0 |

For one authorized complete 128-channel recording, with the original reference, native amplitudes and sampling rate of 250 Hz, run the following in MATLAB.

```matlab
addpath('processor')
cfg = struct('bandHz',[0.1 45],'notchHz',50,'averageReference',false);
X = ser.preprocess(raw128,250,cfg);
[R0,Y4,Y] = run_processor(X,'B');
P = X - Y4;
T = X - Y;
```

Use `'A'` in place of `'B'` to select Method A. Add only the parent of the `+ser` package to the MATLAB path. The function `measure_record.m` handles the full preprocessing, fixed intervals, B features and optional paired event analysis. Use [the batch reader](ANALYSIS.md#batch-processing-with-a-private-file-manifest) to check a private manifest, read each full recording and assemble both tables.

R0 is defined by the fitting operation. A nonzero value alone cannot establish an ocular source or identify depression.

## Frozen checkpoint and scope

- `processor/inference_model.mat` holds the reference transforms, eight bootstrap matrices, the six-layer Method B parameters, six compact regression ensembles (three per method) and the fixed controls. Both methods load this file directly. SHA-256: `409bbc8b00c985b3a33c58fc8077711bc65cfff812cb9866df2ff483c496e8e7`.
- Two recordings supplied 48 training pairs and two others supplied 24 validation pairs. Prototype training used 1–45 Hz without a notch. For this study the frozen processor was applied to 0.1–45 Hz EEG with a 49–51 Hz stop band. The six records used to develop event rules belong to the same 47-person cohort. The remaining 41 formed the internal event evaluation set.
- The package supports inference and the selected table comparisons above. It omits the training environment, intermediate training snapshots, external comparator implementations and the complete contamination simulator. The signed projections require separate known-addition results.
- Access original recordings through the [MODMA provider](http://modma.lzu.edu.cn/data/index/) under the provider's terms. See [Cai et al., Scientific Data (2022)](https://doi.org/10.1038/s41597-022-01211-x). The repository contains no study recordings, participant-level study tables, clinical labels, real split assignments or study identity mappings. See [analysis inputs](ANALYSIS.md#which-inputs-are-needed) for the role of the review materials.

## Citation and license

The [citation file](CITATION.cff) lists the software authors and version. Cite version 1.1.0 when reporting results from this package.

The project code, included trained parameters (`processor/inference_model.mat`), documentation and synthetic examples are distributed under the [MIT License](LICENSE). MATLAB and its toolboxes are separate dependencies covered by their own terms. Access to MODMA recordings and study-specific participant tables is governed separately. No rights to those data are granted here.

## Changes since 1.0.0

Version 1.1.0 adds checks for active and inactive terminal fits, a complete synthetic record, artificial analysis tables, input validation and study replay checks. It separates event decomposition from projection verification and treats non-finite predictors as missing within the original training-fold pipeline. The frozen checkpoint and all files under `processor/` are unchanged.
