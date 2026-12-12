# Stage-specific EEG correction

**Software version 1.0.0** · MATLAB inference with a frozen checkpoint for Methods A and B · Python scripts for selected analyses

This repository accompanies *A stage-specific residual of adaptive EEG correction in eyes-closed recordings from participants with depression and healthy controls*.

Both methods retain the signal immediately before the final transient fit. This makes it possible to examine how the upstream correction and the fitted transient combine. Method A uses sparse-group estimation with bootstrap-informed strength control. Method B uses locally adaptive sparse-group unfolding.

## Start with the synthetic example

Use the repository root as the current folder in MATLAB. No data download is required for the example.

```matlab
run_smoke_test
```

The test generates a 16 s signal at 250 Hz with 128 channels. It loads the checkpoint, runs both methods, checks the output dimensions and finite values, and verifies the stage identity. A successful run prints a pass message for each method. This is an implementation check. It does not estimate any effect in participants.

Tested with MATLAB R2025a on Windows. Use Signal Processing Toolbox and Statistics and Machine Learning Toolbox. The MAT file contains compact MATLAB regression ensembles. Use MATLAB to load these objects. The optional Python analyses have separate requirements in [ANALYSIS.md](ANALYSIS.md).

## Inference on an authorized recording

Supply a continuous real numeric array named `raw128` with the 128 physical electrodes in E1 through E128 order, original reference, native amplitude scale and a sample rate of 250 Hz. Omit any extra all-zero reference row. For study measurements use the entire eyes-closed record and retain its original start time.

```matlab
addpath('processor')
cfg = struct('bandHz',[0.1 45],'notchHz',50,'averageReference',false);
X = ser.preprocess(raw128,250,cfg);
[R0,Y4,Y] = run_processor(X,'B');
P = X - Y4;
T = X - Y;
```

Use `'A'` in place of `'B'` for Method A. Keep `processor/+ser` as a package folder. Add its parent directory to the MATLAB path.

| Symbol | Meaning |
| --- | --- |
| X | Prepared input EEG |
| Y4 | EEG after upstream correction |
| Y | EEG after the final transient fit |
| P | Upstream correction, X − Y4 |
| R0 | Terminal increment, Y4 − Y |
| T | Total correction, X − Y = P + R0 |

R0 is defined by the fitting operation. The software does not assign an ocular origin to the fitted waveform or diagnose depression.

## Contents

- `processor/inference_model.mat` contains the trained parameters used for inference in both methods, including the reference transforms, Method B's unfolded parameters, six compact band-specific regression ensembles and fixed controls.
- `processor/run_processor.m`, `processor/recovery_terminal.m` and `processor/+ser/` implement the processing stages.
- `processor/component_features.m` computes relative low-frequency power and normalized absolute slope.
- `processor/stage_events.m` detects candidate events and computes contrast terms for both control schemes.
- `analysis/` provides scripts for event statistics, stage decomposition and the three principal participant-level classifiers. See [ANALYSIS.md](ANALYSIS.md) for required inputs.
- `SHA256SUMS.txt` lists the checksums of the software files in this distribution. The SHA-256 of the inference checkpoint is `409bbc8b00c985b3a33c58fc8077711bc65cfff812cb9866df2ff483c496e8e7`.

## Data and scope

The original EEG recordings are available through the [MODMA provider](http://modma.lzu.edu.cn/data/index/) under its access conditions. See [Cai et al., Scientific Data (2022)](https://doi.org/10.1038/s41597-022-01211-x) for the data description. The distribution excludes participant recordings, clinical labels, per-person outputs and split assignments. Request shareable derived inputs from the corresponding author under the conditions described in the manuscript.

This release provides frozen inference and selected analyses. It does not include the full training environment, intermediate training checkpoints, external comparator implementations or the complete controlled-addition simulator. The version number identifies the software release.

