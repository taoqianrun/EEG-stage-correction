# Analysis inputs

The synthetic test at the repository root runs without any of these inputs. The analyses below require the study data or authorized derived tables. Keep participant data outside the public repository.

## Feature extraction

After processing a complete record as described in the README, use the samples from 44 s up to but excluding 256 s.

```matlab
ix = 11001:64000;
[powerRatio,slope] = component_features(R0(:,ix),Y4(:,ix));
```

The primary feature pair uses Method B and Y4 as the reference. Use X as the second input for the common-reference comparisons. The three bipolar derivations are E128 minus E125, E25 minus E127, and E8 minus E126. The power ratio covers 0.5 Hz up to but excluding 4 Hz. The normalized absolute slope has units of inverse seconds.

## Candidate events

For recordings with at least 260 s of EEG, the detector uses the interval from 40 s up to but excluding 260 s. This includes context around the scoring interval.

```matlab
core = 10001:65000;
[rows,ev,sh,bg] = stage_events(X(:,core),Y4(:,core),R0(:,core),badChannels,code);
```

Supply the existing bad-channel indices as `badChannels` and the integer part of the study recording code as `code`. It determines the control seed. Event indices returned by this function are one-based relative to the beginning of the 40 s segment. The detector requires at least five candidate events. The outputs include the time-shift and ordinary-background contrasts, observed samples and two sets of 200 control draws.

## Statistical checks

Use Python 3.9 or newer for the standard-library event scripts. Copy the scripts to a separate private folder with the authorized input table. Run the following commands from that folder.

```text
python event_tests.py
python stage_audit.py
```

Both scripts use a file named `stage_terms.csv`. The checks correspond to the manuscript's internal evaluation sample and study-specific counts. Use the original participant order for exact Monte Carlo reproduction. Each evaluation participant contributes two methods and two controls.

| Column | Definition |
| --- | --- |
| case | Ordered participant code, identical across methods and controls |
| method | A or B |
| control | shift or ordinary |
| events | Number of candidate events in the recording, repeated for each row |
| own_R0 | Event contrast divided by that participant's mean R0 energy |
| P, R0, cross, total, net | Common-scale contrasts for the upstream correction, terminal fit, twice their cross-product, total correction and total minus upstream |
| beta_P, beta_R0, beta_T | Signed projections of the respective correction changes onto a known added contaminant, averaged over four conditions at native strength |

The projection columns come from a separate controlled-addition experiment. They cannot be computed from the natural event windows alone. The event test uses the own_R0 column for shifted controls. The stage audit checks the cross-term and projection identities. The code uses the original two-test family and the recorded resampling seed.

## Classification

Use NumPy and scikit-learn. Run the following command with authorized input and split files. The output path must be new.

```text
python clinical_validation.py inputs.csv splits.csv predictions.csv
```

The first table requires one row per participant with these columns.

```text
alias,age,sex_male,education_years,old_power,old_slope,mdd
```

Use the study alias, age, recorded male indicator (0 or 1), years of education, Method B power and slope normalized to Y4, and diagnostic group (1 for MDD and 0 for controls). Keep measured zeros. The split file requires `scope,fold,alias` for each of three five-fold partitions. The partition identifiers are 20261115, 20261116 and 20261117. Leave-one-participant-out assignments are constructed from the participant codes.

D denotes demographics, O denotes the two measured features and D+O uses both. The code fits preprocessing and model coefficients separately in each training split. It reports pooled leave-one-participant-out results and averages the 15 within-fold AUROCs across the three partitions.

