# Two-phase HCV Screening

An R methods demonstration of sequential screening using anti-HCV and eight laboratory markers. All records are independently simulated. The data, thresholds and results must not be used for clinical decisions.

## Data

The fixed CSV contains 612 fictional records: 290 development records (48 RNA-positive), 125 held-out test records (21 RNA-positive) and 197 records in a separate simulated temporal cohort (41 RNA-positive). The cohort sizes, class counts and approximate marginal missingness patterns reflect aggregate design inputs. All measurement values, missingness indicators, record IDs and their ordering are generated anew. No original patient rows, dates, identifiers, hospital names or fitted parameters are included. The temporal cohort illustrates distribution shift; it is not a real external validation study.

`Alinity` denotes the simulated anti-HCV measurement. `R` is a binary RNA outcome. The laboratory markers are AFU, ALP, ALT, AST, DBIL, GGT, TBA and TBIL. `ID` and `cohort` are administrative fields and are never used as predictors. The Python generator uses only the standard library and regenerates the supplied CSV. Anti-HCV and the outcome are complete; laboratory markers may be missing. The simulated values are not validated clinical measurements.

## Workflow

```mermaid
flowchart TD
 A["Synthetic cohorts"] --> B["Development set"]
 A --> C["Held-out test set"]
 A --> D["Simulated temporal cohort"]
 B --> E["Stratified five-fold CV"]
 E --> F["Fit RF imputer on each training fold"]
 F --> G["Fit Phase 1 Youden threshold"]
 G --> H["Fit 36 Phase 2 logistic candidates and thresholds"]
 H --> I["Apply all locked fold rules to validation fold"]
 I --> J["Select candidate using development OOF results"]
 J --> K["Refit preprocessing and selected model on all development data"]
 K --> L["Lock imputer, models and thresholds"]
 L --> M["Evaluate locked model"]
 C --> M
 D --> M
```

1. **Exploration.** Verify the input schema and summarize observed development measurements by outcome. Report missingness and cohort counts; holdout summaries are exported after model locking.
2. **Fold-specific imputation.** In each training fold, initialize missing values using its medians. Fit sequential random forest regression models using observed targets and the other eight predictors; repeat for five iterations. Apply the stored medians and forests in the same order to the validation fold without updating any parameters. The outcome and administrative fields are excluded. Observed measurements are preserved. The same prepared fold is reused for all 36 candidates.
3. **Phase 1.** On each training fold, maximize sensitivity plus specificity minus one (Youden index) for anti-HCV, with higher values indicating higher risk. Ties favor the lower threshold. Records at or above the threshold are flagged; only records below it enter Phase 2.
4. **Phase 2.** Fit binomial logistic regression among the Phase 2 training records, using anti-HCV and either one of eight additional markers or one of 28 pairs. All measurement predictors use a fixed log1p transformation. Set the Phase 2 threshold to the minimum fitted probability among the Phase 2 training positives. This achieves 100% training sensitivity within that stage by construction, not a guarantee on unseen data.
5. **Selection.** Require successful fits, finite coefficients, nondegenerate training thresholds and complete validation predictions in all five folds. A minimal safeguard requires at least five records of each outcome class in Phase 2 training. Rank eligible candidates by fewest pooled OOF false negatives, fewer additional markers, higher pooled specificity, higher mean fold AUC, lower OOF Brier score and finally model name. A failed candidate is not rescued using the holdout data. OOF results are model-selection results, not independent validation of the selected model.
6. **Lock and evaluate.** Fit a new imputer on all development records and refit only the winning Phase 2 model and both thresholds. Fit an anti-HCV-only logistic comparator on all development records. Save the locked objects before evaluation. Apply them unchanged to the test and simulated temporal cohorts. Both rules use the development-derived Phase 1 cutoff for anti-HCV; the two-phase rule additionally flags Phase 2 records above its probability threshold.

## Performance and probability

The two-phase ranking score is 2 for Phase 1 alerts and the logistic probability for Phase 2 entrants. It expresses the priority of Phase 1 alerts and is used only for ranking/AUC. It is **not a probability**. The probability used for Brier score, log loss and calibration is the smoothed development event proportion for Phase 1 alerts and the logistic probability for Phase 2 entrants. For the comparator, raw anti-HCV is the ranking score and its fitted logistic probability is used for probability metrics.

Evaluation includes sensitivity, specificity, predictive values, accuracy, exact binomial 95% intervals, DeLong AUC intervals and a paired DeLong AUC comparison. The latter compares the defined rankings, not the operating thresholds. Calibration plots group predicted probabilities by quantiles, with ties kept together, and show pointwise binomial intervals for observed fractions. Calibration intercept and slope are evaluation-only summaries and do not adjust predictions. Phase 2 conditional results describe only entrants. Unstable calibration fits are reported as missing.

## Run

Open the repository root in R or Posit Cloud:

```r
source("install_packages.R")
Sys.setenv(SMOKE_TEST = "1")
source("run.R")
```

For full analysis, restart R and run:

```r
Sys.setenv(SMOKE_TEST = "0")
source("run.R")
```

Smoke mode uses 30 trees and one imputation iteration; full mode uses 300 trees and five iterations. Each executes the complete five-fold selection and two holdout assessments, with separate output directories. There are six imputer fits in total, not one per candidate. Smoke results are not the full-run results.

The analysis writes aggregate CSV tables, local row-level predictions, a locked R object, session information and six PNG figures. To regenerate figures without refitting, run:

```r
Sys.setenv(RESULT_DIR = "outputs", FIGURE_DIR = "outputs/figures")
source("05_visualization.R")
```

## Files

| File | Contents |
|---|---|
| `01_data.R` | Schema checks, fixed candidate list, folds and descriptive analysis |
| `02_imputation.R` | Training-only iterative RF imputation and frozen application |
| `03_models.R` | Thresholds, logistic models, probabilities and metrics |
| `04_evaluate.R` | Fold selection, paired ROC and calibration evaluation |
| `05_visualization.R` | Figures from saved analysis outputs |
| `run.R` | Complete analysis and export |
| `generate_demo.py` | Optional independent synthetic data generator |

## Example results

The full run used R 4.5.3, ranger 0.18.0 and pROC 1.19.1 in Posit Cloud. All 36 candidates completed all five folds (180 successful fits). Anti-HCV + AFU + ALP was selected by the prespecified ranking rule: 0 OOF false negatives, sensitivity 1.000, specificity 0.145 and mean fold AUC 0.759. These are model-selection metrics. The final development-derived Phase 1 threshold was 7.388 and the Phase 2 probability threshold was 0.032057. Phase 2 development included 195 records, of which 12 were RNA-positive.

| Cohort | Rule | AUC (95% CI) | Sensitivity | Specificity | PPV | NPV | FN | FP | Brier |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Held-out test | Anti-HCV alone | 0.741 (0.624–0.858) | 0.619 | 0.769 | 0.351 | 0.909 | 8 | 24 | 0.125 |
| Held-out test | Two-phase | 0.771 (0.685–0.858) | 1.000 | 0.192 | 0.200 | 1.000 | 0 | 84 | 0.124 |
| Simulated temporal | Anti-HCV alone | 0.805 (0.741–0.870) | 0.756 | 0.673 | 0.378 | 0.913 | 10 | 51 | 0.133 |
| Simulated temporal | Two-phase | 0.744 (0.673–0.816) | 0.976 | 0.103 | 0.222 | 0.941 | 1 | 140 | 0.143 |

The paired DeLong AUC difference (two-phase minus anti-HCV alone) was 0.030 (95% CI −0.041 to 0.102, P = 0.407) on the test set and −0.061 (95% CI −0.105 to −0.017, P = 0.007) in the simulated temporal cohort. The two-phase rule flagged 105 of 125 test records and 180 of 197 temporal records. It missed fewer simulated RNA-positive cases at the expense of substantially more false alerts. Test sensitivity of 100% has an exact 95% CI of 83.9–100%; it does not establish perfect sensitivity. The temporal ranking AUC was lower than that of anti-HCV alone. These results demonstrate the sensitivity–specificity trade-off under the stated selection rule, not superiority or clinical utility.

### Development cross-validation

![Candidate sensitivity and specificity](figures/candidate_selection.png)

### Held-out discrimination

![ROC curves and locked operating points](figures/heldout_roc.png)

### Calibration

![Grouped calibration](figures/calibration.png)

### Screening flow

![Stage-specific alert counts](figures/screening_flow.png)

### Phase 2 predictions

![Phase 2 probabilities and locked threshold](figures/phase2_probability.png)

### Missingness

![Missingness by cohort](figures/missingness.png)

Aggregate tables, ROC coordinates and the session record are preserved in `example_results/`. The six plots are unchanged outputs of the supplied full run. Row-level OOF and holdout prediction tables and the fitted RDS are not included. The standalone visualization script requires the local analysis outputs (including `detail.csv`); a full run recreates them. The session record includes unrelated packages present in the running R session; only ranger and pROC are required beyond base R for this workflow.

## Limitations

The simulated sample sizes and especially the number of Phase 2 events are small for evaluating many candidate models. The minimum-positive-probability threshold is sensitive to individual observations. Single RF imputation does not account for imputation uncertainty. The universal imputer uses other available laboratory markers; the number of markers retained in the logistic model is not necessarily the number of measurements needed for deployment. The staged probability model and its calibration are illustrative, not evidence of clinical utility. The confidence intervals condition on the fitted procedure, and the temporal cohort is synthetic. The validation sets are not used for tuning; there is no claim that the selected candidate is optimal or that any sensitivity target is guaranteed. The two-stage ordering gives all Phase 1 alerts equal priority.

This adaptation adds a fixed log1p transformation, fold-specific imputation, training-only candidate selection and a separate probability definition for calibration. It does not reproduce the original real-data results. The supplied scripts were executed in Posit Cloud, and the exported cohort counts, candidate selection, locked decisions, confusion matrices, AUCs and Brier scores were reconciled against the synthetic input and saved predictions. The code was left unchanged after that run; the repository includes the actual aggregate results and figures. The published package does not imply independent execution in another R environment.

Only synthetic data are intended for sharing. Confirm permission to distribute any adapted work-related methodology before publication. No redistribution license is asserted. Keep fitted model binaries and row-level predictions out of the public repository.
