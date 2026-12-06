# Diagnostic delay in inflammatory bowel disease

Stata analyses of diagnostic delay, treatment initiation and surgery in Crohn’s disease (CD) and ulcerative colitis (UC). The main workflow uses the linked UK IBD BioResource analysis extract. Separate scripts cover selected survey analyses and an alternative diagnosis-era analysis.

**Analysis code maintained by Hosein Shabaninejad.** This working version corresponds to the 4 December 2026 manuscript draft. The UC colectomy analysis remains under review. See the [analysis guide](docs/analysis-guide.md) for definitions, checks and limitations.

## Data access

The repository contains code only. Participant data are held separately. Researchers need authorisation from the relevant data custodians to obtain the IBD BioResource and IBD UK benchmarking inputs. Access to the code does not confer access to the data.

Keep inputs and outputs in an approved research location outside this repository. Logs can contain file paths, small cell counts or individual records. Review any outputs before sharing them. The ignore file is a secondary precaution.

## Run the BioResource analyses

Use Stata 18 in a fresh session. The main workflow uses built-in commands. Some supplied modules retain Stata 15 version settings. Create an empty private results directory before starting. Replace the three example paths below with absolute paths on your computer.

```stata
cd "C:/Research/IBD-diagnostic-delay"
do "00_master.do" "D:/Private/BiOR data cleaned 12 Nov 2025.dta" "D:/Private/results"
```

The first argument is a linked, participant-level Stata extract with one row per participant and the derived fields described in the guide. The second is an existing results folder. Reusing it can overwrite previous results. The workflow modifies data in memory and leaves the source file unchanged. Close without saving changes to the original dataset.

Read `analysis.log` first. The run also produces a predictor CSV, separate Kaplan–Meier PDFs and diagnostic tables and plots in endpoint-specific folders. Inspect the plots alongside the statistical tests. A failed run can leave partial outputs. Restart in a fresh session and use a new output directory.

## Find an analysis

|Manuscript item|Script|Output|
|-|-|-|
|Cohort definition and treatment dates|[01\_prepare](stata/core/01_prepare.do)|Cohort counts, date checks and treatment endpoints|
|Selected Table 2 summaries and Figure 3|[02\_predictors](stata/core/02_predictors.do)|Missingness, descriptive tests, odds ratios and confidence intervals|
|Figures 2, 4 and 5|[03\_survival](stata/core/03_survival.do)|Cox models and individual Kaplan–Meier panels|
|CD surgical burden|[04\_surgery](stata/core/04_surgery.do)|Operation counts, procedure breakdowns and rank-sum tests|
|Figure 7C and UC sensitivity checks|[05\_uc\_checks](stata/core/05_uc_checks.do)|Recorded colectomy costs, UK projections and alternative eligibility analysis|
|Supplementary Tables 5–9|[Model scripts](stata/models/)|Diagnosis-year adjustment, proportional hazards checks and exploratory time-varying effects|

The [driver](stata/run.do) applies treatment corrections before fitting the models. It runs each time-varying analysis immediately after its corresponding diagnostic script because the latter creates the required sample indicators.

## Separate analyses

Selected upstream derivations are available for researchers with linked source fields. The scripts in [optional](stata/optional/) use different inputs and are excluded from the main run. See the guide before running them. The archived survey script needs review. The alternative era analysis uses separately reconstructed follow-up and should not be used to check the main models against identical estimates.

## Scope and verification

The starting point is an analysis-ready extract. Raw linkage, full benchmarking analyses, CD procedure-level costing and final graphic assembly are outside the supplied workflow. The exported plots show the underlying analyses and may differ in presentation from the published panels.

The six unadjusted post-diagnosis hazard ratios and corresponding participant and event counts were independently checked against the draft using the November extract. The complete Stata workflow still requires an end-to-end run in the authorised environment. See the guide for comparison values.

## Citation

Please cite the associated manuscript and specify the repository version or commit used. Publication details will be added when available.

