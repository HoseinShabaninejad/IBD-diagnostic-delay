# Analysis guide

[Return to README](../README.md)

## Starting data and scope

Use the linked November 2025 BioResource extract or an equivalent authorised file. Retain Stata numeric coding and date units. The original working file mixed raw merges, manual checks, different data versions and exploratory models. The main workflow starts after linkage, eligibility assessment and initial coding. It does not rebuild the extract from raw clinical forms. The two study sources must remain separate.

The draft includes 3,831 participants with CD and 3,710 with UC, including participants classified with IBD unclassified in the UC group. The exposure is elapsed time from symptom onset to diagnosis. In the benchmarking survey, some intervals instead begin at first healthcare contact. Check the time origin for each comparison.

## Input definitions

| Fields | Meaning |
|---|---|
| diagnosis, delayed_dx | Disease 1 CD or 2 UC. Delay 0 under seven months or 1 at least seven months. |
| delay_cat_combined | Harmonised interval category. Codes 1 and 2 map to timely diagnosis, code 3 to delay. The original derivation combined available month intervals, qualifying year-only records and inception categories. A category alone does not provide an exact event time. |
| time_to_diagnosis_months, time_to_diagnosis_year, time_to_diagnosis_total_months, diag_event | Available month and year differences, combined interval in months and diagnosis indicator. The numerical interval prioritises months and otherwise uses 12 times the year difference. Check zero and unavailable times separately. |
| ibd_diag_date, ibd_diag_date_day, ibd_diag_year, consent_date | Stata monthly diagnosis date, first day of that month as a daily date, calendar year and derived daily follow-up date. The year may be available without the month. |
| age_group, gender, smoking_history | Age bands 16–24, 25–39, 40–59 and 60+ coded 1–4. Sex 0 male and 1 female. Smoking 1 never, 2 current and 3 former. |
| location_combined_CD, behaviour_CD, perianal_CD_bin, perianal_CD | Stored location codes 4, 3, 2 and 1 correspond to L1, L2, L3 and L4 respectively. Behaviour codes 1–3 represent B1–B3. Binary perianal status is derived from source codes 1 yes and 2 no. |
| max_extent_UC, max_extent_UC_final | Source extent 1, 2–3 and 4–5 map to E1, E2 and E3. |
| disease_duration, Immunosuppressants, n_biologics_final | Duration in years, recorded immunosuppressant use and recorded biologic count category. |
| first_immuno_date, first_biologic_date | Earliest recorded treatment start dates in Stata daily units. Check upstream date derivation before changing endpoints. |
| Infliximab, Adalimumab, Golimumab, Vedolizumab, Ustekinumab | Five biologic use indicators. One denotes recorded use and zero denotes recorded non-use. |
| time_to_surg_years, surg1_typeT | Stored CD time in years and qualifying first surgery indicator. Only code 1 counts as failure in the draft model. |
| surg1_typeN through surg5_typeN, corresponding procedure fields, total_actual_surgery, all_surgN_missing | Operation slots, procedure flags, total operation count and indicator that all five classifications are unavailable. Major and day-case operations count once per slot. |
| colectomy_UC, colectomy_event, colectomy_time, time_to_colectomy | UC status, binary event indicator, operation year and stored analysis time in years. Unknown status remains missing. |

Use the supplied categories when reproducing the draft. An unavailable analytical category may reflect an original exclusion or recoding. Review source fields before describing every unavailable value as absent from the original form.

## Models and reference groups

- Figure 2 estimates diagnosis in UC relative to CD. Only positive follow-up enters Stata survival analysis. The graph shows cumulative diagnosis probability through ten years. Initial counts are 3,229 CD and 3,022 UC.
- Figure 3 uses separate disease models. Reference categories are age 16–24, male, never smoked, L1, B1, no perianal involvement and E1 where applicable. Univariable models use available observations. Multivariable models use complete cases and robust standard errors. Expected complete cases are 2,615 CD and 2,618 UC.
- The predictor CSV distinguishes raw Wald p-values from an illustrative Benjamini–Hochberg adjustment within each disease and model type. The supplied code did not establish the original testing families. Confirm them before reporting adjusted values or assigning significance symbols.
- Figures 4 and 5 compare delayed with timely diagnosis. The time origin is diagnosis. Ties use Breslow’s method. Treatment follow-up ends at ten years at the latest. Surgery uses available follow-up. The supplied diagnostics compare unadjusted and continuous diagnosis-year-adjusted models and inspect Schoenfeld residuals.
- The November treatment updates reconstruct event indicators and times in memory. Recorded use requires a known start date for inclusion as an event. Recorded non-use without a start date is censored at the derived follow-up date. Inconsistent or incomplete records can have unavailable follow-up. Despite its name, consent_date was assigned 15 June of the clinical review year, falling back to the consent year when unavailable in the source code. All dates in the checked extract fall on 15 June. Confirm the underlying year against source records. Missing or non-positive analysis times are excluded.

## Numerical checks against the draft

| Endpoint | Participants | Events | Unadjusted HR |
|---|---:|---:|---:|
| CD immunosuppressant | 1,414 | 805 | 1.21 |
| UC immunosuppressant | 2,014 | 766 | 1.04 |
| CD biologic | 1,746 | 1,028 | 1.22 |
| UC biologic | 2,213 | 838 | 1.02 |
| CD surgery | 1,691 | 231 | 1.38 |
| UC colectomy, original specification | 2,217 | 68 | 1.90 |

These values identify the draft analysis. They are not acceptance criteria for revised endpoint definitions.

### Surgery and follow-up

The CD count analysis includes 403 operations in the timely group and 1,248 in the delayed group. Multiple procedure flags may describe one operation. The draft first-surgery model treats 54 participants with positive follow-up and missing surgery classification as censored. The additional known-status check yields approximately the same HR. Verify their status. Time-to-first qualifying surgery and total operative burden have separate definitions.

In UC, 113 colectomies were recorded. The time analysis excludes 23 same-calendar-year operations and 22 with unavailable analysis time. Among participants with only a diagnosis year, the draft retains 18 delayed participants with events but excludes 753 known non-events because their censoring time cannot be calculated using the month-based rule.

The exploratory restriction to a recorded diagnosis month for everyone yields 2,199 participants, 50 events and HR 0.95 (95% CI 0.53–1.70). The draft estimate is sensitive to selection. Resolve date precision, same-year events and the censoring endpoint before interpreting this result. Refit the associated models and diagnostics after any change.

### UC costs

The draft assigns GBP 13,025 per recorded colectomy, using the 2023/24 NHS England National Cost Collection FD02A non-elective long-stay unit cost. The observed counts are 57 timely and 56 delayed. The projection multiplies each group total by 342,531 divided by 3,710. It preserves the cohort group mix and does not standardise follow-up. The difference is delayed minus timely.

Status is unavailable for 77 timely and 127 delayed participants. The alternative calculation applies each group's observed proportion among known records to its full size. The estimated difference changes from approximately minus GBP 1.20 million to plus GBP 0.22 million. Neither scenario establishes causal savings. CD costing requires separate procedure-combination rules and inputs.

## Optional scripts and provenance

All eleven companion scripts retain the supplied contents. Filenames omit upload suffixes. The sensitivity file is named diagnosis_year_sensitivity.do. The survey file is named IBD_survey.do. The BioResource working file was reorganised into the core modules. Superseded models, exploratory thresholds, local paths, repeated plotting commands and manual record inspections were omitted. The UC checks and CD known-status check are supplementary audits.

- **Source derivations.** [source_derivations.do](../stata/optional/source_derivations.do) reconstructs selected eligibility, exposure, date and phenotype definitions with audit-prefixed variables on an already linked source file. It requires the original fields listed at the top, including year-month strings and pre-recoding sex. Check the original upper gastrointestinal location priority against the figure label. This module cannot recreate linkage, all surgery codes or the complete extract.
- **Survey.** Load the separate survey analysis file in a fresh session. Review the script section by section before running it. It prints individual records, changes labels and filters the data in memory. Check the Steroid/Steroids label, DiagAge/DiagAg names and the malformed Poisson line ending in DiagDelay. OR. Do not use that line as written. Confirm the intended outcome and model first. Keep all output private. This historical script does not reproduce the complete benchmarking tables or diagnostic timeline.
- **Era verification.** Run separately from the repository root with two authorised absolute paths, for example the command below. The second input is a separately derived participant-by-endpoint file. The embedded checks relate to that alternative specification. The script contains a participant listing for discrepancies. Do not publish its log.

```stata
do "stata/optional/verify_IBD_era_analysis.do" "D:/Private/source.dta" "D:/Private/IBD_era_analysis.dta"
```

## Before release

1. Run the master file in Stata 18 against the approved extract. Review warnings, model samples, confidence intervals, exported plots and diagnostic tests.
2. Resolve the surgery eligibility and multiplicity questions. Update affected estimates, captions and documentation together.
3. Confirm the intended scope of survey and economic code sharing. Supply any additional approved scripts if claiming full replication.
4. Review all files and repository history for disclosure risks. Keep access-controlled inputs, logs and outputs private. Agree licensing and add the manuscript citation and release tag.
