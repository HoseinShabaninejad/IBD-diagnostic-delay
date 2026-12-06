/*
Verify disease-duration means, diagnosis-era distributions and Cox sensitivity.

Save this file and IBD_era_analysis.dta beside the original supplied dataset.
Run with two paths (quotes are required when a path contains spaces):
do "verify_IBD_era_analysis.do" "BiOR data cleaned 12 Nov 2025.dta" "IBD_era_analysis.dta"

The supplied analysis file contains the reconstructed primary outcome records
used in the previous rerun, with one record per participant per endpoint.
tte_years and tte_event incorporate outcome-specific exclusions, approximate
date intervals and the 10-year treatment cap. Surgery uses full follow-up.
January 1 medication dates were treated as potentially year-only and other
first-of-month dates as potentially month-only. Diagnosis and event periods
must be ordered in the primary analysis. Their midpoints set event times.
Event-free follow-up uses the stored 15 June review/consent-year proxy.
The reconstruction script supplied earlier documents the full rules.

Diagnosis-era bands follow the user's earlier grouping with the end bands
extended to include 2000 and 2024. These are exploratory sensitivity analyses.
The expected HRs are Python estimates. Stata checks below compare the two
software implementations on the same included records and event indicators.
*/

version 15.0
args source_file analysis_file
if `"`source_file'"' == "" | `"`analysis_file'"' == "" {
    display as error "Supply the original source .dta and IBD_era_analysis.dta."
    exit 198
}
set more off
preserve

use `"`source_file'"', clear
isid study_participant_id
tabulate diagnosis delayed_dx, missing

display as text "Disease duration in the supplied file, separately by diagnosis"
tabstat disease_duration if diagnosis == 1, by(delayed_dx) statistics(n mean sd p25 p50 p75) format(%10.3f)
tabstat disease_duration if diagnosis == 2, by(delayed_dx) statistics(n mean sd p25 p50 p75) format(%10.3f)

display as text "The original pooled output, including records with no disease classification"
tabstat disease_duration if !missing(delayed_dx), by(delayed_dx) statistics(n mean) format(%12.6f)

display as text "Independent arithmetic check of the saved duration variable"
tempvar duration_check duration_mismatch era_check
generate double `duration_check' = consent_year - ibd_diag_year if !missing(consent_year, ibd_diag_year)
replace `duration_check' = . if `duration_check' < 0
generate byte `duration_mismatch' = missing(`duration_check') != missing(disease_duration)
replace `duration_mismatch' = 1 if !missing(`duration_check', disease_duration) & ///
    abs(`duration_check' - disease_duration) > 1e-8
count if `duration_mismatch' == 1
assert `duration_mismatch' == 0
list study_participant_id diagnosis delayed_dx consent_year ibd_diag_year ///
    disease_duration `duration_check' if `duration_mismatch' == 1, noobs

display as text "Mean differences by diagnostic-delay group"
ttest disease_duration if diagnosis == 1, by(delayed_dx)
ttest disease_duration if diagnosis == 2, by(delayed_dx)

recode ibd_diag_year (2000/2005 = 1) (2006/2010 = 2) (2011/2015 = 3) ///
    (2016/2020 = 4) (2021/2024 = 5) (else = .), generate(`era_check')
tempname era_label
label define `era_label' 1 "2000-2005" 2 "2006-2010" 3 "2011-2015" 4 "2016-2020" 5 "2021-2024"
label values `era_check' `era_label'
display as text "Read the row percentages to compare the proportion delayed within each diagnosis era"
tabulate `era_check' delayed_dx if diagnosis == 1, row chi2
tabulate `era_check' delayed_dx if diagnosis == 2, row chi2
count if inlist(diagnosis, 1, 2) & missing(ibd_diag_year)

display as text "Check diagnosis and data-capture years on the same records used for duration summaries"
tabstat ibd_diag_year consent_year if diagnosis == 1 & !missing(disease_duration), ///
    by(delayed_dx) statistics(n mean) format(%12.3f)
tabstat ibd_diag_year consent_year if diagnosis == 2 & !missing(disease_duration), ///
    by(delayed_dx) statistics(n mean) format(%12.3f)

use `"`analysis_file'"', clear
isid study_participant_id panel
assert inlist(delayed_dx, 0, 1)
assert !missing(diag_era, tte_years, tte_event) & tte_years > 0 if analysis_included == 1
tabulate panel delayed_dx if analysis_included == 1

local expected_n 2163 2595 2724 2856 2536 2868
local expected_events 1250 963 1479 937 399 66
local expected_hr0 1.1497685606 0.9796407661 1.0362847753 0.7944908627 1.6904284427 1.1633836645
local expected_hr1 1.1457079669 1.0081733564 1.1051177035 0.8861781585 1.6928890799 1.1786112297

forvalues k = 1/6 {
    local panel_name : label (panel) `k'
    display as text "Panel `panel_name'"
    tabulate exclusion_reason delayed_dx if panel == `k' & analysis_included == 0, missing
    tabulate delayed_dx tte_event if panel == `k' & analysis_included == 1, row

    stset tte_years if panel == `k' & analysis_included == 1, failure(tte_event == 1)
    local n : word `k' of `expected_n'
    local failures : word `k' of `expected_events'
    local hr0 : word `k' of `expected_hr0'
    local hr1 : word `k' of `expected_hr1'

    display as text "Cox model before diagnosis-era stratification"
    stcox delayed_dx, breslow
    assert e(N) == `n' & e(N_fail) == `failures'
    assert abs(exp(_b[delayed_dx]) - `hr0') < 0.0001
    tempvar original_sample
    generate byte `original_sample' = e(sample)

    display as text "Cox model stratified by diagnosis era"
    stcox delayed_dx, breslow strata(diag_era)
    assert e(sample) == `original_sample'
    assert e(N) == `n' & e(N_fail) == `failures'
    assert abs(exp(_b[delayed_dx]) - `hr1') < 0.0001
    drop `original_sample'
}

restore
