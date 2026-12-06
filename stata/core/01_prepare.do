* Start with the linked, cleaned BioResource extract. No raw files are merged here.
version 18
capture stset, clear
keep if inlist(diagnosis,1,2)
assert inlist(delayed_dx,0,1)
assert delayed_dx == (delay_cat_combined == 3) if inlist(delay_cat_combined,1,2,3)
tabulate diagnosis delayed_dx, row chi2

* Apply the November treatment corrections in memory.
capture drop immuno_event
generate byte immuno_event = .
replace immuno_event = 1 if Immunosuppressants == 1 ///
    & !missing(first_immuno_date)
replace immuno_event = 0 if Immunosuppressants == 0 ///
    & missing(first_immuno_date)
* Treatment starters: diagnosis to first recorded treatment.
* Recalculate from dates to restore previously overwritten durations.
capture drop time_to_immuno_years
generate double time_to_immuno_years = ///
    (first_immuno_date - ibd_diag_date_day) / 365.25 ///
    if immuno_event == 1
* Recorded non-users: diagnosis to the follow-up endpoint.
replace time_to_immuno_years = ///
    (consent_date - ibd_diag_date_day) / 365.25 ///
    if immuno_event == 0 ///
    & !missing(ibd_diag_date_day, consent_date)
* Identify recorded biologic use.
capture drop bio_any_use_check
generate byte bio_any_use_check = ///
    Infliximab == 1 | Adalimumab == 1 | Golimumab == 1 | ///
    Vedolizumab == 1 | Ustekinumab == 1
* Rebuild event status.
* Recorded users without a start date remain missing.
capture drop biologic_event
generate byte biologic_event = .
replace biologic_event = 1 if bio_any_use_check == 1 ///
    & !missing(first_biologic_date)
replace biologic_event = 0 if missing(first_biologic_date) ///
    & Infliximab == 0 & Adalimumab == 0 & Golimumab == 0 ///
    & Vedolizumab == 0 & Ustekinumab == 0
* Treatment starters: diagnosis to first recorded biologic.
capture drop time_to_first_biologic
generate double time_to_first_biologic = ///
    (first_biologic_date - ibd_diag_date_day) / 365.25 ///
    if biologic_event == 1
* Recorded non-users: diagnosis to follow-up endpoint.
replace time_to_first_biologic = ///
    (consent_date - ibd_diag_date_day) / 365.25 ///
    if biologic_event == 0 ///
    & !missing(ibd_diag_date_day, consent_date)
* Retain negative and zero durations for review.

* Check derivations available in the linked extract without replacing the
* original phenotype, diagnosis interval or surgery variables used in the draft.
preserve
generate double months_check = time_to_diagnosis_months
replace months_check = 12*time_to_diagnosis_year if missing(months_check)
count if months_check != time_to_diagnosis_total_months
display "Diagnosis interval discrepancies " r(N)
count if delayed_dx != (months_check >= 7) & months_check >= 0 & months_check < .
display "Delay category differs from numerical interval " r(N)
generate byte extent_check = .
replace extent_check = 1 if max_extent_UC == 1
replace extent_check = 2 if inlist(max_extent_UC,2,3)
replace extent_check = 3 if inlist(max_extent_UC,4,5)
count if diagnosis == 2 & extent_check != max_extent_UC_final
display "UC extent discrepancies " r(N)
generate byte perianal_check = (perianal_CD == 1) if inlist(perianal_CD,1,2)
count if diagnosis == 1 & perianal_check != perianal_CD_bin
display "CD perianal status discrepancies " r(N)
count if dofm(ibd_diag_date) != ibd_diag_date_day
display "Diagnosis month conversion discrepancies " r(N)
generate byte uc_status = (colectomy_UC == 1) if inlist(colectomy_UC,1,2)
count if diagnosis == 2 & uc_status != colectomy_event
display "UC event coding discrepancies " r(N)
generate double uc_years = colectomy_time - ibd_diag_year if uc_status == 1
replace uc_years = (consent_date-ibd_diag_date_day)/365.25 if uc_status == 0
count if diagnosis == 2 & uc_status == 1 & uc_years < 0
display "Recorded operation year precedes diagnosis year " r(N)
count if diagnosis == 2 & uc_status == 1 & uc_years == 0
display "Recorded operation and diagnosis in same calendar year " r(N)
generate byte date_precision = cond(!missing(ibd_diag_date),2,cond(!missing(ibd_diag_year),1,0))
display "Diagnosis precision 0 unavailable, 1 year only, 2 month available"
tabulate date_precision delayed_dx if diagnosis == 2, missing
restore
