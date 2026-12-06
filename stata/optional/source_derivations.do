* Selected upstream BioResource derivations for an already linked source extract.
* Run separately on a working copy with the original fields named below.
* Creates audit variables only. No rows are removed and no file is saved.
* Resolve duplicate identifiers through the authorised linkage process.
version 18
isid study_participant_id
confirm string variable ibd_symptoms_yr_month_HLQ ibd_diag_yr_month_HLQ age_diag_band gender
confirm numeric variable diagnosis dur_symp_prior_diag_incp clinic_review_year consent_year smoking_history
confirm numeric variable max_extent_UC perianal_CD colectomy_UC colectomy_time
confirm numeric variable L4_Oesophago_gastric L4_Duodenal L4_Jejunal L1_Ileal L2_Colonic L2_Rectal
confirm numeric variable aza_start_date merc_start_date metho_start_date inflix_start_date ///
    ada_start_date goli_start_date vedo_start_date ust_start_date Thiopurine Methotrexate
capture unab existing : audit_*
if !_rc {
    display as error "Use a fresh copy without audit variables."
    exit 110
}

* Date precision and exposure. A year-only gap of at least two calendar years
* was classified as delayed. Smaller year-only gaps cannot resolve seven months.
foreach x in symptoms diag {
    generate int audit_`x'_m = monthly(ibd_`x'_yr_month_HLQ,"YM")
    generate int audit_`x'_y = real(ibd_`x'_yr_month_HLQ) if strlen(ibd_`x'_yr_month_HLQ)==4
    replace audit_`x'_y = . if audit_`x'_y < 2000
    format audit_`x'_m %tm
}
generate int audit_months = audit_diag_m-audit_symptoms_m
replace audit_months = . if audit_months < 0
generate int audit_years = audit_diag_y-audit_symptoms_y
generate int audit_interval = audit_months
replace audit_interval = 12*audit_years if missing(audit_interval)
generate byte audit_delay = audit_months>=7 if !missing(audit_months)
replace audit_delay = 1 if audit_years>=2 & audit_years<.
replace audit_delay = dur_symp_prior_diag_incp==3 if missing(audit_delay) & inlist(dur_symp_prior_diag_incp,1,2,3)
generate byte audit_eligible = inlist(diagnosis,1,2) & !missing(audit_delay) ///
    & audit_symptoms_m>=tm(2000m1) & audit_diag_m>=tm(2000m1)
* Stata missing months pass the date cutoff deliberately for year-only and inception records.
generate double audit_dx_day = dofm(audit_diag_m)
generate int audit_dx_year = year(audit_dx_day)
replace audit_dx_year = audit_diag_y if missing(audit_dx_year)
generate int audit_follow_year = cond(missing(clinic_review_year),consent_year,clinic_review_year)
generate double audit_follow_day = mdy(6,15,audit_follow_year)
format audit_dx_day audit_follow_day %td
generate int audit_duration = audit_follow_year-audit_dx_year
replace audit_duration = . if audit_duration<0

* Covariates. Preserve the original coding hierarchy for comparison.
generate byte audit_age = 1 if age_diag_band=="16-24"
replace audit_age = 2 if inlist(age_diag_band,"25-29","30-34","35-39")
replace audit_age = 3 if inlist(age_diag_band,"40-44","45-49","50-54","55-59")
replace audit_age = 4 if inlist(age_diag_band,"60-64","65-69",">=70")
generate byte audit_sex = gender=="Female" if inlist(gender,"Male","Female")
generate byte audit_smoking = smoking_history if inlist(smoking_history,1,2,3)
generate byte audit_perianal = perianal_CD==1 if inlist(perianal_CD,1,2)
generate byte audit_extent = 1 if max_extent_UC==1
replace audit_extent = 2 if inlist(max_extent_UC,2,3)
replace audit_extent = 3 if inlist(max_extent_UC,4,5)
generate byte audit_location = 1 if L4_Oesophago_gastric==1 | L4_Duodenal==1 | L4_Jejunal==1
replace audit_location = 2 if missing(audit_location) & L1_Ileal==1 & (L2_Colonic==1 | L2_Rectal==1)
replace audit_location = 3 if missing(audit_location) & (L2_Colonic==1 | L2_Rectal==1)
replace audit_location = 4 if missing(audit_location) & L1_Ileal==1

* The historical use flag defaults to zero. Verify unknown drug histories.
generate byte audit_immuno = Thiopurine==1 | Methotrexate==1
egen double audit_first_immuno = rowmin(aza_start_date merc_start_date metho_start_date)
egen double audit_first_bio = rowmin(inflix_start_date ada_start_date goli_start_date vedo_start_date ust_start_date)
format audit_first_immuno audit_first_bio %td

* Reconstruct the draft UC time rule for review. Keep non-positive times visible.
generate byte audit_uc_event = colectomy_UC==1 if inlist(colectomy_UC,1,2)
generate double audit_uc_time = colectomy_time-audit_dx_year if audit_uc_event==1
replace audit_uc_time = (audit_follow_day-audit_dx_day)/365.25 if audit_uc_event==0
tabulate diagnosis audit_delay if audit_eligible, missing
tabulate audit_uc_event audit_delay if diagnosis==2 & audit_eligible, missing
