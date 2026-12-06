*------------------------------------------------------------
* CD surgery: continuous diagnosis-year sensitivity analysis
*------------------------------------------------------------
* Your existing survival setup
stset time_to_surg_years if diagnosis == 1, failure(surg1_typeT == 1)

*------------------------------------------------------------
* MODEL A: Original unadjusted model
*------------------------------------------------------------

display as text "MODEL A: Original unadjusted model"

stcox delayed_dx, breslow
estimates store CDsurg_original

* Save the participants actually included in this model
generate byte cd_surg_original_sample = e(sample)

* Count missing diagnosis years within this sample
display as text "Participants with missing diagnosis year:"
count if cd_surg_original_sample == 1 & missing(ibd_diag_year)

* Define the common sample for Models B and C
generate byte cd_surg_common_sample = cd_surg_original_sample == 1 & !missing(ibd_diag_year)

*------------------------------------------------------------
* MODEL B: Unadjusted model on the common sample
*------------------------------------------------------------

display as text "MODEL B: Unadjusted model on common sample"

stcox delayed_dx if cd_surg_common_sample == 1, breslow
estimates store CDsurg_unadjusted

assert e(sample) == cd_surg_common_sample

*------------------------------------------------------------
* MODEL C: Adjusted for continuous diagnosis year
*------------------------------------------------------------

display as text "MODEL C: Adjusted for continuous diagnosis year"

stcox delayed_dx c.ibd_diag_year if cd_surg_common_sample == 1, breslow
estimates store CDsurg_yearadjusted

assert e(sample) == cd_surg_common_sample

* Participants and surgical events by diagnostic-delay group
tabulate delayed_dx _d if cd_surg_common_sample == 1, row


////////////////////////////////////////////////////////////////////////////
*------------------------------------------------------------
* UC colectomy: continuous diagnosis-year sensitivity analysis
* delayed_dx: 0 = <7 months; 1 = >=7 months
*------------------------------------------------------------

* Remove sample indicators from any previous run
capture drop uc_surg_original_sample
capture drop uc_surg_common_sample

* Your existing survival setup
stset time_to_colectomy if diagnosis == 2, failure(colectomy_event == 1)

*------------------------------------------------------------
* MODEL A: Original unadjusted model
*------------------------------------------------------------

display as text "MODEL A: Original unadjusted UC colectomy model"

stcox delayed_dx, breslow
estimates store UCsurg_original

* Identify participants actually included in Model A
generate byte uc_surg_original_sample = e(sample)

* Count missing diagnosis years within this sample
display as text "Participants with missing diagnosis year:"
count if uc_surg_original_sample == 1 & missing(ibd_diag_year)

* Define the common sample for Models B and C
generate byte uc_surg_common_sample = uc_surg_original_sample == 1 & !missing(ibd_diag_year)

*------------------------------------------------------------
* MODEL B: Unadjusted model on the common sample
*------------------------------------------------------------

display as text "MODEL B: Unadjusted model on common sample"

stcox delayed_dx if uc_surg_common_sample == 1, breslow
estimates store UCsurg_unadjusted

assert e(sample) == uc_surg_common_sample

*------------------------------------------------------------
* MODEL C: Adjusted for continuous diagnosis year
*------------------------------------------------------------

display as text "MODEL C: Adjusted for continuous diagnosis year"

stcox delayed_dx c.ibd_diag_year if uc_surg_common_sample == 1, breslow
estimates store UCsurg_yearadjusted

* Confirm identical participants in Models B and C
assert e(sample) == uc_surg_common_sample

*------------------------------------------------------------
* Participants and colectomy events by diagnostic-delay group
* _d = 0: censored; _d = 1: colectomy event
*------------------------------------------------------------

tabulate delayed_dx _d if uc_surg_common_sample == 1, row


















*------------------------------------------------------------
* CD: Time to first immunosuppressant
*------------------------------------------------------------

capture drop cd_immuno_original_sample
capture drop cd_immuno_common_sample

stset time_to_immuno_years if diagnosis == 1, ///
    failure(immuno_event == 1) exit(time 10)

* MODEL A: Original unadjusted model
display as text "MODEL A: Original unadjusted CD model"

stcox delayed_dx, breslow
estimates store CDimmuno_original

generate byte cd_immuno_original_sample = e(sample)

* Check missing diagnosis year within the original model sample
display as text "Participants with missing diagnosis year:"
count if cd_immuno_original_sample == 1 & missing(ibd_diag_year)

* Define the common sample for Models B and C
generate byte cd_immuno_common_sample = ///
    cd_immuno_original_sample == 1 & !missing(ibd_diag_year)

* MODEL B: Unadjusted model on the common sample
display as text "MODEL B: Unadjusted CD model on common sample"

stcox delayed_dx if cd_immuno_common_sample == 1, breslow
estimates store CDimmuno_unadjusted

assert e(sample) == cd_immuno_common_sample

* MODEL C: Adjusted for continuous calendar year of diagnosis
display as text "MODEL C: CD model adjusted for diagnosis year"

stcox delayed_dx c.ibd_diag_year ///
    if cd_immuno_common_sample == 1, breslow
estimates store CDimmuno_yearadjusted

assert e(sample) == cd_immuno_common_sample

* Participants and events by diagnostic-delay group
* _d = 1: treatment initiation within the analysis period
* _d = 0: censored
tabulate delayed_dx _d if cd_immuno_common_sample == 1, row



*------------------------------------------------------------
* UC: Time to first immunosuppressant
*------------------------------------------------------------

capture drop uc_immuno_original_sample
capture drop uc_immuno_common_sample

stset time_to_immuno_years if diagnosis == 2, ///
    failure(immuno_event == 1) exit(time 10)

* MODEL A: Original unadjusted model
display as text "MODEL A: Original unadjusted UC model"

stcox delayed_dx, breslow
estimates store UCimmuno_original

generate byte uc_immuno_original_sample = e(sample)

* Check missing diagnosis year within the original model sample
display as text "Participants with missing diagnosis year:"
count if uc_immuno_original_sample == 1 & missing(ibd_diag_year)

* Define the common sample for Models B and C
generate byte uc_immuno_common_sample = ///
    uc_immuno_original_sample == 1 & !missing(ibd_diag_year)

* MODEL B: Unadjusted model on the common sample
display as text "MODEL B: Unadjusted UC model on common sample"

stcox delayed_dx if uc_immuno_common_sample == 1, breslow
estimates store UCimmuno_unadjusted

assert e(sample) == uc_immuno_common_sample

* MODEL C: Adjusted for continuous calendar year of diagnosis
display as text "MODEL C: UC model adjusted for diagnosis year"

stcox delayed_dx c.ibd_diag_year ///
    if uc_immuno_common_sample == 1, breslow
estimates store UCimmuno_yearadjusted

assert e(sample) == uc_immuno_common_sample

* Participants and events by diagnostic-delay group
* _d = 1: treatment initiation within the analysis period
* _d = 0: censored
tabulate delayed_dx _d if uc_immuno_common_sample == 1, row




*------------------------------------------------------------
* CD: Time to first biologic
* Assumptions:
* - first_biologic_date is the earliest recorded biologic start.
* - Drug indicators: 1 = recorded use; 0 = recorded non-use.
* - consent_date is the current follow-up endpoint.
*------------------------------------------------------------


*------------------------------------------------------------
* Declare survival data: CD, maximum follow-up 10 years
*------------------------------------------------------------

stset time_to_first_biologic if diagnosis == 1 ///
    & !missing(biologic_event), ///
    failure(biologic_event == 1) exit(time 10)

capture drop cd_bio_original_sample
capture drop cd_bio_common_sample

*------------------------------------------------------------
* MODEL A: Unadjusted model using all analysable CD participants
*------------------------------------------------------------

display as text "MODEL A: Unadjusted CD model"

stcox delayed_dx, breslow
assert e(converged) == 1
estimates store CDbio_original

generate byte cd_bio_original_sample = e(sample)

* Check whether adding diagnosis year would exclude participants.
display as text "Participants with missing diagnosis year:"
count if cd_bio_original_sample == 1 & missing(ibd_diag_year)

* Define the common sample for Models B and C.
generate byte cd_bio_common_sample = ///
    cd_bio_original_sample == 1 & !missing(ibd_diag_year)

*------------------------------------------------------------
* MODEL B: Unadjusted model on the common sample
*------------------------------------------------------------

display as text "MODEL B: Unadjusted CD model on common sample"

stcox delayed_dx if cd_bio_common_sample == 1, breslow

assert e(converged) == 1
assert e(sample) == cd_bio_common_sample

estimates store CDbio_unadjusted

*------------------------------------------------------------
* MODEL C: Adjusted for continuous calendar year of diagnosis
*------------------------------------------------------------

display as text "MODEL C: CD model adjusted for diagnosis year"

stcox delayed_dx c.ibd_diag_year ///
    if cd_bio_common_sample == 1, breslow

assert e(converged) == 1
assert e(sample) == cd_bio_common_sample

estimates store CDbio_yearadjusted

* Participants and events within the 10-year analysis period.
* _d = 1: biologic initiation; _d = 0: censored.
tabulate delayed_dx _d if cd_bio_common_sample == 1, row

*------------------------------------------------------------
* UC: Time to first biologic
* Uses the corrected time_to_first_biologic and biologic_event.
*------------------------------------------------------------

stset time_to_first_biologic if diagnosis == 2 ///
    & !missing(biologic_event), ///
    failure(biologic_event == 1) exit(time 10)

* Define the same participants for both models.
capture drop uc_bio_common_sample
generate byte uc_bio_common_sample = ///
    _st == 1 & !missing(delayed_dx, ibd_diag_year)

* Verify that the selected participants belong to the UC group.
assert diagnosis == 2 if uc_bio_common_sample == 1
tabulate diagnosis if uc_bio_common_sample == 1, missing

* Centre diagnosis year for numerical stability.
* This remains a continuous variable with a one-year unit.
capture drop uc_bio_year_c
generate double uc_bio_year_c = ibd_diag_year - 2010 ///
    if uc_bio_common_sample == 1

*------------------------------------------------------------
* Unadjusted model
*------------------------------------------------------------

display as text "UC: Unadjusted model"

stcox delayed_dx if uc_bio_common_sample == 1, breslow

assert e(converged) == 1
assert e(sample) == uc_bio_common_sample

estimates store UCbio_unadjusted

*------------------------------------------------------------
* Adjusted for continuous diagnosis year
*------------------------------------------------------------

* Remove any previously stored adjusted result.
capture estimates drop UCbio_yearadjusted

display as text "UC: Model adjusted for centred diagnosis year"

stcox delayed_dx c.uc_bio_year_c ///
    if uc_bio_common_sample == 1, breslow

assert e(converged) == 1
assert e(sample) == uc_bio_common_sample

estimates store UCbio_yearadjusted

* Participants and events within 10 years.
tabulate delayed_dx _d if uc_bio_common_sample == 1, row









