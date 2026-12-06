* CD first surgery: focused sensitivity analysis of a log-time delay effect
* Run this ENTIRE file after CD_first_surgery_PH_checks.do, on the same data.
* Motivation: declining early delay-residual smooths despite nonsignificant
* Schoenfeld tests using analysis time. This is an exploratory sensitivity
* analysis chosen after inspecting the plots, not a replacement primary model.
* It does not establish that the PH assumption is violated.
*
* Preserve the original surgery endpoint, samples and follow-up period.
* Standard model: constant diagnostic-delay coefficient.
* Alternative: delay coefficient = beta + gamma*ln(time in years).
* Year of diagnosis remains a continuous, time-constant adjustment covariate.
* LR tests assess gamma=0; HRs at 1, 5 and 10 years describe the fitted shape.
* Do not interpret exp(gamma) as the delay-versus-no-delay HR.
* No new administrative censoring limit is applied.
* Syntax reviewed against Stata manuals; not executed in Stata here.

version 15.0
set more off
confirm numeric variable diagnosis delayed_dx time_to_surg_years surg1_typeT
confirm numeric variable ibd_diag_year ph_cdsurg_year_c
confirm numeric variable ph_cdsurg_original_sample ph_cdsurg_common_sample

assert inlist(ph_cdsurg_original_sample, 0, 1)
assert inlist(ph_cdsurg_common_sample, 0, 1)
assert diagnosis == 1 if ph_cdsurg_original_sample == 1
assert ph_cdsurg_common_sample == ///
    (ph_cdsurg_original_sample == 1 & !missing(ibd_diag_year))
assert ph_cdsurg_year_c == ibd_diag_year - 2010 if ph_cdsurg_common_sample == 1

capture mkdir "PH_CD_surgery"
capture log close cdsurg_time
log using "PH_CD_surgery/CD_surgery_logtime_sensitivity.log", ///
    text replace name(cdsurg_time)

stset time_to_surg_years if diagnosis == 1, failure(surg1_typeT == 1)

tempname compare_handle hr_handle
tempfile compare_results hr_results
postfile `compare_handle' str24 model double n_participants n_events ///
    constant_hr constant_lci constant_uci constant_hr_p ///
    logtime_beta logtime_se logtime_wald_p lr_chi2 lr_df lr_p ///
    using "`compare_results'", replace
postfile `hr_handle' str24 model double years hr lci uci n_at_risk ///
    using "`hr_results'", replace

foreach specification in U A {
    if "`specification'" == "U" {
        local model_label "Unadjusted"
        local analysis_sample ph_cdsurg_original_sample
        local adjustment ""
    }
    else {
        local model_label "Diagnosis-year adjusted"
        local analysis_sample ph_cdsurg_common_sample
        local adjustment "c.ph_cdsurg_year_c"
    }

    display as text "CONSTANT EFFECT: `model_label'"
    stcox delayed_dx `adjustment' if `analysis_sample' == 1, breslow
    assert e(converged) == 1
    assert e(sample) == `analysis_sample'
    estimates store CDsurg_`specification'_constant
    local model_n = e(N_sub)
    local model_events = e(N_fail)
    local constant_hr = exp(_b[delayed_dx])
    local constant_lci = exp(_b[delayed_dx] - invnormal(0.975)*_se[delayed_dx])
    local constant_uci = exp(_b[delayed_dx] + invnormal(0.975)*_se[delayed_dx])
    local constant_p = 2*normal(-abs(_b[delayed_dx]/_se[delayed_dx]))

    display as text "LOG-TIME EFFECT: `model_label'"
    stcox delayed_dx `adjustment' if `analysis_sample' == 1, ///
        breslow tvc(delayed_dx) texp(ln(_t))
    assert e(converged) == 1
    assert e(sample) == `analysis_sample'
    assert e(N_sub) == `model_n'
    assert e(N_fail) == `model_events'
    estimates store CDsurg_`specification'_logtime

    local time_beta = _b[tvc:delayed_dx]
    local time_se = _se[tvc:delayed_dx]
    local time_wald_p = 2*normal(-abs(`time_beta'/`time_se'))

    * Same data, event definition and Breslow ties in both nested models.
    lrtest CDsurg_`specification'_constant CDsurg_`specification'_logtime
    local lr_stat = r(chi2)
    local lr_df = r(df)
    local lr_p = r(p)
    assert `lr_df' == 1

    post `compare_handle' ("`model_label'") (`model_n') (`model_events') ///
        (`constant_hr') (`constant_lci') (`constant_uci') (`constant_p') ///
        (`time_beta') (`time_se') (`time_wald_p') (`lr_stat') (`lr_df') (`lr_p')

    estimates restore CDsurg_`specification'_logtime
    foreach year in 1 5 10 {
        local logyear = ln(`year')
        display as text "Delay HR at `year' years: `model_label'"
        * Compute on log-HR scale, then exponentiate estimate and CI.
        quietly lincom _b[main:delayed_dx] + `logyear'*_b[tvc:delayed_dx]
        local point_hr = exp(r(estimate))
        local point_lci = exp(r(lb))
        local point_uci = exp(r(ub))
        count if `analysis_sample' == 1 & _st == 1 ///
            & _t0 < `year' & _t >= `year'
        local risk_n = r(N)
        display as result "HR=" %6.3f `point_hr' ///
            " (95% CI " %6.3f `point_lci' " to " %6.3f `point_uci' ")"
        post `hr_handle' ("`model_label'") (`year') ///
            (`point_hr') (`point_lci') (`point_uci') (`risk_n')
    }
}

postclose `compare_handle'
postclose `hr_handle'

preserve
use "`compare_results'", clear
export delimited using "PH_CD_surgery/CD_surgery_logtime_comparison.csv", replace
list model n_participants n_events logtime_beta lr_p, noobs abbreviate(24)
use "`hr_results'", clear
format hr lci uci %9.3f
list, noobs abbreviate(24)
export delimited using "PH_CD_surgery/CD_surgery_logtime_HRs.csv", replace
restore

* Leave the original standard adjusted model active for the existing analysis.
estimates restore CDsurg_A_constant
display as text "Sensitivity outputs saved in: `c(pwd)'/PH_CD_surgery"
log close cdsurg_time

* Interpretation:
* Negative gamma suggests a decreasing delay HR under this log-time form.
* Compare HR estimates and uncertainty over time alongside the LR test and plots.
* A nonsignificant LR test is not proof of PH; a significant test supports
* this particular time interaction, not every possible pattern of non-PH.
* HRs at 1, 5 and 10 years are pointwise summaries, not separate primary tests.
* No tests, early/late cutoffs or models are selected automatically by p-value.
* Do not run the standard estat phtest as a pass/fail test after tvc().
* Do not create a fixed delay*_t variable from each patient's final follow-up:
* tvc()/texp() evaluates the interaction at the relevant risk-set times.
*
* References:
* https://www.stata.com/manuals/ststcox.pdf
* https://www.stata.com/manuals/rlrtest.pdf
* https://www.stata.com/manuals/rlincom.pdf

