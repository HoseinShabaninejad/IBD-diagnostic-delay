* CD: sensitivity analysis for nonproportional diagnosis-year effects
* Run this ENTIRE file after CD_first_immunosuppressant_PH_checks.do,
* with the same corrected patient dataset still in memory.
*
* Purpose: compare the diagnostic-delay HR under constant versus log-time-
* varying diagnosis-year effects. Diagnostic delay remains constant in both.
* This exploratory sensitivity follows the early trend in the year residuals
* and the year-specific PH p-value of approximately 0.048.
* It does not reconstruct the endpoint or change the ten-year follow-up limit.
* This code has been reviewed but not executed in Stata.

version 15.0
set more off

confirm numeric variable diagnosis delayed_dx ibd_diag_year
confirm numeric variable time_to_immuno_years immuno_event
confirm numeric variable ph_cdimm_common_sample ph_cdimm_year_c

capture mkdir "PH_CD_immunosuppressant"
capture log close cdimm_year_sens
log using "PH_CD_immunosuppressant/CD_immunosuppressant_year_sensitivity.log", ///
    text replace name(cdimm_year_sens)

stset time_to_immuno_years if diagnosis == 1, ///
    failure(immuno_event == 1) exit(time 10)

assert inlist(ph_cdimm_common_sample, 0, 1)
assert diagnosis == 1 if ph_cdimm_common_sample == 1
assert !missing(delayed_dx, ibd_diag_year, ph_cdimm_year_c) ///
    if ph_cdimm_common_sample == 1
assert abs(ph_cdimm_year_c - (ibd_diag_year - 2010)) < 0.0000001 ///
    if ph_cdimm_common_sample == 1
assert _st == 1 & _t > 0 & _t <= 10 if ph_cdimm_common_sample == 1

* MODEL 1: standard adjusted Cox model, identical to the PH-check model C.
display as text "MODEL 1: constant diagnosis-year effect"
stcox delayed_dx c.ph_cdimm_year_c ///
    if ph_cdimm_common_sample == 1, breslow

assert e(converged) == 1
assert e(sample) == ph_cdimm_common_sample
estimates store CDimm_year_constant

local std_n = e(N_sub)
local std_events = e(N_fail)
local std_ll = e(ll)
local std_hr = exp(_b[delayed_dx])
local std_lci = exp(_b[delayed_dx] - invnormal(0.975)*_se[delayed_dx])
local std_uci = exp(_b[delayed_dx] + invnormal(0.975)*_se[delayed_dx])
local std_p = 2*normal(-abs(_b[delayed_dx]/_se[delayed_dx]))

* MODEL 2: diagnosis year interacts with log follow-up time.
* tvc() evaluates the interaction at each risk-set time.
* Do not generate a fixed year * log(each patient's exit time) variable.
display as text "MODEL 2: diagnosis-year effect varies with log time"
stcox delayed_dx c.ph_cdimm_year_c ///
    if ph_cdimm_common_sample == 1, ///
    breslow tvc(ph_cdimm_year_c) texp(ln(_t))

assert e(converged) == 1
assert e(sample) == ph_cdimm_common_sample
assert e(N_sub) == `std_n'
assert e(N_fail) == `std_events'
estimates store CDimm_year_logtime

local tv_n = e(N_sub)
local tv_events = e(N_fail)
local tv_ll = e(ll)
local tv_hr = exp(_b[main:delayed_dx])
local tv_lci = exp(_b[main:delayed_dx] - invnormal(0.975)*_se[main:delayed_dx])
local tv_uci = exp(_b[main:delayed_dx] + invnormal(0.975)*_se[main:delayed_dx])
local tv_p = 2*normal(-abs(_b[main:delayed_dx]/_se[main:delayed_dx]))
local tv_beta = _b[tvc:ph_cdimm_year_c]
local tv_se = _se[tvc:ph_cdimm_year_c]
local tv_wald_p = 2*normal(-abs(`tv_beta'/`tv_se'))

* Nested models, identical sample and ties method; one additional parameter.
* The LR test asks whether the log-time interaction improves model fit.
lrtest CDimm_year_constant CDimm_year_logtime
local lr_chi = r(chi2)
local lr_df = r(df)
local lr_p = r(p)
assert `lr_df' == 1
assert `tv_ll' >= `std_ll' - 0.000001

* Export both delay HRs and the focused year-interaction test.
tempname sens_handle
tempfile sens_results
postfile `sens_handle' str40 model ///
    double n_participants n_events delay_hr delay_lci delay_uci delay_hr_p ///
    log_likelihood year_logtime_beta year_logtime_se year_logtime_wald_p ///
    lr_chi2 lr_df lr_p using "`sens_results'", replace

post `sens_handle' ("Constant diagnosis-year effect") ///
    (`std_n') (`std_events') (`std_hr') (`std_lci') (`std_uci') (`std_p') ///
    (`std_ll') (.) (.) (.) (.) (.) (.)

post `sens_handle' ("Log-time-varying diagnosis-year effect") ///
    (`tv_n') (`tv_events') (`tv_hr') (`tv_lci') (`tv_uci') (`tv_p') ///
    (`tv_ll') (`tv_beta') (`tv_se') (`tv_wald_p') ///
    (`lr_chi') (`lr_df') (`lr_p')
postclose `sens_handle'

preserve
use "`sens_results'", clear
format delay_hr delay_lci delay_uci %9.4f
format delay_hr_p year_logtime_wald_p lr_p %9.6f
list model n_participants n_events delay_hr delay_lci delay_uci ///
    delay_hr_p lr_p, noobs abbreviate(40)
export delimited using ///
    "PH_CD_immunosuppressant/CD_immunosuppressant_year_sensitivity.csv", replace
restore

* Keep both models stored; return the active results to the standard model.
estimates restore CDimm_year_constant
display as text "Saved in: `c(pwd)'/PH_CD_immunosuppressant"
display as text "Reference standard model: N=1414, events=805, delay HR about 1.1405."
display as text "Compare the delay estimates and uncertainty, not only p-values."
log close cdimm_year_sens

* INTERPRETATION
* In Model 2, exp(main:delayed_dx) is still one constant diagnostic-delay HR.
* The year effect is exp(beta_year + beta_interaction * ln(t)).
* Its main coefficient therefore describes the per-calendar-year effect at t=1.
* year_logtime_beta is the log-scale interaction coefficient, not a delay HR.
* A nonsignificant LR test does not prove the year effect is proportional.
* A significant LR test does not by itself prove this time function is adequate.
* Interpret the LR test, the change in the delay HR/CI, and the earlier plots
* together. Do not select a model to obtain a significant delay association.
* Do not run estat phtest after this tvc() fit as though it were a standard
* proportional-hazards model. Further diagnostics would need an appropriate
* extended-model approach if this sensitivity is adopted as the final model.
*
* Documentation:
* https://www.stata.com/manuals/ststcox.pdf
* https://www.stata.com/manuals/rlrtest.pdf

