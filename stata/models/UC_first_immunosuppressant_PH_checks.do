* UC: proportional-hazards diagnostics for time to first immunosuppressant
* Prepared 16 November 2026; syntax intended for Stata 15 or later.
*
* RUN THIS ENTIRE FILE TOGETHER with your final immunosuppressant variables in memory.
* It uses the existing time_to_immuno_years and immuno_event variables.
* For events, time must run from diagnosis to first immunosuppressant initiation.
* For non-events, time must run from diagnosis to the last observation.
* The event definition is immuno_event == 1, with follow-up limited to 10 years.
* Stata counts events after 10 years as censored at 10 years.
* This file does not reconstruct or repair the immunosuppressant outcome variables.
* Follow-up is administratively censored at 10 years, as in your final model.
*
* Models:
* A: unadjusted, all eligible UC participants (the figure model).
* B: unadjusted, restricted to the adjusted model's common sample.
*    B is omitted when A already uses exactly that common sample.
* C: adjusted for continuous calendar year of diagnosis, centered at 2010.
*
* Output: a text log, diagnostic table (CSV), and PNG/PDF plots.
* Plot review and recommendation columns require interpretation after running.
* The diagnostic time transformation is analysis time (Stata's default).
* The CSV also records the delay HR, 95% CI and association p-value so the
* PH diagnostics can be matched to the exact fitted estimates.
* This file has been reviewed against Stata documentation but not run in Stata.

version 15.0
set more off

* Choose an output folder relative to your Stata working directory.
capture mkdir "PH_UC_immunosuppressant"
capture log close ph_ucimm
log using "PH_UC_immunosuppressant/UC_immunosuppressant_PH.log", text replace name(ph_ucimm)

confirm numeric variable diagnosis delayed_dx ibd_diag_year
confirm numeric variable time_to_immuno_years immuno_event

* Audit event coding without changing the corrected analysis sample.
* failure(immuno_event == 1) treats every other value as a non-failure,
* including missing values. Check that these represent known non-events.
tabulate immuno_event if diagnosis == 2, missing
count if diagnosis == 2 & !missing(time_to_immuno_years) ///
    & time_to_immuno_years > 0 & missing(immuno_event)
display as text "Positive follow-up with missing immunosuppressant indicator: " r(N)

* Retain the final corrected UC endpoint and the same 10-year analysis period.
stset time_to_immuno_years if diagnosis == 2, ///
    failure(immuno_event == 1) exit(time 10)

capture drop ph_ucimm_original_sample
capture drop ph_ucimm_common_sample
capture drop ph_ucimm_year_c
generate double ph_ucimm_year_c = ibd_diag_year - 2010 if diagnosis == 2

tempname ph_handle ph_matrix
tempfile ph_results
postfile `ph_handle' str32 model double n_participants n_events ///
    delay_hr delay_lci delay_uci delay_hr_p ///
    delay_ph_p year_ph_p global_ph_p ///
    str100 plot_review str140 recommendation ///
    using "`ph_results'", replace

local ph_same_sample 0

foreach ph_model in A B C {

    if "`ph_model'" == "B" & `ph_same_sample' == 1 {
        display as text "Model B duplicates Model A; diagnostics are not repeated."
        continue
    }

    if "`ph_model'" == "A" {
        local ph_label "Unadjusted: full sample"
        stcox delayed_dx, breslow
        assert e(converged) == 1

        generate byte ph_ucimm_original_sample = e(sample)
        generate byte ph_ucimm_common_sample = ///
            ph_ucimm_original_sample == 1 & !missing(ibd_diag_year)

        count if ph_ucimm_original_sample == 1 & ph_ucimm_common_sample == 0
        local ph_same_sample = (r(N) == 0)
        display as text "Excluded from common sample for missing diagnosis year: " r(N)
    }

    if "`ph_model'" == "B" {
        local ph_label "Unadjusted: common sample"
        stcox delayed_dx if ph_ucimm_common_sample == 1, breslow
    }

    if "`ph_model'" == "C" {
        local ph_label "Year adjusted: common sample"
        stcox delayed_dx c.ph_ucimm_year_c ///
            if ph_ucimm_common_sample == 1, breslow
    }

    assert e(converged) == 1
    assert diagnosis == 2 if e(sample)
    if inlist("`ph_model'", "B", "C") {
        assert e(sample) == ph_ucimm_common_sample
    }

    estimates store PH_UCimm_`ph_model'
    local ph_n = e(N_sub)
    local ph_events = e(N_fail)
    local ph_hr = exp(_b[delayed_dx])
    local ph_lci = exp(_b[delayed_dx] - invnormal(0.975)*_se[delayed_dx])
    local ph_uci = exp(_b[delayed_dx] + invnormal(0.975)*_se[delayed_dx])
    local ph_hr_p = 2*normal(-abs(_b[delayed_dx]/_se[delayed_dx]))

    display as text "PH DIAGNOSTICS: `ph_label'"

    * The null hypothesis is a constant coefficient over analysis time.
    * Keep these PH p-values distinct from the HR's association p-value.
    estat phtest, detail

    * Save r() results BEFORE another postestimation or graph command.
    local ph_global = r(p)
    matrix `ph_matrix' = r(phtest)
    matrix list `ph_matrix'

    * Stata's table has covariate rows and rho, chi2, df, p columns.
    * Validate the layout and p-values before exporting them.
    assert colsof(`ph_matrix') == 4
    forvalues ph_j = 1/`=rowsof(`ph_matrix')' {
        assert abs(el(`ph_matrix', `ph_j', 4) - ///
            chi2tail(el(`ph_matrix', `ph_j', 3), ///
                     el(`ph_matrix', `ph_j', 2))) < 0.0000001
    }

    local ph_delay_row = rownumb(`ph_matrix', "delayed_dx")
    assert !missing(`ph_delay_row')
    local ph_delay = el(`ph_matrix', `ph_delay_row', 4)
    local ph_year = .

    if "`ph_model'" == "C" {
        local ph_year_row = rownumb(`ph_matrix', "ph_ucimm_year_c")
        if missing(`ph_year_row') {
            local ph_year_row = rownumb(`ph_matrix', "c.ph_ucimm_year_c")
        }
        assert !missing(`ph_year_row')
        local ph_year = el(`ph_matrix', `ph_year_row', 4)
    }

    post `ph_handle' ("`ph_label'") (`ph_n') (`ph_events') ///
        (`ph_hr') (`ph_lci') (`ph_uci') (`ph_hr_p') ///
        (`ph_delay') (`ph_year') (`ph_global') ///
        ("Pending review of residual and log-log plots") ///
        ("Pending joint review of tests, plots and clinical importance")

    * A broadly horizontal smooth supports a constant effect over time.
    * A sustained trend warrants investigation; do not require the line to be zero.
    estat phtest, plot(delayed_dx) ///
        title("UC first immunosuppressant: diagnostic delay") ///
        subtitle("`ph_label'") ///
        xtitle("Years since diagnosis") ///
        ytitle("Scaled Schoenfeld residuals") ///
        msize(tiny) mcolor(gs12) ///
        lineopts(lcolor(navy) lwidth(medthick)) ///
        graphregion(color(white)) name(PH_UCimm_`ph_model'_delay, replace)

    graph export "PH_UC_immunosuppressant/`ph_model'_delay_Schoenfeld.png", replace width(1800)
    graph export "PH_UC_immunosuppressant/`ph_model'_delay_Schoenfeld.pdf", replace

    * In the adjusted model, diagnosis year also has a PH assumption.
    if "`ph_model'" == "C" {
        estat phtest, plot(ph_ucimm_year_c) ///
            title("UC first immunosuppressant: diagnosis year") ///
            subtitle("Year adjusted: common sample") ///
            xtitle("Years since diagnosis") ///
            ytitle("Scaled Schoenfeld residuals") ///
            msize(tiny) mcolor(gs12) ///
            lineopts(lcolor(maroon) lwidth(medthick)) ///
            graphregion(color(white)) name(PH_UCimm_C_year, replace)

        graph export "PH_UC_immunosuppressant/C_year_Schoenfeld.png", replace width(1800)
        graph export "PH_UC_immunosuppressant/C_year_Schoenfeld.pdf", replace
    }
}

postclose `ph_handle'

* Supplementary unadjusted log-log plot for the figure's actual sample.
* Approximate parallelism supports PH. Judge sparse tails cautiously.
* This plot does not replace residual diagnostics for the adjusted model.
stphplot if ph_ucimm_original_sample == 1, by(delayed_dx) ///
    title("UC first immunosuppressant: log-log diagnostic") ///
    subtitle("Unadjusted: full sample") ///
    xtitle("Log of years since diagnosis") ///
    graphregion(color(white)) name(PH_UCimm_loglog, replace)

graph export "PH_UC_immunosuppressant/A_delay_loglog.png", replace width(1800)
graph export "PH_UC_immunosuppressant/A_delay_loglog.pdf", replace

* Export a short table; leave the patient dataset in memory.
preserve
use "`ph_results'", clear
format delay_hr delay_lci delay_uci %9.4f
format delay_hr_p delay_ph_p year_ph_p global_ph_p %9.6f
list model n_participants n_events delay_ph_p year_ph_p global_ph_p, ///
    noobs abbreviate(32)
export delimited using "PH_UC_immunosuppressant/UC_immunosuppressant_PH_summary.csv", replace
restore

* stphplot can fit models internally; return to the adjusted model.
estimates restore PH_UCimm_C
display as text "Diagnostics saved in: `c(pwd)'/PH_UC_immunosuppressant"
display as text "Check N/events against your fitted models before interpretation."
display as text "Use the UC counts from this run; compare them with your corrected UC analysis."
display as text "No PH conclusion is assigned automatically from a p-value."
log close ph_ucimm

* INTERPRETATION / NEXT STEP (no further models run below):
* 1. Review the delay-specific test, the year-specific test, and the global test.
* 2. Inspect the corresponding smooths for sustained time trends.
* 3. If findings are inconclusive, review event density/risk sets and discuss
*    with Luke. A nonsignificant p-value does not prove PH.
* 4. If delay clearly changes with time, consider a time-varying delay effect.
*    Choose its time function from the diagnostic pattern and clinical context.
*    For example ONLY, when a log-time interaction is appropriate:
*
*    stcox delayed_dx c.ph_ucimm_year_c if ph_ucimm_common_sample == 1, ///
*        breslow tvc(delayed_dx) texp(ln(_t))
*
*    This is a different model: a single constant delay HR is no longer its
*    appropriate summary. With time in years, the main delay coefficient
*    corresponds to the delay effect at one year (ln(1)=0).
*    If year also violates PH, the example alone does not resolve that issue.
*
* 5. If only diagnosis year violates PH, address its time-dependent effect
*    or consider clinically justified era strata with Luke. Do not stratify
*    on diagnostic delay if the objective is to estimate its HR.
* 6. Repeat PH checks after material changes to dates, samples, censoring or
*    model specification. PH checks do not validate those earlier choices.
*
* Official documentation:
* https://www.stata.com/manuals15/ststcoxph-assumptiontests.pdf
* https://www.stata.com/manuals/stphplotsright-censored.pdf
* https://www.stata.com/manuals/ststcox.pdf

