* UC: proportional-hazards diagnostics for time to first biologic
* Prepared 15 November 2026; syntax intended for Stata 15 or later.
*
* RUN THIS ENTIRE FILE TOGETHER after running your corrected endpoint code.
* It uses the existing time_to_first_biologic and biologic_event variables.
* These must describe diagnosis-to-initiation for starters and diagnosis-to-
* last-observation for nonstarters. This file does not repair source dates.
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
* This file has been reviewed against Stata documentation but not run in Stata.

version 15.0
set more off

* Choose an output folder relative to your Stata working directory.
local ph_outdir "PH_UC_biologic"
capture mkdir "`ph_outdir'"
capture log close ph_ucbio
log using "`ph_outdir'/UC_biologic_PH.log", text replace name(ph_ucbio)

confirm numeric variable diagnosis delayed_dx ibd_diag_year
confirm numeric variable time_to_first_biologic biologic_event

* Check the event coding; do not silently treat an unknown event as censored.
assert inlist(biologic_event, 0, 1) if diagnosis == 2 & !missing(biologic_event)
count if diagnosis == 2 & !missing(time_to_first_biologic) ///
    & time_to_first_biologic > 0 & missing(biologic_event)
if r(N) > 0 {
    display as error "Positive follow-up with unknown event status: resolve before PH checks."
    log close ph_ucbio
    exit 459
}

* Use the same endpoint, time origin and ten-year limit as the fitted UC model.
stset time_to_first_biologic if diagnosis == 2 & !missing(biologic_event), ///
    failure(biologic_event == 1) exit(time 10)

capture drop ph_ucbio_original_sample
capture drop ph_ucbio_common_sample
capture drop ph_ucbio_year_c
generate double ph_ucbio_year_c = ibd_diag_year - 2010 if diagnosis == 2

tempname ph_handle ph_matrix
tempfile ph_results
postfile `ph_handle' str32 model double n_participants n_events ///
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

        generate byte ph_ucbio_original_sample = e(sample)
        generate byte ph_ucbio_common_sample = ///
            ph_ucbio_original_sample == 1 & !missing(ibd_diag_year)

        count if ph_ucbio_original_sample == 1 & ph_ucbio_common_sample == 0
        local ph_same_sample = (r(N) == 0)
        display as text "Excluded from common sample for missing diagnosis year: " r(N)
    }

    if "`ph_model'" == "B" {
        local ph_label "Unadjusted: common sample"
        stcox delayed_dx if ph_ucbio_common_sample == 1, breslow
    }

    if "`ph_model'" == "C" {
        local ph_label "Year adjusted: common sample"
        stcox delayed_dx c.ph_ucbio_year_c ///
            if ph_ucbio_common_sample == 1, breslow
    }

    assert e(converged) == 1
    assert diagnosis == 2 if e(sample)
    if inlist("`ph_model'", "B", "C") {
        assert e(sample) == ph_ucbio_common_sample
    }

    estimates store PH_UCbio_`ph_model'
    local ph_n = e(N_sub)
    local ph_events = e(N_fail)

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
        local ph_year_row = rownumb(`ph_matrix', "ph_ucbio_year_c")
        if missing(`ph_year_row') {
            local ph_year_row = rownumb(`ph_matrix', "c.ph_ucbio_year_c")
        }
        assert !missing(`ph_year_row')
        local ph_year = el(`ph_matrix', `ph_year_row', 4)
    }

    post `ph_handle' ("`ph_label'") (`ph_n') (`ph_events') ///
        (`ph_delay') (`ph_year') (`ph_global') ///
        ("Pending review of residual and log-log plots") ///
        ("Pending joint review of tests, plots and clinical importance")

    * A broadly horizontal smooth supports a constant effect over time.
    * A sustained trend warrants investigation; do not require the line to be zero.
    estat phtest, plot(delayed_dx) ///
        title("UC first biologic: diagnostic delay") ///
        subtitle("`ph_label'") ///
        xtitle("Years since diagnosis") ///
        ytitle("Scaled Schoenfeld residuals") ///
        msize(tiny) mcolor(gs12) ///
        lineopts(lcolor(navy) lwidth(medthick)) ///
        graphregion(color(white)) name(PH_UCbio_`ph_model'_delay, replace)

    graph export "`ph_outdir'/`ph_model'_delay_Schoenfeld.png", replace width(1800)
    graph export "`ph_outdir'/`ph_model'_delay_Schoenfeld.pdf", replace

    * In the adjusted model, diagnosis year also has a PH assumption.
    if "`ph_model'" == "C" {
        estat phtest, plot(ph_ucbio_year_c) ///
            title("UC first biologic: calendar year of diagnosis") ///
            subtitle("Year adjusted: common sample") ///
            xtitle("Years since diagnosis") ///
            ytitle("Scaled Schoenfeld residuals") ///
            msize(tiny) mcolor(gs12) ///
            lineopts(lcolor(maroon) lwidth(medthick)) ///
            graphregion(color(white)) name(PH_UCbio_C_year, replace)

        graph export "`ph_outdir'/C_year_Schoenfeld.png", replace width(1800)
        graph export "`ph_outdir'/C_year_Schoenfeld.pdf", replace
    }
}

postclose `ph_handle'

* Supplementary unadjusted log-log plot for the figure's actual sample.
* Approximate parallelism supports PH. Judge sparse tails cautiously.
* This plot does not replace residual diagnostics for the adjusted model.
stphplot if ph_ucbio_original_sample == 1, by(delayed_dx) ///
    title("UC first biologic: log-log diagnostic") ///
    subtitle("Unadjusted: full sample") ///
    xtitle("Log of years since diagnosis") ///
    graphregion(color(white)) name(PH_UCbio_loglog, replace)

graph export "`ph_outdir'/A_delay_loglog.png", replace width(1800)
graph export "`ph_outdir'/A_delay_loglog.pdf", replace

* Export a short table; leave the patient dataset in memory.
preserve
use "`ph_results'", clear
format delay_ph_p year_ph_p global_ph_p %9.6f
list model n_participants n_events delay_ph_p year_ph_p global_ph_p, ///
    noobs abbreviate(32)
export delimited using "`ph_outdir'/UC_biologic_PH_summary.csv", replace
restore

* stphplot can fit models internally; return to the adjusted model.
estimates restore PH_UCbio_C
display as text "Diagnostics saved in: `c(pwd)'/`ph_outdir'"
display as text "Check N/events against your fitted models before interpretation."
display as text "Your latest shared UC results had N=2213 and 838 events in both models."
display as text "No PH conclusion is assigned automatically from a p-value."
log close ph_ucbio

* INTERPRETATION / NEXT STEP (no further models run below):
* 1. Review the delay-specific test, the year-specific test, and the global test.
* 2. Inspect the corresponding smooths for sustained time trends.
* 3. If findings are inconclusive, review event density/risk sets and discuss
*    with Luke. A nonsignificant p-value does not prove PH.
* 4. If delay clearly changes with time, consider a time-varying delay effect.
*    Choose its time function from the diagnostic pattern and clinical context.
*    For example ONLY, when a log-time interaction is appropriate:
*
*    stcox delayed_dx c.ph_ucbio_year_c if ph_ucbio_common_sample == 1, ///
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
* OTHER OUTCOMES:
* Apply the same sequence immediately after each corresponding standard Cox
* model. First reset stset to THAT outcome with its original follow-up limit.
* Check the actual unadjusted figure sample and the year-adjusted sample.
* For CD/UC first immunosuppressant and first biologic, your models used 10 years.
* Your shared surgery models did not specify an administrative exit limit;
* do not add one merely for a diagnostic plot.
*
* Official documentation:
* https://www.stata.com/manuals15/ststcoxph-assumptiontests.pdf
* https://www.stata.com/manuals/stphplotsright-censored.pdf
* https://www.stata.com/manuals/ststcox.pdf
