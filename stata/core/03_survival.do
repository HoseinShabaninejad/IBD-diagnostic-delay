* Figures 2, 4 and 5. Export individual panels. HR estimates are in analysis.log.
version 18
preserve
tabulate diagnosis if time_to_diagnosis_total_months == 0
generate double dx_years = time_to_diagnosis_total_months / 12
stset dx_years, failure(diag_event == 1) exit(time 10)
tabulate diagnosis _d if _st
stcox ib1.diagnosis, breslow
sts graph, failure by(diagnosis) risktable(0(2)10) xlabel(0(2)10) ///
    xtitle("Years since symptom onset") ytitle("Cumulative probability of diagnosis") ///
    legend(order(1 "CD" 2 "UC")) title("") name(dx_curve, replace)
graph export "Figure2.pdf", replace
restore

foreach panel in 4A 4B 4C 4D 5A 5B {
    local g = cond(inlist("`panel'","4A","4B","5A"),1,2)
    local time time_to_immuno_years
    local event immuno_event
    local label "Probability without immunosuppressant initiation"
    local limit "exit(time 10)"
    local ticks "0(2)10"
    if inlist("`panel'","4B","4D") {
        local time time_to_first_biologic
        local event biologic_event
        local label "Probability without biologic initiation"
    }
    if "`panel'" == "5A" {
        local time time_to_surg_years
        local event surg1_typeT
        local label "Probability without first qualifying surgery"
        local limit
        local ticks "0(2)24"
    }
    if "`panel'" == "5B" {
        local time time_to_colectomy
        local event colectomy_event
        local label "Probability without colectomy"
        local limit
        local ticks "0(2)24"
        display "Draft UC result. Review date eligibility in 05_uc_checks.do."
    }
    preserve
    keep if diagnosis == `g'
    * Preserve the draft failure rule. Report missing indicators separately.
    count if missing(`event') & `time' > 0 & `time' < .
    display "Positive follow-up with missing indicator " r(N)
    stset `time', failure(`event' == 1) `limit'
    tabulate delayed_dx _d if _st
    stcox ib0.delayed_dx, breslow
    sts graph, by(delayed_dx) risktable(`ticks') xlabel(`ticks') ///
        xtitle("Years since diagnosis") ytitle("`label'") ///
        legend(order(1 "<7 months" 2 ">=7 months")) title("") name(fig`panel', replace)
    graph export "Figure`panel'.pdf", replace
    if "`panel'" == "5A" {
        display "Exploratory CD analysis excluding unknown first surgery status"
        stcox ib0.delayed_dx if !missing(surg1_typeT), breslow
    }
    restore
}
