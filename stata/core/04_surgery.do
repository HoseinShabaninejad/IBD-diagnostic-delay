* CD operative burden. Count each recorded operation slot once.
version 18
preserve
keep if diagnosis == 1
tabulate total_actual_surgery delayed_dx, column missing
tabstat total_actual_surgery, by(delayed_dx) statistics(n sum mean sd p25 p50 p75)
ranksum total_actual_surgery, by(delayed_dx)
ranksum total_actual_surgery if total_actual_surgery > 0 & total_actual_surgery < ., by(delayed_dx)
* Keep wholly unavailable histories missing when reconstructing the total.
tabulate all_surgN_missing delayed_dx, missing
generate byte recorded = 0
forvalues j = 1/5 {
    tabulate surg`j'_typeN delayed_dx, missing
    replace recorded = recorded + inlist(surg`j'_typeN,1,2)
    * Counts by procedure can overlap within a single operation.
    foreach v of varlist surg`j'_* {
        capture confirm numeric variable `v'
        if !_rc {
            if !regexm("`v'","(type|time|date|event|major|any)") {
                tabulate `v' delayed_dx, missing
            }
        }
    }
}
replace recorded = . if all_surgN_missing == 1
count if recorded != total_actual_surgery
restore
