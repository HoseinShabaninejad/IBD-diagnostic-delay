* Table 2 and Figure 3. Raw two-sided Wald p-values (robust variance for multivariable models).
version 18
tempname out
tempfile estimates
postfile `out' byte disease str16 model str60 term long n double odds_ratio lower upper p_raw using "`estimates'"
local shared age_group gender smoking_history
foreach g in 1 2 {
    local vars `shared' location_combined_CD behaviour_CD perianal_CD_bin
    if `g' == 2 local vars `shared' max_extent_UC_final
    local terms
    quietly count if diagnosis == `g'
    local n = r(N)
    foreach v of local vars {
        quietly count if diagnosis == `g' & missing(`v')
        display "`v' unavailable " r(N) " of " `n' " (" %5.1f (100*r(N)/`n') "%)"
        tabulate `v' delayed_dx if diagnosis == `g', column chi2
        local term ib1.`v'
        if inlist("`v'","gender","perianal_CD_bin") local term ib0.`v'
        if "`v'" == "location_combined_CD" local term ib4.`v'
        local terms `terms' `term'
        logistic delayed_dx `term' if diagnosis == `g'
        matrix B = r(table)
        local names : colnames B
        local j = 0
        foreach name of local names {
            local ++j
            if "`name'" != "_cons" & B[2,`j'] > 0 & B[2,`j'] < . {
                post `out' (`g') ("univariable") ("`name'") (e(N)) (B[1,`j']) (B[5,`j']) (B[6,`j']) (B[4,`j'])
            }
        }
    }
    logistic delayed_dx `terms' if diagnosis == `g', vce(robust)
    matrix B = r(table)
    local names : colnames B
    local j = 0
    foreach name of local names {
        local ++j
        if "`name'" != "_cons" & B[2,`j'] > 0 & B[2,`j'] < . {
            post `out' (`g') ("multivariable") ("`name'") (e(N)) (B[1,`j']) (B[5,`j']) (B[6,`j']) (B[4,`j'])
        }
    }
    estimates store predictors`g'
    display "Complete cases " e(N) " of " `n'
    tabulate delayed_dx if e(sample)
    foreach v in Immunosuppressants n_biologics_final {
        tabulate `v' delayed_dx if diagnosis == `g', column chi2
    }
    tabstat disease_duration if diagnosis == `g', by(delayed_dx) statistics(n mean sd p25 p50 p75)
    ttest disease_duration if diagnosis == `g', by(delayed_dx)
    ranksum disease_duration if diagnosis == `g', by(delayed_dx)
}

postclose `out'
preserve
use "`estimates'", clear
* Illustrative BH families are the four disease-by-model panels.
* Confirm the intended testing families before using adjusted values in print.
bysort disease model (p_raw term): generate double p_bh_panel = min(1,p_raw*_N/_n)
gsort disease model -p_raw -term
by disease model: replace p_bh_panel = min(p_bh_panel,p_bh_panel[_n-1]) if _n > 1
sort disease model term
export delimited using "Figure3_estimates.csv", replace
restore
