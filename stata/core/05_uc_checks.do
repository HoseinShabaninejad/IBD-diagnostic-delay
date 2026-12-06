* UC costs and date sensitivity. Run on the prepared BioResource extract.
version 18
preserve
capture stset, clear

* 2. Figure 7C. Compare recorded counts with an illustrative alternative.
* The original projection counts recorded events across the full UC cohort.
* The alternative applies each group's known-status proportion to its full size.
* Both keep the observed group mix. Neither controls for duration of follow-up.
keep if diagnosis == 2
assert inlist(delayed_dx,0,1)
assert inlist(colectomy_event,0,1) | missing(colectomy_event)
tabulate delayed_dx colectomy_event, missing
local unit = 13025
local uk = 342531
local total = _N
foreach g in 0 1 {
    quietly count if delayed_dx == `g'
    local n = r(N)
    quietly count if delayed_dx == `g' & !missing(colectomy_event)
    local known = r(N)
    quietly count if delayed_dx == `g' & colectomy_event == 1
    local events = r(N)
    local cost = `events' * `unit'
    local raw`g' = `cost' * `uk' / `total'
    local alt`g' = `cost' * `uk' / `total' * `n' / `known'
    display _newline "Delay group " `g' " (0 timely, 1 delayed)"
    display "Recorded events " `events' "   Known status " `known' "   Total " `n'
    display "Recorded cohort cost, GBP       " %15.0fc `cost'
    display "Projected UK total, GBP          " %15.0fc `raw`g''
    display "Alternative UK total, GBP        " %15.0fc `alt`g''
}
display "UK difference, delayed minus timely (GBP) " %15.0fc (`raw1'-`raw0')
display "Alternative difference (GBP)              " %15.0fc (`alt1'-`alt0')

* 3. Figure 5B. Identify why some operations and non-events are absent.
tempvar month yearonly valid
generate byte `month' = !missing(ibd_diag_date)
generate byte `yearonly' = missing(ibd_diag_date) & !missing(ibd_diag_year)
generate byte `valid' = !missing(time_to_colectomy,colectomy_event,delayed_dx) & time_to_colectomy > 0
assert `month' == !missing(ibd_diag_date_day)
tabulate delayed_dx `valid', row
display "Recorded operations with unavailable analysis time"
count if colectomy_event == 1 & missing(time_to_colectomy)
display "Recorded operations with non-positive analysis time"
count if colectomy_event == 1 & time_to_colectomy <= 0
display "Operations in the same calendar year as diagnosis"
count if colectomy_event == 1 & !missing(colectomy_time,ibd_diag_year) & colectomy_time == ibd_diag_year
display "Year-only diagnosis records by delay and event status"
tabulate delayed_dx colectomy_event if `yearonly', missing
display "Year-only records by event status and inclusion in Figure 5B"
tabulate colectomy_event `valid' if `yearonly', missing

* 4. Unadjusted and diagnosis-year-adjusted Cox models. Stata defaults to Breslow ties.
* The original model can retain operations with year-only dates, while non-events
* require a diagnosis month to calculate time to consent. Only the second analysis
* applies the same diagnosis-month requirement regardless of operation status.
foreach fit in original month_available {
    local rule "`valid' == 1"
    if "`fit'" == "month_available" local rule "`valid' == 1 & `month' == 1"
    display _newline "UC colectomy analysis   `fit'"
    stset time_to_colectomy if `rule', failure(colectomy_event == 1)
    tabulate delayed_dx _d if _st == 1, row
    stcox ib0.delayed_dx
    stcox ib0.delayed_dx c.ibd_diag_year
    * To plot each curve during an interactive run, uncomment the next line.
    * sts graph, by(delayed_dx) risktable name(km_`fit', replace)
}
* Original HR about 1.90 (2217 people, 68 events).
* Month available HR about 0.95 (2199 people, 50 events).
* Neither fit resolves same-year surgery or missing follow-up. Check the source
* dates and the appropriate censoring date before revising the main analysis.
restore
