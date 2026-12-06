* Run from the repository root in a fresh Stata session.
* Supply absolute paths to the private extract and an existing private output directory.
version 18
set more off
args source results
if missing("`source'") | missing("`results'") {
    display as error "Supply the extract path and output directory. See README.md."
    exit 198
}
local root "`c(pwd)'"
confirm file "`source'"
* Protect unsaved data. Stata will refuse to replace modified data.
use "`source'"
cd "`results'"
capture log close mainibd
log using "analysis.log", text replace name(mainibd)
capture noisily do "`root'/stata/run.do" "`root'"
local status = _rc
capture log close mainibd
cd "`root'"
if `status' {
    display as error "Run stopped. Inspect analysis.log in the private results directory."
    exit `status'
}
display "Completed. Review analysis.log and the diagnostic plots."
