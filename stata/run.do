version 18
args root
do "`root'/stata/core/01_prepare.do"
do "`root'/stata/core/02_predictors.do"
do "`root'/stata/core/03_survival.do"
do "`root'/stata/core/04_surgery.do"
do "`root'/stata/core/05_uc_checks.do"

* Isolate each group of supplied scripts. The paired sensitivity files need
* the sample flags created by the preceding diagnostics in the same session.
preserve
do "`root'/stata/models/diagnosis_year_sensitivity.do"
restore
foreach group in CD UC {
    foreach drug in immunosuppressant biologic {
        preserve
        do "`root'/stata/models/`group'_first_`drug'_PH_checks.do"
        if "`group'_`drug'" == "CD_immunosuppressant" {
            do "`root'/stata/models/CD_immunosuppressant_year_PH_sensitivity.do"
        }
        restore
    }
}
preserve
do "`root'/stata/models/CD_first_surgery_PH_checks.do"
do "`root'/stata/models/CD_surgery_logtime_sensitivity.do"
restore
preserve
do "`root'/stata/models/UC_colectomy_PH_checks.do"
restore
