* IBD project* 
***HS

********///////////////////////////////////////////////Labeling\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\*********

label define Gender 1 "Female" 0 "Male"
label values Gender Gender

label define Age 0 "less than 45yr" 1 "above 45yr"
label values Age Age

label define DiagDelay 0 "on time" 1 "with delay"
label values DiagDelay DiagDelay

label define HealthStates 0 "Not active" 1 "Mild" 2 "Moderate" 3 "Severe"
label values HealthStates HealthStates

label define Surgery 0 "No surgery" 1"with surgery"
label values Surgery Surgery

label define Flare 0 "no flare" 1 "one time flare" 2 "2 times flare" 3 "3 time flare" 4 "4 times flare" 5 "5 times" 6 "more than 5 time flare"
label values Flare Flare

label define AE 0 "no visit" 1 "one visit" 2 "2 times visit" 3 "3 time visit" 4 "4 times visit" 5 "5 times visit" 6 "more than 5 time visit"
label values AE AE

label define HospitalAdmit 0 "no admission" 1 "one time admission" 2 "2 times admission" 3 "3 times admission" 4 "4 times admission" 5 "5 times admission" 6 "more than 5 times admission"
label values HospitalAdmit HospitalAdmit

label define MentalVisit 0 "No mental visit" 1 "with mental visit"
label values MentalVisit MentalVisit

label define ColonScreen 0 "no colonoscopy screening" 1 "with colonoscopy screening"
label values ColonScreen ColonScreen

label define Complication 0 "no complication" 1 "with complication" 
label values Complication Complication

label define AdviceLine  0 "No" 1 "Yes"
label values AdviceLine AdviceLine
 
label define CarePlan  0 "No"  1 "Yes"
label values CarePlan CarePlan

label define Steroid  0 "No steroid"  1 "Less than 3 months" 2 "4 - 6 months" 3 "7 - 9 months" 4 "10 - 12 months"
label values Steroid Steroids
 
label define CareQuality 0 "Poor"  1 "good"
label values CareQuality CareQuality
 
label define CopeDisease 0 "can`t cope"  1 "able to cope" 
label values CopeDisease CopeDisease
 
label define Country  0 "England" 1 "Scotland" 2"Northern Ireland" 3 "Wales"
label values Country Country
 
label define Ethnic 0 "English / Scottish / Welsh / Northern Irish / British" 1 "Irish" 2 "African" 3 "Indian" 4 "Pakistani" 5 "White and Asian" 6 "Other"
label values Ethnic Ethnic




                    ********** /////////////////////////////////////////////////////////////////////**************

*summary tables 

list userId Gender Age DiagAge DiagTime DiagDelay HealthStates Surgery Country Ethnic in 1/5

tab Gender
tab Age
tab HealthStates
tab Ethnic

*Excling not active patients from the table:
tab HealthStates if HealthStates != 0

by DiagDelay, sort : tabulate HealthStates if HealthStates !=0



*Health states:
tab HealthStates DiagDelay, chi2

*for patients diagnosed less than 2 years:
tab HealthStates DiagDelay if DiagTime==0, chi2
tab HealthStates DiagDelay if DiagTime==1, chi2
 
 *** (HS: 5th Jul 2024: odd including diagtime ==1 in the data analsyis, it should be filtered in excel file )


 *surgery
by DiagDelay, sort: tab HealthStates Surgery if HealthStates !=0 , chi2
by HealthStates, sort : logistic Surgery DiagDelay
 
 
 
 * Mental visit:
by HealthStates, sort : logistic MentalVisit DiagDelay
by HealthStates DiagTime, sort : logistic MentalVisit DiagDelay

by DiagTime, sort : logistic MentalVisit DiagDelay if HealthStates !=0

 *colonoscopy:
by DiagDelay, sort: tab HealthStates ColonScreen
by DiagDelay, sort: tab HealthStates ColonScreen, row nofreq
by DiagDelay, sort: tab HealthStates ColonScreen if HealthStates !=0 , row nofreq 


*Steroid
tab HealthStates Steroid, chi2
tab Steroid DiagDelay if DiagTime==0, chi2
tab Steroid DiagDelay if DiagTime==1, chi2

by DiagTime, sort : poisson Steroid DiagDelay. OR


*AdviceLine

logistic AdviceLine DiagDelay



*CarePlan
logistic CarePlan DiagDelay



*CareQuality
logistic CareQuality DiagDelay 



*CopeDisease
by DiagTime, sort : logistic CopeDisease DiagDelay


///////////Extra///////

keep if DiagTime == 0

twoway (kdensity DiagAg if DiagDelay == 0) (kdensity DiagAg if DiagDelay == 1),title("Kernel Density Plot of DiagAg by DiagDelay for DiagTime = 0") xtitle("DiagAg") ytitle("Density") legend(label(1 "DiagDelay = 0") label(2 "DiagDelay = 1"))
 
 
 
 
 
 
 
 
 
 

