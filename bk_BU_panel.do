////////////////////////////////////
//Panel regressionswith Barro Uribe data of 150 years, single world temperature
////////////////////////////////////

cd "C:\Users\VENMANSF\OneDrive - London School of Economics\Research projects\Damages\Bilal&Kanzig"
use "data\micc_bu_panel.dta", clear
rename lnrgdppc_world_bud lnGDPw
rename rgdp_bud GDP
rename pop_bud pop
rename lnrgdppc_bud lnGDP 
rename lnrgdppc_gmd lnGDP2
rename gtmp_noaa_aw_dtfe2s Tshock  //temperature shock error from model with 2 lags
rename gtmpanom_noaa_aw Tshock2   //raw temperature anomaly
rename gtmp_noaa_aw 		Tlevel
//define as panel
egen id=group(country_code)
xtset id year
//define Tshocks with different hamiltonian filters at h=2
forvalues i=2/6{
	reg Tshock L(2/`=`i'+1').Tshock
	predict Tshock_h2_p`i', residuals  //Hamiltonian filter 
	label variable Tshock_h2_p`i' "Hamilton filter with h=2, p=`i'"
}
//define Tshocks with hamiltonian filter with h=4 and p=6
reg Tshock L(4/9).Tshock
predict Tshock_h4_p6, residuals  //Hamiltonian filter 
label variable Tshock_h4_p6 "Hamilton filter with h=4, p=6"
//define Tshocks with hamiltonian filter with h=1 and p=6
reg Tshock L(1/6).Tshock
predict Tshock_h1_p6, residuals  //Hamiltonian filter 
label variable Tshock_h1_p6 "Hamilton filter with h=1, p=6"


//define different GDP growth series
forvalues i= 1/11{  //b&k call the first difference d0GDP, I call it d1GDP
	local h=`i'-1   //first regression is horizon 0 (period 0 in the IRF)
	qui gen 	d`i'GDPw= F`h'.lnGDPw - L1.lnGDPw 
	qui gen 	d`i'GDP= F`h'.lnGDP - L1.lnGDP
	//GMD database
	qui gen 	d`i'GDP2 = F`h'.lnGDP2 - L1.lnGDP2 
	//mean between GMD and BUD and winsorized at 5%
	qui gen 	d`i'GDP3 = (d`i'GDP + d`i'GDP2)/2 
	qui replace d`i'GDP3 = d`i'GDP if d`i'GDP3==.
	qui summarize d`i'GDP3, detail
	qui replace d`i'GDP3 = r(p95) if d`i'GDP3 > r(p95) & d`i'GDP!=. 
	qui replace d`i'GDP3 = r(p5) if d`i'GDP3 < r(p5)
	//BU winsorized at 5%
	qui gen 	d`i'GDP4 = d`i'GDP 
	qui summarize d`i'GDP, detail
	qui replace d`i'GDP4 = r(p95) if d`i'GDP > r(p95) & d`i'GDP!=. 
	qui replace d`i'GDP4 = r(p5) if d`i'GDP < r(p5)
	//BU truncated at 5%
	qui gen 	d`i'GDP5 = d`i'GDP  if d`i'GDP > r(p5) & d`i'GDP < r(p95) 
	//robust= BU winsirized 5% and max 5% diff between BUD and GMD
	qui gen 	d`i'GDP_diff= abs(d`i'GDP - d`i'GDP2)
	qui gen 	d`i'GDP6 = d`i'GDP4 if d`i'GDP_diff <5 
}
gen commod = D.lnpcom 

*sample
keep if year >= 1860
keep if year <= 2019 
keep id year *GDP*  Tshock* Tlevel pop  treasury10y recessiondates subregion_en country_code* commod


gen lintrend = year - 1860 + 1
gen quadtrend = lintrend^2 / 10000
gen horizon = _n-1
gen zero = 0
gen pvalue5 = 0.05
global N_MonteCarlo 2000

//preallocate variables 
forvalues i=1/20{
	gen IRF_BK_`i'=.
	gen IRF_BKup95_`i'=.
	gen IRF_BKlo95_`i'=.
	gen IRF_BKup95_robust_`i'=.
	gen IRF_BKlo95_robust_`i'=.
}
forvalues i=1/$N_MonteCarlo{
	gen IRF_mean_`i'=.
}
levelsof country_code, local(countries)
foreach c of local countries{
	gen IRF_country_`c'=.
	gen IRF_countryup95_`c'=.
	gen IRF_countrylo95_`c'=.
}


summarize d1GDPw, detail
gen recession_p5 = d1GDPw<r(p5)
gen recession_p25 = d1GDPw<r(p25)
summarize d1GDP, detail
gen recession_local_p5 = d1GDP<r(p5)
gen recession_local_p25 = d1GDP<r(p25)

gen AR6 = .
gen IRF_p = .
gen IRF_p_xtscc = .
gen IRF_p_reghdfe = .
gen IRF_z_xtscc = .
gen IRF_z_reghdfe = .
gen IRF_N = .
gen distr_lag0  = .
gen distr_lag5  = .
gen distr_lag10 = .
gen IRF_Ncountry_neg = .
gen IRF_Ncountry_pos = .

reg Tshock L(1/6).Tshock
scalar b0=_b[_cons]
scalar b1=_b[L1.Tshock]
scalar b2=_b[L2.Tshock]
scalar b3=_b[L3.Tshock]
scalar b4=_b[L4.Tshock]
scalar b5=_b[L5.Tshock]
scalar b6=_b[L6.Tshock]
scalar rmse = e(rmse)

//add p and z values from a preceding run (estimating Monte Carlo takes several hours)
drop IRF_p* IRF_z* 
merge 1:1 horizon using "irf_p_panel.dta" //to upload older results
drop _merge


//////////////////////////////////////////////////////
//regress with a AR6 autocorrelated random series | all covariates of B&K
foreach xxx in "xtscc" "reghdfe" {
	replace IRF_N = 0
	sort id year
	forvalues i=1/$N_MonteCarlo{	
		qui replace AR6 = b0 + rnormal(0, rmse)                                                            if _n == 1
		qui replace AR6 = b0 + b1*L.AR6 + rnormal(0, rmse)                                                 if _n == 2
		qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + rnormal(0, rmse)                                     if _n == 3
		qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + b3*L3.AR6 + rnormal(0, rmse)                         if _n == 4
		qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + b3*L3.AR6 + b4*L4.AR6 + rnormal(0, rmse)             if _n == 5
		qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + b3*L3.AR6 + b4*L4.AR6 + b5*L5.AR6 + rnormal(0, rmse) if _n == 6
		qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + b3*L3.AR6 + b4*L4.AR6 + b5*L5.AR6 + b6*L6.AR6 + rnormal(0, rmse) if _n > 6 & _n <= 160
		bysort year (id): replace AR6 = AR6[1]
		sort id year
		forvalues h= 1/11{
			if "`xxx'" == "xtscc"   qui xtscc   d`h'GDP L(0/4).AR6  L(0/4).(recessiondates) L(1/4).(d1GDPw  commod treasury10y) c.lintrend#i.subregion_en, fe lag(4)
			if "`xxx'" == "reghdfe" qui reghdfe d`h'GDP L(0/4).AR6  L(0/4).(recessiondates) L(1/4).(d1GDPw  commod treasury10y) c.lintrend#i.subregion_en, absorb(id) vce(cluster year) 
			replace IRF_mean_`i' = _b[AR6] if _n==`h'
			replace IRF_N = IRF_N + 1 if abs(_b[AR6]) > 1.96 * _se[AR6] & _n==`h'
			if `h'==1  replace distr_lag0  = _b[AR6]  in `i'
			if `h'==6  replace distr_lag5  = _b[AR6]  in `i'
			if `h'==11 replace distr_lag10 = _b[AR6]  in `i'
		}
	}
	//Plot pvalue
	replace IRF_p_`xxx' = IRF_N/$N_MonteCarlo
	replace IRF_z_`xxx' = invnormal(1-IRF_p_`xxx'/2)
	sort id year
	line IRF_p_`xxx' horizon if _n<=11 , ytitle("P-value") xtitle("Years")  legend(off) graphregion(color(white)) //title("Random AR6 B&K regressors pvalue")
	graph export "Graphs/Random_panel_`xxx'_pvalue.png", replace 
	//Plot kernel density at horizons 1, 5, 10 
	twoway ///
		(kdensity distr_lag0,  lcolor(blue)  lwidth(medium)) ///
		(kdensity distr_lag5,  lcolor(red)   lwidth(medium)) ///
		(kdensity distr_lag10, lcolor(green) lwidth(medium)) ///
		, legend(order(1 "Horizon 0" 2 "Horizon 5" 3 "Horizon 10")) ///
		xtitle("IRF coefficient") xlabel(-30(10)30) ytitle("Density") graphregion(color(white)) ///
		scheme(s2color) //title("Panel LP Distribution of IRF for AR6 random temperatures")
	graph export "Graphs/Random_panel_`xxx'_distributions.png", replace
	//Plot 20 random IRF's
	local varlist 
	forvalues i = 1/20 {
		local varlist `varlist' IRF_mean_`i'
	}
	line `varlist' horizon if _n<=11 , legend(off) graphregion(color(white)) ytitle("GDP loss (%)") xtitle("Years")
	graph export "Graphs/Random_panel_`xxx'_mean.png", replace
}
line IRF_p_xtscc IRF_p_reghdfe pvalue5 horizon if _n<=11 , ytitle("P-value") xtitle("Years")  legend(order(1 "Driscoll-Kraay" 2 "2-Way Clustering" 3 "Unbiased")) graphregion(color(white)) //title("Random AR6 B&K regressors pvalue")
graph export "Graphs/Random_panel_pvalue.png", replace

preserve
keep in 1/10
keep IRF_p* IRF_z* horizon  
save "irf_p_panel.dta", replace
restore
sort id year

////////////////////////////////////////////////////
//Local Projection with different covariates
sort id year
forvalues i= 7/7{
	forvalues h= 1/11{   
		if `i'==1 qui xtscc d`h'GDP L(0/4).Tshock L(1/4).d1GDP , fe lag(4) //only temp and gdp lags 
		if `i'==2 qui xtscc d`h'GDP L(0/4).Tshock L(1/4).d1GDP if (year<1914 | year>1919 ) & (year<1940 | year>1945), fe lag(4) //only temp and gdp lags without world wars
		if `i'==3 qui xtscc d`h'GDP L(0/4).Tshock L(0/4).(recessiondates) L(1/4).(d1GDPw ) 					 c.lintrend#i.subregion_en , fe lag(4) //bk no commod, no treasury10y
		if `i'==4 qui xtscc d`h'GDP L(0/4).Tshock L(0/4).(recessiondates) L(1/4).(d1GDPw commod treasury10y) 						   , fe lag(4) //bk no trend
		if `i'==5 qui xtscc d`h'GDP L(0/2).Tshock L(0/2).(recessiondates) L(1/2).(d1GDPw commod treasury10y) c.lintrend#i.subregion_en , fe lag(4) //bk 2 lags
		if `i'==6 qui xtscc d`h'GDP L(0/4).Tshock 						  L(1/4).(d1GDPw commod treasury10y) c.lintrend#i.subregion_en , fe lag(4) //bk no recessions
		if `i'==7 qui xtscc d`h'GDP L(0/4).Tshock L(0/4).(recessiondates) L(1/4).(d1GDPw commod treasury10y) c.lintrend#i.subregion_en  if (year<1914 | year>1919 ) & (year<1940 | year>1945), fe lag(4)  //bk without world wars
		if `i'==8 qui xtscc d`h'GDP L(0/4).Tshock L(0/4).(recessiondates) L(1/4).(d1GDPw commod treasury10y) c.lintrend#i.subregion_en, fe lag(4)  //bk main result
		replace IRF_BK_`i' = _b[Tshock] if _n==`h' 
		replace IRF_BKup95_`i' =_b[Tshock] + 1.96 * _se[Tshock] if _n==`h'
		replace IRF_BKlo95_`i' =_b[Tshock] - 1.96 * _se[Tshock] if _n==`h'	
		replace IRF_BKup95_robust_`i' =_b[Tshock] + 1.96 * _se[Tshock]  * 1.96 / IRF_z_xtscc if _n==`h'
		replace IRF_BKlo95_robust_`i' =_b[Tshock] - 1.96 * _se[Tshock]  * 1.96 / IRF_z_xtscc if _n==`h'	
	}
	twoway (rarea IRF_BKup95_robust_`i' IRF_BKlo95_robust_`i' horizon if _n<=11, lwidth(none) fcolor(blue%20))(rarea IRF_BKup95_`i' IRF_BKlo95_`i' horizon if _n<=11, lwidth(none) fcolor(blue%40))(line IRF_BK_`i' zero horizon if _n<=11 , lcolor(blue black)),ytitle("GDP loss (%)") xtitle("Years") ylabel(-40(10)10) legend(off) graphregion(color(white)) 
	graph export "Graphs/bk_panel_`i'.png", replace
}
////////////////////////////////////////////////////////
//Local Projection with different lags in Hamiltonian filter
sort id year
rename Tshock_h4_p6 Tshock_h2_p7  //change the name to make the loop work
rename Tshock_h1_p6 Tshock_h2_p8 
forvalues i= 2/8{ //p=2 has lowest effect, p=6 is main specification
	forvalues h= 1/11{   
		qui xtscc d`h'GDP L(0/4).Tshock_h2_p`i'  L(1/4).(d1GDPw commod treasury10y) c.lintrend#i.subregion_en  , fe lag(4)		//bk no recessions 
		replace IRF_BK_`i' = _b[Tshock_h2_p`i'] if _n==`h' 
		replace IRF_BKup95_`i' =_b[Tshock_h2_p`i'] + 1.96 * _se[Tshock_h2_p`i'] if _n==`h'
		replace IRF_BKlo95_`i' =_b[Tshock_h2_p`i'] - 1.96 * _se[Tshock_h2_p`i'] if _n==`h'	
		replace IRF_BKup95_robust_`i' =_b[Tshock_h2_p`i'] + 1.96 * _se[Tshock_h2_p`i']  * 1.96 / IRF_z_xtscc if _n==`h'
		replace IRF_BKlo95_robust_`i' =_b[Tshock_h2_p`i'] - 1.96 * _se[Tshock_h2_p`i']  * 1.96 / IRF_z_xtscc if _n==`h'	
	}
	
	twoway (rarea IRF_BKup95_robust_`i' IRF_BKlo95_robust_`i' horizon if _n<=11, lwidth(none) fcolor(blue%20))(rarea IRF_BKup95_`i' IRF_BKlo95_`i' horizon if _n<=11, lwidth(none) fcolor(blue%40))(line IRF_BK_`i' zero horizon if _n<=11 , lcolor(blue black)), ytitle("GDP loss (%)") xtitle("Years") ylabel(-40(10)10) legend(off) graphregion(color(white)) 
	graph export "Graphs/bk_panel_Tshock_p`i'.png", replace
}
rename Tshock_h2_p7 Tshock_h4_p6 //revert back to the correct name
rename Tshock_h2_p8 Tshock_h1_p6 
//////////////////////////////////////////////////////
//Local Projection with different treatment of GDP growth outliers: 
//2)GMD database on growth of GDP, 3)mean of GMD and BU database and winsorize at 5%, 4) winsorize 5% 5)truncate 5%, 6)winsorize 5% + missing if difference with GMD > 5% 7) recessions as p5 of world GDP growth 8) recession as p25 of world GDP growth 9) recession as p5 of local GDP growth 10) recession as p25 of local GDP growth 11) weighted by population 12) weighted by GDP 13) weighted by GDP and recession as p25 of local GDP growth 14) weighted by GDP and recession as p25 of world growth 15) weighted by GDP, recession as p25 of world GDP growth, mean of GMD and BU and winsorized at 5% 15) weighted by GDP, recession as p25 of world GDP, winsorize 5% + missing if difference with GMD > 5%
forvalues i= 2/16{ 
	forvalues h= 1/11{   
		if `i' <= 6  qui xtscc   d`h'GDP`i' L(0/4).Tshock  L(1/4).(d1GDPw commod treasury10y) c.lintrend#i.subregion_en , fe lag(4) //bk no recessions
		if `i' == 7  qui xtscc   d`h'GDP  L(0/4).Tshock  L(1/4).(recession_p5        d1GDPw commod treasury10y) c.lintrend#i.subregion_en , fe lag(4) 
		if `i' == 8  qui xtscc   d`h'GDP  L(0/4).Tshock  L(1/4).(recession_p25       d1GDPw commod treasury10y) c.lintrend#i.subregion_en , fe lag(4)  
		if `i' == 9  qui xtscc   d`h'GDP  L(0/4).Tshock  L(1/4).(recession_local_p5  d1GDPw commod treasury10y) c.lintrend#i.subregion_en , fe lag(4) 
		if `i' == 10 qui xtscc   d`h'GDP  L(0/4).Tshock  L(1/4).(recession_local_p25 d1GDPw commod treasury10y) c.lintrend#i.subregion_en , fe lag(4) 
		if `i' == 11 qui reghdfe d`h'GDP  L(0/4).Tshock  L(1/4).(					 d1GDPw commod treasury10y) c.lintrend#i.subregion_en [pweight=pop], absorb(id) vce(cluster year)  
		if `i' == 12 qui reghdfe d`h'GDP  L(0/4).Tshock  L(1/4).(					 d1GDPw commod treasury10y) c.lintrend#i.subregion_en [pweight=GDP], absorb(id) vce(cluster year)  
		if `i' == 13 qui reghdfe d`h'GDP  L(0/4).Tshock  L(1/4).(recession_local_p25 d1GDPw commod treasury10y) c.lintrend#i.subregion_en [pweight=GDP], absorb(id) vce(cluster year)  
		if `i' == 14 qui reghdfe d`h'GDP  L(0/4).Tshock  L(1/4).(recession_p25 		 d1GDPw commod treasury10y) c.lintrend#i.subregion_en [pweight=GDP], absorb(id) vce(cluster year)  
		if `i' == 15 qui reghdfe d`h'GDP3 L(0/4).Tshock  L(1/4).(recession_p25 		 d1GDPw commod treasury10y) c.lintrend#i.subregion_en [pweight=GDP], absorb(id) vce(cluster year)  
		if `i' == 16 qui reghdfe d`h'GDP6 L(0/4).Tshock  L(1/4).(recession_p25 		 d1GDPw commod treasury10y) c.lintrend#i.subregion_en [pweight=GDP], absorb(id) vce(cluster year) 
		replace IRF_BK_`i' = _b[Tshock] if _n==`h' 
		replace IRF_BKup95_`i' =_b[Tshock] + 1.96 * _se[Tshock] if _n==`h'
		replace IRF_BKlo95_`i' =_b[Tshock] - 1.96 * _se[Tshock] if _n==`h'	
		replace IRF_BKup95_robust_`i' =_b[Tshock] + 1.96 * _se[Tshock]  * 1.96 / IRF_z_xtscc if _n==`h'
		replace IRF_BKlo95_robust_`i' =_b[Tshock] - 1.96 * _se[Tshock]  * 1.96 / IRF_z_xtscc if _n==`h'	
	}
	twoway (rarea IRF_BKup95_robust_`i' IRF_BKlo95_robust_`i' horizon if _n<=11, lwidth(none) fcolor(blue%20))(rarea IRF_BKup95_`i' IRF_BKlo95_`i' horizon if _n<=11, lwidth(none) fcolor(blue%40))(line IRF_BK_`i' zero horizon if _n<=11 , lcolor(blue black)), ytitle("GDP loss (%)") xtitle("Years") ylabel(-40(10)10) legend(off) graphregion(color(white)) 
	graph export "Graphs/bk_panel_GDPwin_`i'.png", replace
}

//////////////////////////////////////////////////////////////////
//compare effects for different countries 
//(less significant results without time trend as a variable)
//This is not really meaningful if standard errors are wrong. Better would be to apply the AR6 placebo test to every country. 
sort id year
levelsof country_code, local(countries)
replace IRF_Ncountry_neg = 0
replace IRF_Ncountry_pos = 0
foreach c of local countries {
	display "`c'"
	if "`c'" != "IRL" & "`c'" != "MYS"  & "`c'" != "PHL" & "`c'" != "SGP" {  //IRL less than 10 observations. MYS gap in WOII
		forvalues h= 1/11{
			qui newey d`h'GDP L(0/4).Tshock  L(0/4).(recessiondates) L(1/4).(d1GDP commod treasury10y) lintrend if country_code=="`c'", lag(4) //robust //   //newey gives error "year is not regularly spaced", unclear why
			replace IRF_country_`c' = _b[Tshock] if _n==`h'
			replace IRF_countryup95_`c' =_b[Tshock] + 1.96 * _se[Tshock] if _n==`h'
			replace IRF_countrylo95_`c' =_b[Tshock] - 1.96 * _se[Tshock] if _n==`h'
			replace IRF_Ncountry_neg  = IRF_Ncountry_neg + 1 if IRF_countryup95_`c' < 0 & _n==`h'
			//replace IRF_Ncountry_pos  = IRF_Ncountry_pos + 1 if IRF_countrylo95_`c' > 0 & _n==`h'
			if `h' == 11 twoway (rarea IRF_countryup95_`c' IRF_countrylo95_`c' horizon if _n<=11, lwidth(none) fcolor(blue%40))(line IRF_country_`c' zero horizon if _n<=11 , lcolor(blue black)), ytitle("GDP loss (%)") xtitle("Years") ylabel(-75(25)25) legend(off) graphregion(color(white)) title("`c'")
			graph export "Graphs/countries_`c'.png", replace 
		}
	}
}
//graph with number of countries with significant results
line IRF_Ncountry_neg horizon if _n<=11 , ytitle("GDP loss (%)") xtitle("Years") legend(off) graphregion(color(white)) //title("# countries with significant neg effect IRF, B&K regressors (N=42)")
graph export "Graphs/countries_N_neg.png", replace
//graph with random colors
line IRF_country_* horizon if _n<=11 ,  legend(off) graphregion(color(white)) //title("IRF per country mean, B&K regressors ")
graph export "Graphs/Countries_mean_randomcolor.png", replace
//graph with colors ranking temperature
//rank countries by mean temperature
bys id: egen Tmean=mean(Tlevel) 
preserve
    bysort id: keep if _n == 5   // one row per country (Tmean is constant within country)
    keep country_code country_code_en Tmean 
    sort Tmean
    gen temp_rank = _n                         // 1 = coldest, N = hottest
    //tempfile ranks
    save "countryranks.dta", replace 
restore
merge m:1 country_code using "countryranks.dta", keepusing(temp_rank) nogen

sort temp_rank year
levelsof country_code, local(countries_sorted)
local N_countries : word count `countries_sorted'

*Pre-compute one RGB color per rank Blue (0,0,255) → Red (255,0,0) linear interpolation
//define colors from blue to red with white in the middle
forvalues i = 1/`N_countries' {
    local t = (`i' - 1) / (`N_countries' - 1)
    if `t' <= 0.5 {
        // Blue to White
        local r = round(255 * 2 * `t')
        local g = round(255 * 2 * `t')
        local b = 255
    }
    else {
        // White to Red
        local r = 255
        local g = round(255 * 2 * (1 - `t'))
        local b = round(255 * 2 * (1 - `t'))
    }
    local color`i' "`r' `g' `b'"
}

*Build and draw twoway plot 
local plots ""
local i 0
foreach c of local countries_sorted {
    local ++i
    local plots `"`plots' (line IRF_country_`c' h if  _n <= 10, lcolor("`color`i''") lwidth(thin))"'
}
twoway `plots', ytitle("GDP loss (%)") xtitle("Years") legend(off) graphregion(color(white)) //    ytitle("IRF") xtitle("Horizon") title("Country IRFs: cold (blue) → hot (red)")
graph export "Graphs/Countries_mean.png", replace

/*


line IRF_Ncountry_pos horizon if _n<=11 ,  legend(off) graphregion(color(white)) //title("# countries with significant pos effect IRF, B&K regressors (N=42)")
graph export "Graphs/countries_N_pos.png", replace


line IRF_countryup95_* horizon if _n<=11,  legend(off) graphregion(color(white)) //title("Countries upper line of 95 uncertainty interval, B&K regressors ")
graph export "Graphs/Countries_upper.png", replace
line IRF_countrylo95_* horizon if _n<=11,  legend(off) graphregion(color(white)) //title("Countries lower line of 95 uncertainty interval, B&K regressors ")
graph export "Graphs/Countries_lower95.png", replace
