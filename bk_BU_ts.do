//////////////////////////////////////////////////////////
//Single time series  with Barro Uribe data of 160 years//
//////////////////////////////////////////////////////////
cd "C:\Users\VENMANSF\OneDrive - London School of Economics\Research projects\Damages\Bilal&Kanzig"
clear
use "data\micc_bu_ts.dta", clear 

tsset year
rename lnrgdppc_world_bud lnGDPw
rename gtmp_noaa_aw_dtfe2s  Tshock  //temperature shock Hamiltonian filter with h=2, p=6
rename gtmpanom_noaa_aw 	Tshock2 //raw temperature anomaly
rename gtmp_noaa_aw 		Tlevel   //noaa temperature
rename gtmp_bkly_aw 		Tlevel2  //berkeley temperature
//make new variables
//define Tshocks with hamiltonian filter with h=2 
forvalues i=2/6{
	reg Tshock L(2/`=`i'+1').Tshock
	predict Tshock_h2_p`i', residuals  //Hamiltonian filter 
	label variable Tshock_h2_p`i' "Hamilton filter with h=2, p=`i'"
}
//define Tshocks with hamiltonian filter with h=4 and p=6
reg Tshock L(4/9).Tshock
predict Tshock_h4_p6, residuals  //Hamiltonian filter 
label variable Tshock_h4_p6 "Hamilton filter with h=4, p=6"
//define gdp growth
forvalues i= 1/11{
	local h=`i'-1 //first regression is horizon 0 (period 0 in the IRF)
	qui gen d`i'GDPw= F`h'.lnGDPw-L1.lnGDPw
	qui gen d`i'GDP= F`h'.lnGDP-L1.lnGDP
}
//define differences and lags
gen commod = D.lnpcom 
forvalues i=1/8 {
	gen recessiondates_l`i'=L`i'.recessiondates
}
*set sample
keep if year >= 1860
keep if year <= 2019 
keep *GDP* Tshock*  Tlevel* year lnpcom treasury10y recessiondates* commod 

global N_MonteCarlo 2000

summarize d1GDPw, detail
gen recession_p5 = d1GDPw<r(p5)
gen recession_p25 = d1GDPw<r(p25)
gen horizon = _n-1
gen lintrend = year - 1860 + 1
gen quadtrend = lintrend^2
gen zero = 0
gen pvalue5 = 0.05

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

gen IRF_DL=.
gen IRF_DLlo95=.
gen IRF_DLup95=.
gen AR6 = .
gen iid =.
gen IRF_p_LP_iid_newey4 = .
gen IRF_p_LP_newey4 = .
gen IRF_p_LP_newey10 = .
gen IRF_p_LP_HuberWhite = .
gen IRF_p_DL_newey4 = .
gen IRF_z_LP_iid_newey4 = .
gen IRF_z_LP_newey4 = .
gen IRF_z_LP_newey10 = .
gen IRF_z_LP_HuberWhite = .
gen IRF_z_DL_newey4 = .
gen IRF_N = .

gen distr_lag0  = .
gen distr_lag5  = .
gen distr_lag10 = .
gen IRF_countryp = .
//increase the number of rows in the database
local obs_needed = max(c(N), $N_MonteCarlo)
set obs `obs_needed'

//add p and z values from a preceding run (a Monte Carlo run takes several hours)
/*drop IRF_p* IRF_z* 
merge 1:1 horizon using "irf_p_panel.dta" //to upload older results
drop _merge*/

//////////////////////////////////////////////////////
//regress with a AR6 autocorrelated random series | all covariates of B&K
//Partial Autocorrelation to establish the number of significant lags
pac Tshock, graphregion(color(white))
graph export "Graphs/PAC_Tshock.png", replace

reg Tshock L(1/6).Tshock
scalar b0=_b[_cons]
scalar b1=_b[L1.Tshock]
scalar b2=_b[L2.Tshock]
scalar b3=_b[L3.Tshock]
scalar b4=_b[L4.Tshock]
scalar b5=_b[L5.Tshock]
scalar b6=_b[L6.Tshock]
scalar rmse = e(rmse)
predict Tshock_residual, residuals
swilk Tshock_residual //shapiro wilk test of normality pvalue is 0.67 not rejecting the null of normal distirubtion
pac Tshock_residual 



foreach xxx in "DL_newey4"  "LP_iid_newey4" "LP_newey4" "LP_newey10" "LP_HuberWhite" { 
	replace IRF_N = 0
	forvalues i=1/$N_MonteCarlo{	
		if "`xxx'" == "LP_iid_newey4" {
			qui replace iid=rnormal(0.0033 , 0.1168)
		}
		else {
			qui replace AR6 = b0 + rnormal(0, rmse)                                                            if _n == 1
			qui replace AR6 = b0 + b1*L.AR6 + rnormal(0, rmse)                                                 if _n == 2
			qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + rnormal(0, rmse)                                     if _n == 3
			qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + b3*L3.AR6 + rnormal(0, rmse)                         if _n == 4
			qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + b3*L3.AR6 + b4*L4.AR6 + rnormal(0, rmse)             if _n == 5
			qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + b3*L3.AR6 + b4*L4.AR6 + b5*L5.AR6 + rnormal(0, rmse) if _n == 6
			qui replace AR6 = b0 + b1*L.AR6 + b2*L2.AR6 + b3*L3.AR6 + b4*L4.AR6 + b5*L5.AR6 + b6*L6.AR6 + rnormal(0, rmse) if _n > 6 & _n <= 160
		}
		if "`xxx'" == "DL_newey4" qui newey d1GDPw L(0/10).AR6, lag(4)  //not obvious that this should be shocks instead of level temperature
		
		forvalues h= 1/11{
			if "`xxx'" == "LP_iid_newey4" {
				qui newey d`h'GDPw iid L(1/4).d1GDPw L(0/4).(recessiondates) lintrend , lag(4)
				local mean = _b[iid]
				local se  = _se[iid]
			}
			if "`xxx'" == "LP_HuberWhite"   {
				qui reg d`h'GDPw L(0/4).AR6 L(1/4).d1GDPw L(0/4).(recessiondates) lintrend , robust
				local mean = _b[AR6]
				local se = _se[AR6]
			}
			if "`xxx'" == "LP_newey4"   {
				qui newey d`h'GDPw L(0/4).AR6 L(1/4).d1GDPw L(0/4).(recessiondates) lintrend , lag(4)
				local mean = _b[AR6]
				local se = _se[AR6]
			}
			if "`xxx'" == "LP_newey10"   {
				qui newey d`h'GDPw L(0/4).AR6 L(1/4).d1GDPw L(0/4).(recessiondates) lintrend , lag(10)
				local mean = _b[AR6]
				local se = _se[AR6]
			}
			if "`xxx'" == "DL_newey4" {
				local expr "AR6"
				forvalues l = 1/`=(`h'-1)' {
					local expr "`expr' + L`l'.AR6"
				}
				qui lincom `expr'
				local mean = r(estimate)
				local se = r(se)
			}
			replace IRF_mean_`i' = `mean' if _n==`h'
			replace IRF_N = IRF_N + 1 if abs(`mean') > 1.96 * `se' & _n==`h'
			if `h'==1  replace distr_lag0  = `mean'  in `i'
			if `h'==6  replace distr_lag5  = `mean'  in `i'
			if `h'==11 replace distr_lag10 = `mean'  in `i'
		}
	}
	//Plot pvalue
	replace IRF_p_`xxx' = IRF_N/$N_MonteCarlo
	replace IRF_z_`xxx' = invnormal(1-IRF_p_`xxx'/2)
	line IRF_p_`xxx' horizon if _n<=11 , ytitle("P-value") xtitle("Years")  legend(off) graphregion(color(white)) 
	graph export "Graphs/Random_ts_`xxx'_pvalue.png", replace
	//Plot kernel density at horizons 1, 5, 10 
	twoway ///
		(kdensity distr_lag0,  lcolor(blue)  lwidth(medium)) ///
		(kdensity distr_lag5,  lcolor(red)   lwidth(medium)) ///
		(kdensity distr_lag10, lcolor(green) lwidth(medium)) ///
		, legend(order(1 "Horizon 0" 2 "Horizon 5" 3 "Horizon 10")) ///
		xtitle("IRF coefficient") xlabel(-30(10)30) ytitle("Density") graphregion(color(white)) ///
		scheme(s2color) 
	graph export "Graphs/Random_ts_`xxx'_distributions.png", replace
	//Plot 20 random IRF's
	local varlist 
	forvalues i = 1/20 {
		local varlist `varlist' IRF_mean_`i'
	}
	line `varlist' horizon if _n<=11 , ytitle("GDP loss (%)") xtitle("Years") legend(off) graphregion(color(white)) 
	graph export "Graphs/Random_ts_`xxx'_mean.png", replace
}
line IRF_p_LP_newey4 IRF_p_LP_newey10 IRF_p_LP_HuberWhite pvalue5 horizon if _n<=11 , ylabel(0.04(0.01)0.1) ytitle("P-value") xtitle("Years")  legend(order(1 "Newey-West 4 lags" 2 "Newey-West 10 lags" 3 "Huber-White"  4 "Unbiased")) graphregion(color(white)) 
graph export "Graphs/Random_ts_LP_pvalue.png", replace

preserve
keep in 1/10
keep IRF_p* IRF_z* horizon  
save "irf_p_ts.dta", replace
restore

//////////////////////////////////////////////////////////
//Local Projection with different covariates
forvalues i= 1/8{
	forvalues h= 1/11{   
		if `i'==1 qui newey d`h'GDP L(0/4).Tshock L(1/4).d1GDP ,  lag(4) //only temp and gdp lags 
		if `i'==2 qui reg d`h'GDP L(0/4).Tshock L(1/4).d1GDP if (year<1914 | year>1919 ) & (year<1940 | year>1945),  robust //only temp and gdp lags without world wars 
		if `i'==3 qui newey d`h'GDP L(0/4).Tshock L(1/4).(recessiondates) L(1/4).(d1GDP ) lintrend quadtrend,  lag(4) //bk plus quadratic trend
		if `i'==4 qui newey d`h'GDP L(0/4).Tshock L(0/4).(recessiondates) L(1/4).(d1GDP) ,  lag(4) //bk no trend
		if `i'==5 qui newey d`h'GDP L(0/2).Tshock L(0/2).(recessiondates) L(1/2).(d1GDP ) lintrend,  lag(4) //bk 2 lags
		if `i'==6 qui newey d`h'GDP L(0/4).Tshock 						  L(1/4).(d1GDPw ) lintrend,  lag(4) //bk no recessionsdates
		if `i'==7 qui reg d`h'GDP L(0/4).Tshock L(0/4).(recessiondates) L(1/4).(d1GDPw ) lintrend   if (year<1914 | year>1919 ) & (year<1940 | year>1945),  robust //bk main result without world wars
		if `i'==8 qui newey d`h'GDP L(0/4).Tshock L(0/4).(recessiondates) L(1/4).(d1GDPw ) lintrend,  lag(4) //bk main result
		replace IRF_BK_`i' = _b[Tshock] if _n==`h' 
		replace IRF_BKup95_`i' =_b[Tshock] + 1.96 * _se[Tshock] if _n==`h'
		replace IRF_BKlo95_`i' =_b[Tshock] - 1.96 * _se[Tshock] if _n==`h'		
		replace IRF_BKup95_robust_`i' =_b[Tshock] + 1.96 * _se[Tshock]  * 1.96/ IRF_z_LP_newey4 if _n==`h'
		replace IRF_BKlo95_robust_`i' =_b[Tshock] - 1.96 * _se[Tshock]  * 1.96/ IRF_z_LP_newey4 if _n==`h'	
	}
	twoway (rarea IRF_BKup95_robust_`i' IRF_BKlo95_robust_`i' horizon if _n<=11, lwidth(none) fcolor(blue%20))(rarea IRF_BKup95_`i' IRF_BKlo95_`i' horizon if _n<=11, lwidth(none) fcolor(blue%40))(line IRF_BK_`i' zero horizon if _n<=11 , ylabel(-30(10)10) lcolor(blue black)),  legend(off) graphregion(color(white)) ytitle("GDP loss (%)") xtitle("Years") 
	graph export "Graphs/bk_ts_`i'.png", replace
}
////////////////////////////////////////////////////////////
//test different lag structure in Hamiltonian filter
rename Tshock_h4_p6 Tshock_h2_p7  //change the name to make the loop work
forvalues i= 2/7{
	local j =`i'-6
	forvalues h= 1/11{   
		qui newey d`h'GDP L(0/4).Tshock_h2_p`i' L(1/4).(d1GDPw ) lintrend,  lag(4) //bk no recessionsdates
		replace IRF_BK_`i' = _b[Tshock_h2_p`i'] if _n==`h' 
		replace IRF_BKup95_`i' =_b[Tshock_h2_p`i'] + 1.96 * _se[Tshock_h2_p`i'] if _n==`h'
		replace IRF_BKlo95_`i' =_b[Tshock_h2_p`i'] - 1.96 * _se[Tshock_h2_p`i'] if _n==`h'		
		replace IRF_BKup95_robust_`i' =_b[Tshock_h2_p`i'] + 1.96 * _se[Tshock_h2_p`i']  * 1.96/ IRF_z_LP_newey4 if _n==`h'
		replace IRF_BKlo95_robust_`i' =_b[Tshock_h2_p`i'] - 1.96 * _se[Tshock_h2_p`i']  * 1.96/ IRF_z_LP_newey4 if _n==`h'	
	}
	twoway (rarea IRF_BKup95_robust_`i' IRF_BKlo95_robust_`i' horizon if _n<=11, lwidth(none) fcolor(blue%20))(rarea IRF_BKup95_`i' IRF_BKlo95_`i' horizon if _n<=11, lwidth(none) fcolor(blue%40))(line IRF_BK_`i' zero horizon if _n<=11 , lcolor(blue black)), ylabel(-30(10)10) legend(off) graphregion(color(white)) ytitle("GDP loss (%)") xtitle("Years")
	graph export "Graphs/bk_ts_Tshock_`i'.png", replace
}
rename Tshock_h2_p7 Tshock_h4_p6 

/////////////////////////////////////////////////////////
//Distributed lag model
foreach yyy in "onlyGDP" "covariates" {
	foreach xxx in "level" "shock" {
		if "`yyy'" == "onlyGDP"    qui newey d1GDPw L(0/10).T`xxx' L(1/4).(d1GDPw), lag(4)
		if "`yyy'" == "covariates" qui newey d1GDPw L(0/10).T`xxx' L(0/4).(recessiondates) L(1/4).(d1GDPw) lintrend, lag(4)
		//make an expression that is the sum of the h betas of the regression
		forvalues h=1/11 {  
			local expr "T`xxx'"
			forvalues l = 1/`=(`h'-1)' {
				local expr "`expr' + L`l'.T`xxx'"
			}
			qui lincom `expr' 
			replace IRF_DL = r(estimate) if _n==`h'
			replace IRF_DLup95 =r(estimate) + 1.96 * r(se) if _n==`h'
			replace IRF_DLlo95 =r(estimate) - 1.96 * r(se) if _n==`h'	
		}
		if "`yyy'" == "onlyGDP" local IRF_BK IRF_BK_1
		if "`yyy'" == "covariates" local IRF_BK IRF_BK_8
		twoway (rarea IRF_DLup95 IRF_DLlo95 horizon if _n<=11, lwidth(none) fcolor(blue%20))(line IRF_DL `IRF_BK' horizon if _n<=11 , ylabel(-20(10)10) lcolor(blue)), legend(label(1 "Distributed lags 95%CI") label(2 "Distributed lags T `xxx'") label(3 "Projection T shock"))  graphregion(color(white)) ytitle("GDP loss (%)") xtitle("Years")
		graph export "Graphs/DL_T`xxx'_`yyy'.png", replace
	}
}
//VAR
var Tshock d1GDPw, lags(1/4)
irf create model1, set(irf1) step(10)
irf graph oirf, impulse(Tshock) response(d1GDPw)
graph export "Graphs/VAR_Tshock_nocovariates.png", replace

var Tlevel d1GDPw, lags(1/4)
irf create model2, set(irf2) step(10)
irf graph oirf, impulse(Tlevel) response(d1GDPw)
graph export "Graphs/VAR_Tlevel_nocovariates.png", replace

var Tlevel2 d1GDPw recessiondates lnpcom treasury10y if year>1960, lags(1/4)
irf create model3, set(irf3) step(10)
irf graph oirf, impulse(Tlevel) response(d1GDPw)
graph export "Graphs/VAR_Tlevel_covariates.png", replace


var Tshock d1GDPw recessiondates lnpcom treasury10y , lags(1/4)
irf create model4, set(irf4) step(10)
irf graph oirf, impulse(Tshock) response(d1GDPw)
graph export "Graphs/VAR_Tshock_covariates.png", replace




forvalues i=1/2{
	if `i' ==1 var Tlevel d1GDPw, lags(1/8) 
	if `i' ==2 var Tlevel d1GDPw commod treasury10y if year>1860, lags(1/8) exog(lintrend recessiondates*)
	irf create var1, set(irf_raw, replace) step(10)  //irf create does the cholesky decomposition of e(Sigma)
	//rescale the IRF to have a shock of 1°C rather than one standard deviation. 
	preserve
		use irf_raw.irf, clear
		sum  oirf if step == 0 & response=="Tlevel" & impulse=="Tlevel"
		scalar impact0=r(mean)
		scalar k=1/impact0
		display "rescaling factor = " k
		ds irfname step response impulse fevd stdfevd sfevd stdsfevd, not //store all variables except step in r(varlist)
		foreach v of varlist `r(varlist)' {
			replace `v' = `v' * k
		}
		keep if response=="d1GDPw" & impulse=="Tlevel"
		gen IRF_VAR_up95 = coirf + 1.96 * stdcoirf
		gen IRF_VAR_lo95 = coirf - 1.96 * stdcoirf
		twoway (rarea IRF_VAR_up95 IRF_VAR_lo95 step, lwidth(none) fcolor(blue%20)) /// 
			(line coirf step , ylabel(-20(10)10) lcolor(blue)), ///
			legend(label(1 "VAR") )  graphregion(color(white)) ytitle("GDP loss (%)") xtitle("Years")
		graph export "Graphs/VAR_Tlevel_`i'.png", replace
		save irf_rescaled`i', replace
	restore
}




irf graph coirf, impulse(Tlevel) response(d1GDPw) //cumulative orthogonalized impulse-response function.
graph export "Graphs/VAR_Tlevel_covariates.png", replace
