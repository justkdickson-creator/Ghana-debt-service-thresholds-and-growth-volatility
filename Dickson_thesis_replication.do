/*==============================================================================
  Debt Service Thresholds and Growth Volatility in Ghana, 2001-2022
  Justice Kwesi Dickson - MPhil Economics, University of Ghana

  Primary specification: 2-year rolling-window volatility (vol2).
  Window-decay analysis: 3-, 4-, and 5-year windows (threshold estimate,
  regime coefficient, and bootstrap sup-F p-value empirically estimated).  

  Bracketed tags map each block to
  the corresponding thesis table or figure.
==============================================================================*/

/*------------------------------------------------------------------------------
  CONTENTS

  0   Setup

  PART I - PRIMARY SPECIFICATION: 2-YEAR WINDOW (vol2)
   1  Rolling-window volatility measures
   2  Descriptive statistics                                   [Table 4.1]
   3  Correlation matrix                                       [Table 4.2]
   4  Linear benchmark model and VIF                           [Tables 4.3, 4.4]
   5  Threshold grid search (15% trim)
   6  Main threshold regression and VIF                        [Tables 4.5, 4.6]
   7  Chow F-test and likelihood-ratio test                    [Table 4.7]
   8  Observed sup-F statistic                                 [Table 4.7]
   9  Wild bootstrap sup-F test                                [Table 4.7, Appendix]
  10  Bootstrap 95% CI for the threshold                       [Section 4.7, Figure 4.2]
  11  Residual diagnostics                                     [Table 4.8]
  12  Regime comparison                                        [Tables 4.9, 4.10]
  13  Coefficient-stability checks                             [Table 4.12]
  14  Leave-one-out sensitivity of the threshold               [Table 4.13, Figure 4.3]
  15  Policy benchmark comparison                              [Table 4.14, Figure 4.4]
  16  Volatility and debt service plot                         [Figure 4.1]
  17  Cook's distance plots                                    [Appendix]
  18  Summary of the primary specification

  PART II - WINDOW-DECAY ANALYSIS: 3-, 4- AND 5-YEAR WINDOWS   [Table 4.11]

  PART III - ADDITIONAL RUNS (2-YEAR WINDOW)
  19  Lagged threshold variable: DSE lagged one year           [Appendix H]
  20  Additional controls, one at a time                       [Appendix IA, IB, IC]
        IA commodity terms-of-trade index
        IB CPI inflation
        IC government consumption/GDP
  21  Summary of the additional runs
------------------------------------------------------------------------------*/

*------------------------------------------------------------------------------
* 0. SETUP
*------------------------------------------------------------------------------
* Be sure to load the data (.dta or csv) before running.
set more off
tsset Year                         // time variable set (needed by Breusch-Godfrey)


*==============================================================================
* PART I  -  PRIMARY SPECIFICATION: 2-YEAR ROLLING WINDOW (vol2)
*==============================================================================

*------------------------------------------------------------------------------
* 1. Rolling-window volatility measures (rolling SD of gdp_growth).
*    Data sorted by Year so the positional windows align.
*------------------------------------------------------------------------------
sort Year
capture drop vol2 vol3 vol4 vol5

* 2-year rolling SD (primary dependent variable): 2002-2022, 21 obs
gen vol2 = .
label variable vol2 "2-yr Rolling SD of GDP Growth (PRIMARY)"
forvalues t = 2/22 {
    quietly summarize gdp_growth in `=`t'-1'/`t'
    quietly replace vol2 = r(sd) if _n == `t'
}

* 3-year rolling SD: 2003-2022, 20 obs
gen vol3 = .
label variable vol3 "3-yr Rolling SD of GDP Growth"
forvalues t = 3/22 {
    quietly summarize gdp_growth in `=`t'-2'/`t'
    quietly replace vol3 = r(sd) if _n == `t'
}

* 4-year rolling SD: 2004-2022, 19 obs
gen vol4 = .
label variable vol4 "4-yr Rolling SD of GDP Growth"
forvalues t = 4/22 {
    quietly summarize gdp_growth in `=`t'-3'/`t'
    quietly replace vol4 = r(sd) if _n == `t'
}

* 5-year rolling SD: 2005-2022, 18 obs
gen vol5 = .
label variable vol5 "5-yr Rolling SD of GDP Growth"
forvalues t = 5/22 {
    quietly summarize gdp_growth in `=`t'-4'/`t'
    quietly replace vol5 = r(sd) if _n == `t'
}

*------------------------------------------------------------------------------
* 2. Descriptive statistics                                        [Table 4.1]
*------------------------------------------------------------------------------
display _newline "=== Descriptive Statistics (2-yr working sample, 2002-2022) ==="
summarize gdp_growth debt_service_exports reserves_months_imports current_account vol2 if vol2 != .
count if vol2 != .
display "Working sample size: " r(N)

*------------------------------------------------------------------------------
* 3. Correlation matrix                                            [Table 4.2]
*------------------------------------------------------------------------------
display _newline "=== Correlation Matrix ==="
pwcorr vol2 debt_service_exports reserves_months_imports current_account, sig star(0.05)

*------------------------------------------------------------------------------
* 4. Linear benchmark model                                        [Table 4.3]
*------------------------------------------------------------------------------
regress vol2 debt_service_exports reserves_months_imports current_account if vol2 != .
estimates store linear_vol2p
scalar rss_linear_2p = e(rss)
scalar n_vol2p       = e(N)
scalar df_linear_2p  = e(df_r)
scalar r2_linear_2p  = e(r2)
display _newline "Linear model R2 (2-yr, primary): " r2_linear_2p

* Multicollinearity for the LINEAR model                          [Table 4.4]
display _newline "=== VIF: Linear Model ==="
estat vif

*---------------------------------------------------------------------------------------
* 5. Threshold grid search - 15% trim, exact ranked-value approach.
*    Grid computed ONCE from the full 22-obs DSE distribution and held fixed
*    for the observed sup-F, the sup-F bootstrap, and the CI bootstrap for consistency
*---------------------------------------------------------------------------------------
sort debt_service_exports
quietly summarize debt_service_exports
local n_full = r(N)
local trim_n = floor(0.15 * `n_full')
local rank_lo = `trim_n' + 1
local rank_hi = `n_full' - `trim_n'
local p_low  = debt_service_exports[`rank_lo']
local p_high = debt_service_exports[`rank_hi']
display _newline "Fixed grid search range (15% trim): [" %5.3f `p_low' ", " %5.3f `p_high' "]"

local min_ssr_2p   = .
local gamma_opt_2p = .
forvalues i = 1/`n_full' {
    local cand = debt_service_exports[`i']
    if `cand' >= `p_low' & `cand' <= `p_high' & vol2[`i'] != . {
        capture drop regime_2p
        gen regime_2p = (debt_service_exports <= `cand')
        quietly regress vol2 debt_service_exports i.regime_2p reserves_months_imports current_account if vol2 != .
        local ssr = e(rss)
        if `min_ssr_2p' == . | `ssr' < `min_ssr_2p' {
            local min_ssr_2p   = `ssr'
            local gamma_opt_2p = `cand'
        }
        capture drop regime_2p
    }
}
scalar gamma_vol2p = `gamma_opt_2p'
local gamma_2p = `gamma_opt_2p'
display _newline "Optimal threshold γ* (2-yr, primary): " %6.4f `gamma_opt_2p' "%"

capture drop high_dse_2p
gen high_dse_2p = (debt_service_exports > `gamma_opt_2p')
label variable high_dse_2p "1 = DSE above threshold γ* (2-yr primary)"

*------------------------------------------------------------------------------
* 6. Main threshold regression                                     [Table 4.5]
*------------------------------------------------------------------------------
regress vol2 debt_service_exports i.high_dse_2p reserves_months_imports current_account if vol2 != .
estimates store threshold_vol2p
scalar rss_threshold_2p = e(rss)
scalar df_threshold_2p  = e(df_r)
scalar r2_threshold_2p  = e(r2)
scalar n_threshold_2p   = e(N)
scalar delta_2p         = _b[1.high_dse_2p]
display _newline "Threshold model R2 (2-yr, primary): " r2_threshold_2p

* Multicollinearity for the THRESHOLD model                       [Table 4.6]
display _newline "=== VIF: Threshold Model ==="
estat vif

*------------------------------------------------------------------------------
* 7. Chow F-test and Likelihood-Ratio test                  [Table 4.7 (part)]
*------------------------------------------------------------------------------
scalar q_2p = 1
scalar F_chow_2p = ((rss_linear_2p - rss_threshold_2p)/q_2p) / (rss_threshold_2p/df_threshold_2p)
scalar p_chow_2p = Ftail(q_2p, df_threshold_2p, F_chow_2p)
display _newline "Chow F-test: F(1," df_threshold_2p ") = " %8.4f F_chow_2p "  p = " %6.4f p_chow_2p

quietly regress vol2 debt_service_exports reserves_months_imports current_account if vol2 != .
scalar ll_lin_2p = e(ll)
quietly regress vol2 debt_service_exports i.high_dse_2p reserves_months_imports current_account if vol2 != .
scalar ll_thr_2p = e(ll)
scalar LR_2p   = 2*(ll_thr_2p - ll_lin_2p)
scalar p_LR_2p = chi2tail(q_2p, LR_2p)
display "LR test: LR = " %8.4f LR_2p "  p = " %6.4f p_LR_2p

*------------------------------------------------------------------------------
* 8. Observed sup-F statistic (same fixed grid)             [Table 4.7 (part)]
*------------------------------------------------------------------------------
local min_rss_obs_2p = .
forvalues i = 1/`n_full' {
    local cand = debt_service_exports[`i']
    if `cand' >= `p_low' & `cand' <= `p_high' & vol2[`i'] != . {
        capture drop reg_obs_2p
        gen reg_obs_2p = (debt_service_exports <= `cand')
        quietly regress vol2 debt_service_exports i.reg_obs_2p reserves_months_imports current_account if vol2 != .
        local rss_obs = e(rss)
        if `min_rss_obs_2p' == . | `rss_obs' < `min_rss_obs_2p' {
            local min_rss_obs_2p = `rss_obs'
        }
        capture drop reg_obs_2p
    }
}
scalar supF_obs_2p = ((rss_linear_2p - `min_rss_obs_2p')/q_2p) / (`min_rss_obs_2p'/(n_vol2p - 2*q_2p - 2))
display _newline "Observed sup-F: " supF_obs_2p

*------------------------------------------------------------------------------
* 9. Fixed-regressor wild bootstrap (Rademacher) - sup-F test, 1,000 reps
*    Bootstrap p-value              [Table 4.7]   |  sup-F histogram [Appendix]
*------------------------------------------------------------------------------
set seed 42
local B = 1000
capture postclose bootsupF2p
capture erase "boot_supF_vol2primary_dist.dta"
tempname bootsupF2p
postfile `bootsupF2p' supF_b using "boot_supF_vol2primary_dist.dta", replace

quietly regress vol2 debt_service_exports reserves_months_imports current_account if vol2 != .
capture drop yhat_lin_2p resid_lin_2p
predict yhat_lin_2p if vol2 != ., xb
predict resid_lin_2p if vol2 != ., residuals

quietly {
    forvalues b = 1/`B' {
        capture drop bw_2p
        gen bw_2p = (runiform() > 0.5)*2 - 1
        capture drop by_2p
        gen by_2p = yhat_lin_2p + bw_2p * resid_lin_2p

        regress by_2p debt_service_exports reserves_months_imports current_account if vol2 != .
        local rss_lin_b = e(rss)

        local min_rss_b = .
        forvalues i = 1/`n_full' {
            local cand = debt_service_exports[`i']
            if `cand' >= `p_low' & `cand' <= `p_high' & vol2[`i'] != . {
                capture drop reg_b_2p
                gen reg_b_2p = (debt_service_exports <= `cand')
                regress by_2p debt_service_exports i.reg_b_2p reserves_months_imports current_account if vol2 != .
                local rss_b = e(rss)
                if `min_rss_b' == . | `rss_b' < `min_rss_b' {
                    local min_rss_b = `rss_b'
                }
                capture drop reg_b_2p
            }
        }
        local supF_b = ((`rss_lin_b' - `min_rss_b')/q_2p) / (`min_rss_b'/(n_vol2p - 2*q_2p - 2))
        post `bootsupF2p' (`supF_b')
        capture drop bw_2p by_2p
        if mod(`b', 200)==0 noisily display "sup-F Bootstrap `b' of `B'"
    }
}
postclose `bootsupF2p'

preserve
use "boot_supF_vol2primary_dist.dta", clear
quietly count if supF_b >= supF_obs_2p
local boot_p_2p = r(N)/_N
display _newline "=== Wild Bootstrap (Rademacher) sup-F - 2-yr PRIMARY ==="
display "Observed sup-F: " supF_obs_2p
display "Bootstrap p-value: " %6.4f `boot_p_2p'
histogram supF_b, bin(30) normal xline(`=supF_obs_2p', lcolor(red) lpattern(dash)) ///
    title("Bootstrap Distribution of sup-F Statistic (2-yr Primary)") ///
    xtitle("Bootstrap sup-F") ytitle("Density")
graph export "supF_wildboot_dist_vol2primary.png", replace
restore
scalar boot_p_2p = `boot_p_2p'

*------------------------------------------------------------------------------
* 10. Bootstrap 95% CI for γ* - 1,000 reps, 2.5th/97.5th pctile  [Section 4.7]
*     Threshold bootstrap histogram                              [Figure 4.2]
*------------------------------------------------------------------------------
set seed 99
local B2 = 1000
capture postclose gdist2p
capture erase "gamma_vol2primary_dist.dta"
tempname gdist2p
postfile `gdist2p' gamma_b using "gamma_vol2primary_dist.dta", replace

quietly {
    forvalues b = 1/`B2' {
        capture drop bw2_2p
        gen bw2_2p = (runiform() > 0.5)*2 - 1
        capture drop by2_2p
        gen by2_2p = yhat_lin_2p + bw2_2p * resid_lin_2p

        local min_rss2 = .
        local ghat2    = .
        forvalues i = 1/`n_full' {
            local cand = debt_service_exports[`i']
            if `cand' >= `p_low' & `cand' <= `p_high' & vol2[`i'] != . {
                capture drop reg_b2_2p
                gen reg_b2_2p = (debt_service_exports <= `cand')
                regress by2_2p debt_service_exports i.reg_b2_2p reserves_months_imports current_account if vol2 != .
                local rss2 = e(rss)
                if `min_rss2' == . | `rss2' < `min_rss2' {
                    local min_rss2 = `rss2'
                    local ghat2    = `cand'
                }
                capture drop reg_b2_2p
            }
        }
        post `gdist2p' (`ghat2')
        capture drop bw2_2p by2_2p
        if mod(`b', 200)==0 noisily display "CI Bootstrap `b' of `B2'"
    }
}
postclose `gdist2p'

preserve
use "gamma_vol2primary_dist.dta", clear
_pctile gamma_b, p(2.5 97.5)
local ci_lo_2p = r(r1)
local ci_hi_2p = r(r2)
display _newline "=== Bootstrap 95% CI for γ* (2-yr PRIMARY) ==="
display "  95% CI: [" %5.3f `ci_lo_2p' ", " %5.3f `ci_hi_2p' "]"
histogram gamma_b, bin(20) normal xline(`gamma_2p', lcolor(red) lpattern(dash)) ///
    title("Bootstrap Distribution of Threshold Estimate (2-yr Primary)") ///
    xtitle("Estimated γ* (Debt Service/Exports, %)") ytitle("Density")
graph export "gamma_vol2primary_bootstrap_dist.png", replace
restore
scalar ci_lo_2p = `ci_lo_2p'
scalar ci_hi_2p = `ci_hi_2p'

*------------------------------------------------------------------------------
* 11. Diagnostic tests on the threshold-model residuals            [Table 4.8]
*------------------------------------------------------------------------------
sort Year                          // restore time order for the serial-correlation test
quietly regress vol2 debt_service_exports i.high_dse_2p reserves_months_imports current_account if vol2 != .
capture drop resid_2p
predict resid_2p, residuals

display _newline "=== Serial Correlation (Breusch-Godfrey) ==="
estat bgodfrey, lags(1 2) small
display _newline "=== Heteroskedasticity (Breusch-Pagan; White) ==="
estat hettest
estat imtest, white
display _newline "=== Normality (Shapiro-Wilk; Skewness-Kurtosis) ==="
swilk resid_2p
sktest resid_2p

capture drop cook_2p
predict cook_2p, cooksd
display _newline "=== Influential Observations (Cook's D > 4/n) ==="
list Year gdp_growth debt_service_exports vol2 cook_2p if cook_2p > 4/n_vol2p & cook_2p != ., noobs

*------------------------------------------------------------------------------
* 12. Regime comparison                                    [Tables 4.9 & 4.10]
*------------------------------------------------------------------------------
display _newline "=== Regime Membership (full 22-yr DSE series) ==="
tabulate high_dse_2p
display _newline "=== Regime Summary Statistics (volatility high-regime n=4) ==="
by high_dse_2p, sort: summarize vol2 gdp_growth debt_service_exports

*------------------------------------------------------------------------------
* 13. Coefficient-stability / inference-robustness checks         [Table 4.12]
*------------------------------------------------------------------------------
* HC3 heteroskedasticity-consistent SEs
regress vol2 debt_service_exports i.high_dse_2p reserves_months_imports current_account if vol2 != ., vce(hc3)
estimates store rob_hc3_2p

* Excluding 2011 (oil-boom outlier)
regress vol2 debt_service_exports i.high_dse_2p reserves_months_imports current_account if vol2 != . & Year != 2011
estimates store rob_no2011_2p

* Binary oil-era indicator (2011 onward)
capture drop oil_era
gen oil_era = (Year >= 2011)
label variable oil_era "Oil production era (2011 onward)"
regress vol2 debt_service_exports i.high_dse_2p i.oil_era reserves_months_imports current_account if vol2 != .
estimates store rob_oil_2p

* Side-by-side comparison
display _newline "=== Coefficient-Stability Comparison ==="
estimates table threshold_vol2p rob_hc3_2p rob_no2011_2p rob_oil_2p, ///
    b(%9.3f) se(%9.3f) stats(N r2) keep(debt_service_exports 1.high_dse_2p)

*------------------------------------------------------------------------------
* 14. Leave-one-out sensitivity of γ*             [Table 4.13 | Figure 4.3]
*------------------------------------------------------------------------------
display _newline "=== Leave-One-Out Threshold Stability ==="
capture drop loo_g_2p loo_yr_2p
gen loo_g_2p  = .
gen loo_yr_2p = .
quietly summarize Year if vol2 != .
local ymin = r(min)
local ymax = r(max)
local row2p = 1
forvalues yr = `ymin'/`ymax' {
    preserve
    drop if Year == `yr'
    quietly summarize debt_service_exports
    local n_loo = r(N)
    local trim_n_loo = floor(0.15 * `n_loo')
    sort debt_service_exports
    local p_low_loo  = debt_service_exports[`=`trim_n_loo'+1']
    local p_high_loo = debt_service_exports[`=`n_loo'-`trim_n_loo'']
    local min_loo = .
    local gloo = .
    forvalues i = 1/`n_loo' {
        local cand = debt_service_exports[`i']
        if `cand' >= `p_low_loo' & `cand' <= `p_high_loo' & vol2[`i'] != . {
            capture drop rl_2p
            gen rl_2p = (debt_service_exports <= `cand')
            quietly regress vol2 debt_service_exports i.rl_2p reserves_months_imports current_account if vol2 != .
            local rloo = e(rss)
            if `min_loo' == . | `rloo' < `min_loo' {
                local min_loo = `rloo'
                local gloo = `cand'
            }
            drop rl_2p
        }
    }
    restore
    quietly replace loo_g_2p  = `gloo' in `row2p'
    quietly replace loo_yr_2p = `yr'   in `row2p'
    local row2p = `row2p' + 1
}
quietly summarize loo_g_2p if loo_g_2p != .
display "LOO mean: "   r(mean)
display "LOO median: " r(p50)
display "LOO range: [" r(min) ", " r(max) "]"
display "LOO SD: "     r(sd)

local gamma_disp_2p = string(`gamma_2p', "%5.3f")
twoway ///
    (scatter loo_g_2p loo_yr_2p, mcolor(navy)) ///
    (line loo_g_2p loo_yr_2p, lcolor(blue%50)) ///
    (scatteri `gamma_2p' 2001 `gamma_2p' 2022, recast(line) lcolor(red) lpattern(dash)), ///
    title("Leave-One-Out Threshold Stability (2-yr Primary)") ///
    ytitle("Estimated γ* (%)") xtitle("Omitted Year") ///
    legend(order(1 "LOO estimate" 3 "Full-sample γ* (`gamma_disp_2p'%)"))
graph export "loo_vol2primary_threshold.png", replace

*------------------------------------------------------------------------------
* 15. Policy benchmark comparison (H3)             [Table 4.14 | Figure 4.4]
*------------------------------------------------------------------------------
sort Year                          // restore time order for the line plots below
display _newline "=== Policy Benchmark Comparison (H3) ==="
display "IMF LIC-DSF thresholds:  Weak 10%  |  Medium 15% (Ghana)  |  Strong 21%"
display "Estimated threshold (γ*): " %5.3f `gamma_2p' "%"
display "Bootstrap 95% CI: [" %5.3f `ci_lo_2p' ", " %5.3f `ci_hi_2p' "]"
if `ci_hi_2p' < 15.0 {
    display ">> H3 SUPPORTED: entire 95% CI lies below the 15% IMF medium benchmark"
}
else if `ci_lo_2p' > 15.0 {
    display ">> H3 REJECTED (opposite direction): γ* significantly ABOVE 15%"
}
else {
    display ">> H3 NOT SUPPORTED: 15% lies within the 95% CI"
}
local gamma_disp2_2p = string(`gamma_2p', "%5.3f")
local gamma_lbl_2p = "Estimated γ* (" + "`gamma_disp2_2p'" + "%)"
twoway ///
    (line debt_service_exports Year, lcolor(navy) lwidth(medthick)) ///
    (scatteri `gamma_2p' 2001 `gamma_2p' 2022, recast(line) lcolor(red) lpattern(dash)) ///
    (scatteri 15 2001 15 2022, recast(line) lcolor(green) lpattern(longdash)) ///
    (scatteri 10 2001 10 2022, recast(line) lcolor(orange) lpattern(longdash)) ///
    (scatteri 21 2001 21 2022, recast(line) lcolor(purple) lpattern(longdash)), ///
    title("Ghana DSE vs IMF Debt Sustainability Benchmarks (2-yr Primary)") ///
    ytitle("DSE (%)") xtitle("Year") ///
    legend(order(1 "Ghana DSE" 2 "`gamma_lbl_2p'" 3 "IMF Medium (15%)" 4 "IMF Weak (10%)" 5 "IMF Strong (21%)"))
graph export "benchmarks_vol2primary_FINAL.png", replace

*------------------------------------------------------------------------------
* 16. Dual-axis plot: 2-yr volatility vs debt service            [Figure 4.1]
*------------------------------------------------------------------------------
twoway ///
    (line vol2 Year if Year >= 2002 & vol2 != ., lwidth(medthick)) ///
    (line debt_service_exports Year if Year >= 2002, lwidth(medthick) lpattern(dash) yaxis(2)), ///
    title("Growth Volatility (2-yr) vs Debt Service Burden (2002-2022)") ///
    ytitle("2-yr Rolling SD of GDP Growth", axis(1)) ///
    ytitle("Debt Service/Exports (%)", axis(2)) ///
    xtitle("Year") ///
    ylabel(, grid axis(1)) ///
    legend(order(1 "Volatility (2-yr SD)" 2 "Debt Service/Exports") position(6) rows(1))
graph export "vol2primary_vs_dse_2002_2022.png", replace

*------------------------------------------------------------------------------
* 17. Cook's distance plots                                       [Appendix]
*------------------------------------------------------------------------------
quietly regress vol2 debt_service_exports i.high_dse_2p reserves_months_imports current_account if vol2 != .
capture drop cook_2p
predict cook_2p, cooksd
scalar cook_cutoff_2p = 4/n_vol2p
display _newline "Cook's D cutoff (4/n): " cook_cutoff_2p

capture drop cook_label
gen cook_label = string(Year) if cook_2p > cook_cutoff_2p & cook_2p != .
twoway ///
    (spike cook_2p Year if vol2 != ., lcolor(navy) lwidth(medthick)) ///
    (scatter cook_2p Year if vol2 != ., mcolor(navy) msymbol(circle) ///
        mlabel(cook_label) mlabposition(12) mlabcolor(red)) ///
    (function y = `=cook_cutoff_2p', range(2001 2022) lcolor(red) lpattern(dash)), ///
    title("Cook's Distance by Year (2-yr Window)") ///
    ytitle("Cook's D") xtitle("Year") ///
    legend(order(2 "Cook's D" 3 "4/n cutoff")) ///
    ylabel(, grid)
graph export "cooksD_vol2primary_labelled.png", replace

*------------------------------------------------------------------------------
* 18. Summary - primary specification
*------------------------------------------------------------------------------
display _newline "========================================"
display "SUMMARY: 2-YR WINDOW (PRIMARY SPECIFICATION)"
display "========================================"
display "N (working sample): "               n_vol2p
display "Estimated γ*: "         %5.3f `gamma_2p' "%"
display "Grid range (15% trim): [" %5.3f `p_low' ", " %5.3f `p_high' "]"
display "Bootstrap 95% CI: ["    %5.3f `ci_lo_2p' ", " %5.3f `ci_hi_2p' "]"
display "Linear model R2: "                  r2_linear_2p
display "Threshold model R2: "               r2_threshold_2p
display "Chow F-test p: "        %6.4f p_chow_2p
display "LR test p: "            %6.4f p_LR_2p
display "Wild-bootstrap sup-F p: " %6.4f `boot_p_2p'
display "========================================"


*==============================================================================
* PART II  -  WINDOW-DECAY ANALYSIS: 3-, 4-, 5-YEAR WINDOWS
* Each alternate window reports the estimated threshold, the regime
* coefficient, and the bootstrap sup-F p-value.
* vol3/vol4/vol5 were constructed in Part I, section 1.           [Table 4.11]
*==============================================================================

* Shared grid - identical for every window (depends only on DSE)
sort debt_service_exports
quietly summarize debt_service_exports
local n_full = r(N)
local trim_n = floor(0.15 * `n_full')
local p_low  = debt_service_exports[`=`trim_n'+1']
local p_high = debt_service_exports[`=`n_full'-`trim_n'']
display _newline "Fixed grid search range (15% trim): [" %5.3f `p_low' ", " %5.3f `p_high' "]"


* ============================ VOL3 (3-YEAR WINDOW) ============================
* 1. Threshold estimate - grid search
quietly regress vol3 debt_service_exports reserves_months_imports current_account if vol3 != .
scalar rss_linear_3 = e(rss)
scalar n_vol3       = e(N)
local min_ssr3   = .
local gamma_opt3 = .
forvalues i = 1/`n_full' {
    local cand = debt_service_exports[`i']
    if `cand' >= `p_low' & `cand' <= `p_high' & vol3[`i'] != . {
        capture drop regime_3
        gen regime_3 = (debt_service_exports <= `cand')
        quietly regress vol3 debt_service_exports i.regime_3 reserves_months_imports current_account if vol3 != .
        local ssr = e(rss)
        if `min_ssr3' == . | `ssr' < `min_ssr3' {
            local min_ssr3   = `ssr'
            local gamma_opt3 = `cand'
        }
        capture drop regime_3
    }
}
local gamma3 = `gamma_opt3'
scalar g_3 = `gamma3'
display _newline "=== VOL3 (3-YEAR WINDOW) ==="
display "1. Threshold estimate (γ*): " %6.4f `gamma3' "%"

capture drop high_dse_3
gen high_dse_3 = (debt_service_exports > `gamma3')

* 2. Regime (threshold) coefficient
regress vol3 debt_service_exports i.high_dse_3 reserves_months_imports current_account if vol3 != .
scalar delta_3 = _b[1.high_dse_3]
display "2. Regime coefficient (δ): " _b[1.high_dse_3] "   SE: " _se[1.high_dse_3] "   p: " (2*ttail(e(df_r), abs(_b[1.high_dse_3]/_se[1.high_dse_3])))

* Observed sup-F
scalar q3 = 1
local min_rss_obs3 = .
forvalues i = 1/`n_full' {
    local cand = debt_service_exports[`i']
    if `cand' >= `p_low' & `cand' <= `p_high' & vol3[`i'] != . {
        capture drop reg_obs3
        gen reg_obs3 = (debt_service_exports <= `cand')
        quietly regress vol3 debt_service_exports i.reg_obs3 reserves_months_imports current_account if vol3 != .
        local rss_obs = e(rss)
        if `min_rss_obs3' == . | `rss_obs' < `min_rss_obs3' {
            local min_rss_obs3 = `rss_obs'
        }
        capture drop reg_obs3
    }
}
scalar supF_obs_3 = ((rss_linear_3 - `min_rss_obs3')/q3) / (`min_rss_obs3'/(n_vol3 - 2*q3 - 2))

* 3. Bootstrap sup-F p-value - 1,000 reps, Rademacher weights
set seed 42
local B = 1000
capture postclose bootsupF3
capture erase "boot_supF_vol3_dist.dta"
tempname bootsupF3
postfile `bootsupF3' supF_b using "boot_supF_vol3_dist.dta", replace
quietly regress vol3 debt_service_exports reserves_months_imports current_account if vol3 != .
capture drop yhat_lin_3 resid_lin_3
predict yhat_lin_3 if vol3 != ., xb
predict resid_lin_3 if vol3 != ., residuals
quietly {
    forvalues b = 1/`B' {
        capture drop bw3
        gen bw3 = (runiform() > 0.5)*2 - 1
        capture drop by3
        gen by3 = yhat_lin_3 + bw3 * resid_lin_3
        regress by3 debt_service_exports reserves_months_imports current_account if vol3 != .
        local rss_lin_b = e(rss)
        local min_rss_b = .
        forvalues i = 1/`n_full' {
            local cand = debt_service_exports[`i']
            if `cand' >= `p_low' & `cand' <= `p_high' & vol3[`i'] != . {
                capture drop reg_b3
                gen reg_b3 = (debt_service_exports <= `cand')
                regress by3 debt_service_exports i.reg_b3 reserves_months_imports current_account if vol3 != .
                local rss_b = e(rss)
                if `min_rss_b' == . | `rss_b' < `min_rss_b' {
                    local min_rss_b = `rss_b'
                }
                capture drop reg_b3
            }
        }
        local supF_b = ((`rss_lin_b' - `min_rss_b')/q3) / (`min_rss_b'/(n_vol3 - 2*q3 - 2))
        post `bootsupF3' (`supF_b')
        capture drop bw3 by3
        if mod(`b', 200)==0 noisily display "VOL3 sup-F Bootstrap `b' of `B'"
    }
}
postclose `bootsupF3'
preserve
use "boot_supF_vol3_dist.dta", clear
quietly count if supF_b >= supF_obs_3
local boot_p_3 = r(N)/_N
display "3. Bootstrap sup-F p-value: " %6.4f `boot_p_3' "   (observed sup-F: " %8.4f supF_obs_3 ")"
restore
scalar bp_3 = `boot_p_3'


* ============================ VOL4 (4-YEAR WINDOW) ============================
* 1. Threshold estimate - grid search
quietly regress vol4 debt_service_exports reserves_months_imports current_account if vol4 != .
scalar rss_linear_4 = e(rss)
scalar n_vol4       = e(N)
local min_ssr4   = .
local gamma_opt4 = .
forvalues i = 1/`n_full' {
    local cand = debt_service_exports[`i']
    if `cand' >= `p_low' & `cand' <= `p_high' & vol4[`i'] != . {
        capture drop regime_4
        gen regime_4 = (debt_service_exports <= `cand')
        quietly regress vol4 debt_service_exports i.regime_4 reserves_months_imports current_account if vol4 != .
        local ssr = e(rss)
        if `min_ssr4' == . | `ssr' < `min_ssr4' {
            local min_ssr4   = `ssr'
            local gamma_opt4 = `cand'
        }
        capture drop regime_4
    }
}
local gamma4 = `gamma_opt4'
scalar g_4 = `gamma4'
display _newline "=== VOL4 (4-YEAR WINDOW) ==="
display "1. Threshold estimate (γ*): " %6.4f `gamma4' "%"

capture drop high_dse_4
gen high_dse_4 = (debt_service_exports > `gamma4')

* 2. Regime (threshold) coefficient
regress vol4 debt_service_exports i.high_dse_4 reserves_months_imports current_account if vol4 != .
scalar delta_4 = _b[1.high_dse_4]
display "2. Regime coefficient (δ): " _b[1.high_dse_4] "   SE: " _se[1.high_dse_4] "   p: " (2*ttail(e(df_r), abs(_b[1.high_dse_4]/_se[1.high_dse_4])))

* Observed sup-F
scalar q4 = 1
local min_rss_obs4 = .
forvalues i = 1/`n_full' {
    local cand = debt_service_exports[`i']
    if `cand' >= `p_low' & `cand' <= `p_high' & vol4[`i'] != . {
        capture drop reg_obs4
        gen reg_obs4 = (debt_service_exports <= `cand')
        quietly regress vol4 debt_service_exports i.reg_obs4 reserves_months_imports current_account if vol4 != .
        local rss_obs = e(rss)
        if `min_rss_obs4' == . | `rss_obs' < `min_rss_obs4' {
            local min_rss_obs4 = `rss_obs'
        }
        capture drop reg_obs4
    }
}
scalar supF_obs_4 = ((rss_linear_4 - `min_rss_obs4')/q4) / (`min_rss_obs4'/(n_vol4 - 2*q4 - 2))

* 3. Bootstrap sup-F p-value - 1,000 reps, Rademacher weights
set seed 42
local B = 1000
capture postclose bootsupF4
capture erase "boot_supF_vol4_dist.dta"
tempname bootsupF4
postfile `bootsupF4' supF_b using "boot_supF_vol4_dist.dta", replace
quietly regress vol4 debt_service_exports reserves_months_imports current_account if vol4 != .
capture drop yhat_lin_4 resid_lin_4
predict yhat_lin_4 if vol4 != ., xb
predict resid_lin_4 if vol4 != ., residuals
quietly {
    forvalues b = 1/`B' {
        capture drop bw4
        gen bw4 = (runiform() > 0.5)*2 - 1
        capture drop by4
        gen by4 = yhat_lin_4 + bw4 * resid_lin_4
        regress by4 debt_service_exports reserves_months_imports current_account if vol4 != .
        local rss_lin_b = e(rss)
        local min_rss_b = .
        forvalues i = 1/`n_full' {
            local cand = debt_service_exports[`i']
            if `cand' >= `p_low' & `cand' <= `p_high' & vol4[`i'] != . {
                capture drop reg_b4
                gen reg_b4 = (debt_service_exports <= `cand')
                regress by4 debt_service_exports i.reg_b4 reserves_months_imports current_account if vol4 != .
                local rss_b = e(rss)
                if `min_rss_b' == . | `rss_b' < `min_rss_b' {
                    local min_rss_b = `rss_b'
                }
                capture drop reg_b4
            }
        }
        local supF_b = ((`rss_lin_b' - `min_rss_b')/q4) / (`min_rss_b'/(n_vol4 - 2*q4 - 2))
        post `bootsupF4' (`supF_b')
        capture drop bw4 by4
        if mod(`b', 200)==0 noisily display "VOL4 sup-F Bootstrap `b' of `B'"
    }
}
postclose `bootsupF4'
preserve
use "boot_supF_vol4_dist.dta", clear
quietly count if supF_b >= supF_obs_4
local boot_p_4 = r(N)/_N
display "3. Bootstrap sup-F p-value: " %6.4f `boot_p_4' "   (observed sup-F: " %8.4f supF_obs_4 ")"
restore
scalar bp_4 = `boot_p_4'


* ============================ VOL5 (5-YEAR WINDOW) ============================
* 1. Threshold estimate - grid search
quietly regress vol5 debt_service_exports reserves_months_imports current_account if vol5 != .
scalar rss_linear_5 = e(rss)
scalar n_vol5       = e(N)
local min_ssr5   = .
local gamma_opt5 = .
forvalues i = 1/`n_full' {
    local cand = debt_service_exports[`i']
    if `cand' >= `p_low' & `cand' <= `p_high' & vol5[`i'] != . {
        capture drop regime_5
        gen regime_5 = (debt_service_exports <= `cand')
        quietly regress vol5 debt_service_exports i.regime_5 reserves_months_imports current_account if vol5 != .
        local ssr = e(rss)
        if `min_ssr5' == . | `ssr' < `min_ssr5' {
            local min_ssr5   = `ssr'
            local gamma_opt5 = `cand'
        }
        capture drop regime_5
    }
}
local gamma5 = `gamma_opt5'
scalar g_5 = `gamma5'
display _newline "=== VOL5 (5-YEAR WINDOW) ==="
display "1. Threshold estimate (γ*): " %6.4f `gamma5' "%"

capture drop high_dse_5
gen high_dse_5 = (debt_service_exports > `gamma5')

* 2. Regime (threshold) coefficient
regress vol5 debt_service_exports i.high_dse_5 reserves_months_imports current_account if vol5 != .
scalar delta_5 = _b[1.high_dse_5]
display "2. Regime coefficient (δ): " _b[1.high_dse_5] "   SE: " _se[1.high_dse_5] "   p: " (2*ttail(e(df_r), abs(_b[1.high_dse_5]/_se[1.high_dse_5])))

* Observed sup-F
scalar q5 = 1
local min_rss_obs5 = .
forvalues i = 1/`n_full' {
    local cand = debt_service_exports[`i']
    if `cand' >= `p_low' & `cand' <= `p_high' & vol5[`i'] != . {
        capture drop reg_obs5
        gen reg_obs5 = (debt_service_exports <= `cand')
        quietly regress vol5 debt_service_exports i.reg_obs5 reserves_months_imports current_account if vol5 != .
        local rss_obs = e(rss)
        if `min_rss_obs5' == . | `rss_obs' < `min_rss_obs5' {
            local min_rss_obs5 = `rss_obs'
        }
        capture drop reg_obs5
    }
}
scalar supF_obs_5 = ((rss_linear_5 - `min_rss_obs5')/q5) / (`min_rss_obs5'/(n_vol5 - 2*q5 - 2))

* 3. Bootstrap sup-F p-value - 1,000 reps, Rademacher weights
set seed 43
local B = 1000
capture postclose bootsupF5
capture erase "boot_supF_vol5_dist.dta"
tempname bootsupF5
postfile `bootsupF5' supF_b using "boot_supF_vol5_dist.dta", replace
quietly regress vol5 debt_service_exports reserves_months_imports current_account if vol5 != .
capture drop yhat_lin_5 resid_lin_5
predict yhat_lin_5 if vol5 != ., xb
predict resid_lin_5 if vol5 != ., residuals
quietly {
    forvalues b = 1/`B' {
        capture drop bw5
        gen bw5 = (runiform() > 0.5)*2 - 1
        capture drop by5
        gen by5 = yhat_lin_5 + bw5 * resid_lin_5
        regress by5 debt_service_exports reserves_months_imports current_account if vol5 != .
        local rss_lin_b = e(rss)
        local min_rss_b = .
        forvalues i = 1/`n_full' {
            local cand = debt_service_exports[`i']
            if `cand' >= `p_low' & `cand' <= `p_high' & vol5[`i'] != . {
                capture drop reg_b5
                gen reg_b5 = (debt_service_exports <= `cand')
                regress by5 debt_service_exports i.reg_b5 reserves_months_imports current_account if vol5 != .
                local rss_b = e(rss)
                if `min_rss_b' == . | `rss_b' < `min_rss_b' {
                    local min_rss_b = `rss_b'
                }
                capture drop reg_b5
            }
        }
        local supF_b = ((`rss_lin_b' - `min_rss_b')/q5) / (`min_rss_b'/(n_vol5 - 2*q5 - 2))
        post `bootsupF5' (`supF_b')
        capture drop bw5 by5
        if mod(`b', 200)==0 noisily display "VOL5 sup-F Bootstrap `b' of `B'"
    }
}
postclose `bootsupF5'
preserve
use "boot_supF_vol5_dist.dta", clear
quietly count if supF_b >= supF_obs_5
local boot_p_5 = r(N)/_N
display "3. Bootstrap sup-F p-value: " %6.4f `boot_p_5' "   (observed sup-F: " %8.4f supF_obs_5 ")"
restore
scalar bp_5 = `boot_p_5'


*------------------------------------------------------------------------------
* WINDOW-DECAY SUMMARY  (2-yr primary + 3/4/5-yr alternates)      [Table 4.11]
*------------------------------------------------------------------------------
display _newline "================================================================"
display "WINDOW DECAY SUMMARY"
display "Window          Threshold γ*      Regime δ        Bootstrap p"
display "2-year (prim)   " %8.3f gamma_vol2p "        " %8.3f delta_2p "     " %6.4f boot_p_2p
display "3-year          " %8.3f g_3         "        " %8.3f delta_3  "     " %6.4f bp_3
display "4-year          " %8.3f g_4         "        " %8.3f delta_4  "     " %6.4f bp_4
display "5-year          " %8.3f g_5         "        " %8.3f delta_5  "     " %6.4f bp_5
display "================================================================"

*==============================================================================
* PART III  -  ADDITIONAL RUNS (2-YEAR WINDOW): LAGGED THRESHOLD VARIABLE
*               AND ADDED CONTROLS
*==============================================================================

*------------------------------------------------------------------------------
* 19. Lagged threshold variable: DSE lagged one year              [Appendix H]
*------------------------------------------------------------------------------
sort Year
capture drop dse_lag1
gen dse_lag1 = L.debt_service_exports
label variable dse_lag1 "DSE lagged one year"

capture drop lag_ok
gen byte lag_ok = (vol2 != . & dse_lag1 != . & reserves_months_imports != . & current_account != .)

preserve
quietly keep if dse_lag1 != .
sort dse_lag1
local n_lag  = _N
local k_lag  = floor(0.15 * `n_lag')
local lag_lo = dse_lag1[`=`k_lag'+1']
local lag_hi = dse_lag1[`=`n_lag'-`k_lag'']
restore
display _newline "Grid search range for lagged DSE (15% trim): [" %5.3f `lag_lo' ", " %5.3f `lag_hi' "]"

local min_rss_lag = .
local gamma_lag   = .
forvalues i = 1/`=_N' {
    local cand = dse_lag1[`i']
    if `cand' >= `lag_lo' & `cand' <= `lag_hi' & lag_ok[`i'] == 1 {
        capture drop reg_lag
        gen reg_lag = (dse_lag1 <= `cand')
        quietly regress vol2 dse_lag1 i.reg_lag reserves_months_imports current_account if lag_ok == 1
        local rss_l = e(rss)
        if `min_rss_lag' == . | `rss_l' < `min_rss_lag' {
            local min_rss_lag = `rss_l'
            local gamma_lag   = `cand'
        }
        capture drop reg_lag
    }
}
scalar g_lag = `gamma_lag'
display "Optimal threshold γ* (lagged DSE): " %6.4f `gamma_lag' "%"

capture drop high_lag
gen high_lag = (dse_lag1 > `gamma_lag') if lag_ok == 1
label variable high_lag "1 = lagged DSE above threshold"
regress vol2 dse_lag1 i.high_lag reserves_months_imports current_account if lag_ok == 1
estimates store lagged_dse
scalar delta_lag = _b[1.high_lag]
scalar se_lag    = _se[1.high_lag]
scalar r2_lag    = e(r2)
scalar n_lag_s   = e(N)

quietly count if lag_ok == 1 & dse_lag1 <= `gamma_lag'
local nlow_lag = r(N)
quietly count if lag_ok == 1 & dse_lag1 > `gamma_lag'
local nhigh_lag = r(N)
display "Regime membership: " `nlow_lag' " low, " `nhigh_lag' " high"

quietly regress vol2 dse_lag1 reserves_months_imports current_account if lag_ok == 1
scalar rss_linear_lag = e(rss)
scalar df_lag         = e(df_r)
scalar supF_obs_lag   = (rss_linear_lag - `min_rss_lag') / (`min_rss_lag' / df_lag)
display _newline "Observed sup-F (lagged DSE): " %8.4f supF_obs_lag

* Fixed-regressor wild bootstrap (Rademacher), 1,000 reps
capture drop yhat_lag resid_lag
predict yhat_lag if lag_ok == 1, xb
predict resid_lag if lag_ok == 1, residuals

set seed 42
local B = 1000
capture postclose bootlag
capture erase "boot_supF_lagdse_dist.dta"
tempname bootlag
postfile `bootlag' supF_b gamma_b using "boot_supF_lagdse_dist.dta", replace

quietly {
    forvalues b = 1/`B' {
        capture drop bw_lag by_lag
        gen double bw_lag = (runiform() > 0.5)*2 - 1 if lag_ok == 1
        gen double by_lag = yhat_lag + bw_lag * resid_lag if lag_ok == 1

        regress by_lag dse_lag1 reserves_months_imports current_account if lag_ok == 1
        local rss_lin_b = e(rss)

        local min_rss_b = .
        local gamma_b   = .
        forvalues i = 1/`=_N' {
            local cand = dse_lag1[`i']
            if `cand' >= `lag_lo' & `cand' <= `lag_hi' & lag_ok[`i'] == 1 {
                capture drop reg_b_lag
                gen reg_b_lag = (dse_lag1 <= `cand')
                regress by_lag dse_lag1 i.reg_b_lag reserves_months_imports current_account if lag_ok == 1
                local rss_b = e(rss)
                if `min_rss_b' == . | `rss_b' < `min_rss_b' {
                    local min_rss_b = `rss_b'
                    local gamma_b   = `cand'
                }
                capture drop reg_b_lag
            }
        }
        post `bootlag' ((`rss_lin_b' - `min_rss_b') / (`min_rss_b' / df_lag)) (`gamma_b')
        capture drop bw_lag by_lag
        if mod(`b', 200)==0 noisily display "Lagged-DSE bootstrap `b' of `B'"
    }
}
postclose `bootlag'

preserve
use "boot_supF_lagdse_dist.dta", clear
quietly count if supF_b >= supF_obs_lag
local boot_p_lag = r(N)/_N
_pctile gamma_b, p(2.5 97.5)
local ci_lo_lag = r(r1)
local ci_hi_lag = r(r2)
display _newline "=== Wild Bootstrap (Rademacher) sup-F - lagged DSE ==="
display "Observed sup-F: " supF_obs_lag
display "Bootstrap p-value: " %6.4f `boot_p_lag'
display "Bootstrap 95% CI for γ*: [" %5.3f `ci_lo_lag' ", " %5.3f `ci_hi_lag' "]"
restore
scalar boot_p_lag = `boot_p_lag'
scalar ci_lo_lag  = `ci_lo_lag'
scalar ci_hi_lag  = `ci_hi_lag'
capture drop yhat_lag resid_lag

*------------------------------------------------------------------------------
* 20. Additional controls, one at a time               [Appendix IA, IB, IC]
*     IA commodity terms-of-trade index | IB CPI inflation | IC government
*     consumption/GDP. Threshold re-estimated by grid search in each model.
*------------------------------------------------------------------------------
* Commodity terms-of-trade index, base 2001 = 100 (gold, cocoa, oil prices)
sort Year
quietly summarize gold_price  if Year == 2001
scalar base_gold  = r(mean)
quietly summarize cocoa_price if Year == 2001
scalar base_cocoa = r(mean)
quietly summarize oil_price   if Year == 2001
scalar base_oil   = r(mean)

capture drop commodity_tot_index
gen commodity_tot_index = 100*(0.6376*(gold_price/base_gold) + 0.3624*(cocoa_price/base_cocoa)) if Year < 2011
replace commodity_tot_index = 100*(0.4360*(gold_price/base_gold) + 0.3558*(oil_price/base_oil) + 0.2081*(cocoa_price/base_cocoa)) if Year >= 2011
label variable commodity_tot_index "Commodity ToT index (gold, cocoa, oil; export-share weighted, 2001=100)"

* Grid: 15% trim on the full 22-year DSE distribution, as in the primary model
preserve
sort debt_service_exports
local n_c  = _N
local k_c  = floor(0.15 * `n_c')
local c_lo = debt_service_exports[`=`k_c'+1']
local c_hi = debt_service_exports[`=`n_c'-`k_c'']
restore

foreach c in commodity_tot_index cpi_inflation gov_consumption_gdp {
    local min_rss_c = .
    local gamma_c   = .
    forvalues i = 1/`=_N' {
        local cand = debt_service_exports[`i']
        if `cand' >= `c_lo' & `cand' <= `c_hi' & vol2[`i'] != . & `c'[`i'] != . {
            capture drop reg_c
            gen reg_c = (debt_service_exports <= `cand')
            quietly regress vol2 debt_service_exports i.reg_c reserves_months_imports current_account `c' if vol2 != . & `c' != .
            local rss_c = e(rss)
            if `min_rss_c' == . | `rss_c' < `min_rss_c' {
                local min_rss_c = `rss_c'
                local gamma_c   = `cand'
            }
            capture drop reg_c
        }
    }
    capture drop high_c
    gen high_c = (debt_service_exports > `gamma_c')
    display _newline "=== Added control: `c'   (γ* by grid search: " %5.3f `gamma_c' "%) ==="
    regress vol2 debt_service_exports i.high_c reserves_months_imports current_account `c' if vol2 != . & `c' != .
    estimates store ctrl_`c'
    scalar g_`c' = `gamma_c'
    scalar d_`c' = _b[1.high_c]
    scalar s_`c' = _se[1.high_c]
    scalar r_`c' = e(r2)
    scalar n_`c' = e(N)
    capture drop high_c
}

*------------------------------------------------------------------------------
* 21. Summary - additional runs                          [Appendices H and I]
*------------------------------------------------------------------------------
quietly estimates restore threshold_vol2p
display _newline "================================================================"
display "ADDITIONAL RUNS (2-YEAR WINDOW)"
display "================================================================"
display "                                 γ*        δ     s.e.       R2     N"
display %-28s "Baseline (vol2)"            %8.3f gamma_vol2p %8.3f delta_2p %8.3f _se[1.high_dse_2p] %8.3f r2_threshold_2p %5.0f n_threshold_2p
display %-28s "Lagged DSE (App. H)"        %8.3f g_lag %8.3f delta_lag %8.3f se_lag %8.3f r2_lag %5.0f n_lag_s
display %-28s "+ Commodity ToT (App. IA)"  %8.3f g_commodity_tot_index %8.3f d_commodity_tot_index %8.3f s_commodity_tot_index %8.3f r_commodity_tot_index %5.0f n_commodity_tot_index
display %-28s "+ CPI inflation (App. IB)"  %8.3f g_cpi_inflation %8.3f d_cpi_inflation %8.3f s_cpi_inflation %8.3f r_cpi_inflation %5.0f n_cpi_inflation
display %-28s "+ Gov. consumption (App. IC)" %8.3f g_gov_consumption_gdp %8.3f d_gov_consumption_gdp %8.3f s_gov_consumption_gdp %8.3f r_gov_consumption_gdp %5.0f n_gov_consumption_gdp
display "----------------------------------------------------------------"
display "Lagged DSE: sup-F = " %6.2f supF_obs_lag ",  bootstrap p = " %6.4f boot_p_lag ",  95% CI for γ*: [" %5.3f ci_lo_lag ", " %5.3f ci_hi_lag "]"
display "================================================================"

*==============================================================================
* END OF DO-FILE
*==============================================================================
