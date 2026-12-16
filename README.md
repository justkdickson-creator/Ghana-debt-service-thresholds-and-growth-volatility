# Debt Service Thresholds and Growth Volatility in Ghana

Data and Stata code for my MPhil thesis in Economics at the University of Ghana, *Debt Service Thresholds and Growth Volatility in Ghana: A Hansen Threshold Regression Analysis, 2001 to 2022*. The do-file reproduces the estimation results, tables and figures of Chapter Four, together with the appendix checks listed below.

## Files

| File | What it is |
|---|---|
| `Dickson_thesis_replication.do` | The Stata do-file |
| `Threshold_Regression_Data_-_Jkdickson_thesis.dta` | The dataset in Stata format |
| `Threshold_Regression_Data_-_Jkdickson_thesis.csv` | The same dataset as plain text, for anyone without Stata |

## Data

The data are annual observations for Ghana from 2001 to 2022, 22 years with no missing values. Most series come from the World Bank World Development Indicators. The three commodity prices come from the World Bank Commodity Price Data (the Pink Sheet). The file holds a few more series than the thesis uses; the ones the do-file reads are these.

| Variable | Definition |
|---|---|
| `Year` | Calendar year |
| `gdp_growth` | Annual real GDP growth, per cent |
| `debt_service_exports` | Debt service as a percentage of exports |
| `reserves_months_imports` | Reserves in months of import cover |
| `current_account` | Current account balance, per cent of GDP |
| `cpi_inflation` | Consumer price inflation, per cent |
| `gov_consumption_gdp` | Government final consumption, per cent of GDP |
| `gold_price` | Gold, US$ per troy ounce |
| `cocoa_price` | Cocoa, US$ per kg |
| `oil_price` | Crude oil, US$ per barrel |

The do-file builds the rest itself: the rolling volatility measures `vol2` to `vol5` (rolling standard deviations of `gdp_growth`, with `vol2` as the dependent variable), the regime indicator, the lagged debt service series, and the commodity terms-of-trade index (2001 = 100, weighted by export shares of gold and cocoa before 2011 and of gold, oil and cocoa from 2011).

## How to run

The do-file does not load the data, so that has to be done first.

1. Put the three files in one folder.
2. In Stata, point the working directory at that folder. Opening a do-file does not do this for you.
3. Load the data, then run the do-file.

```stata
cd "path\to\the\folder"
use "Threshold_Regression_Data_-_Jkdickson_thesis.dta", clear
do "Dickson_thesis_replication.do"
```

If you do not have the `.dta` to hand, `import delimited "Threshold_Regression_Data_-_Jkdickson_thesis.csv", clear` works in its place.

I used Stata 17. No user-written packages are needed. Every bootstrap has its seed set in the file, so repeat runs give the same numbers. The bootstraps are the slow part and the whole file takes several minutes. Figures and the bootstrap distribution files are saved in the working folder.

## What the do-file covers

| Sections | Content | Thesis |
|---|---|---|
| 1 to 4 | Volatility measures, descriptive statistics, correlations, linear model | Tables 4.1 to 4.4 |
| 5 to 6 | Threshold search and main threshold regression | Tables 4.5, 4.6 |
| 7 to 10 | Chow and likelihood-ratio tests, sup-F, wild bootstrap, bootstrap interval for the threshold | Table 4.7, Figure 4.2 |
| 11 to 13 | Residual diagnostics, regime comparison, robustness of the estimates | Tables 4.8 to 4.10, 4.12 |
| 14 to 17 | Leave-one-out, policy benchmarks, volatility plot, Cook's distance | Tables 4.13, 4.14, Figures 4.1, 4.3, 4.4 |
| 18 | Summary of the main results | |
| Part II | 3-, 4- and 5-year windows | Table 4.11 |
| 19 | Debt service lagged one year as the threshold variable | Appendix H |
| 20 | Commodity terms of trade, CPI inflation and government consumption added one at a time | Appendix I |
| 21 | Summary of sections 19 and 20 | |

## Main results, for checking a run

| | |
|---|---|
| Estimated threshold | 8.967 per cent of exports |
| Regime coefficient | 3.716 |
| Sample | 21 observations, 2002 to 2022 |
| R squared, linear and threshold model | 0.122 and 0.622 |
| Chow test | F(1,16) = 21.18 |
| Likelihood-ratio test | 17.70 |
| Observed sup-F | 22.50, bootstrap p-value 0.005 |
| Leave-one-out threshold | mean 8.961, range 8.844 to 8.967 |
| Lagged debt service (Appendix H) | threshold 7.932, regime coefficient 3.746 |
| Added controls (Appendix I) | regime coefficient 3.027, 3.952 and 3.799 |

## Citation

Dickson, J. K. (2026). *Debt Service Thresholds and Growth Volatility in Ghana: A Hansen Threshold Regression Analysis, 2001 to 2022*. MPhil thesis, Department of Economics, University of Ghana, Legon.
