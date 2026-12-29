# Figures drawn from data

One script per figure, named after the figure's ID. The comment at the top of a script says
what the figure shows, which chapter uses it and which data it needs.

The FRED data are not in the repository; the Laubach-Williams estimates of the Federal Reserve
Bank of New York are in `data/other/`. Get a free
[FRED API key](https://fred.stlouisfed.org/docs/api/api_key.html), then download everything the
figures need with one command, run from the folder of `build.jl`:

```bash
export FRED_API_KEY="your key"
julia --project=. build.jl --download
```

After that, the figures build offline, without the key. Three figures of forecasts and
expectations also need two files that this command does not make (see below).

| Chapter 1 | Shows |
| --- | --- |
| `us_real_gdp_timeseries` | Real GDP |
| `us_gdp_loglinear_trend` | Log real GDP and its log-linear trend |
| `us_gdp_loglinear_deviations` | Deviations of real GDP from the log-linear trend |
| `us_gdp_hp_deviations` | Deviations of real GDP from the HP trend and the log-linear trend |
| `us_consumption_investment_hp_deviations` | Deviations of consumption and investment from HP trends |
| `us_gdp_hp_comparisons` | HP trends of real GDP for three values of λ |
| `us_gdp_consumption_hp_cycles` | Deviations of real GDP and consumption from HP trends |
| `us_gdp_hp_trendgrowth` | Growth of the HP trend of real GDP per worker |
| `us_labour_share` | Labour share of GDP |
| `us_consumption_investment_ratios` | Consumption and investment as shares of GDP, in current dollars |

| Chapter 5 | Shows |
| --- | --- |
| `us_real_oil_price` | Real price of West Texas Intermediate crude oil, monthly, January 1974 to March 2015, in March 2015 US dollars a barrel |

| Chapter 8 | Shows |
| --- | --- |
| `unemployment_rates_oecd` | Harmonised unemployment rates of the euro area, the United States, Japan, France, Italy and the United Kingdom, quarterly, 1983Q1 to 2022Q4 |
| `us_beveridge_curve` | US vacancy rate against the unemployment rate, monthly, December 2000 to December 2024 |

| Chapter 10 | Shows |
| --- | --- |
| `us_unemployment_inflation` | US unemployment rate and CPI inflation, quarterly, 1950Q1 to 2023Q4, with NBER recessions shaded |
| `us_output_money_correlations` | Dynamic correlations of US real GDP in quarter t with the monetary base (M₀), M1 and M2 in quarter t+j, quarterly, 1967Q1 to 2008Q2 and 1984Q1 to 2008Q2. All series are logs, as deviations from an HP trend (λ = 1600) estimated on 1967Q1 to 2008Q2 |
| `us_output_prices_rates_correlations` | Dynamic correlations of US real GDP in quarter t with interest rates and the GDP deflator in quarter t+j, quarterly, 1967Q1 to 2008Q2 and 1984Q1 to 2008Q2. GDP and the deflator are logs, as deviations from an HP trend (λ = 1600) estimated on 1967Q1 to 2008Q2. The interest rates |
| `us_interest_rates` | US interest rates, monthly, January 1967 to September 2008: the 3-month Treasury bill rate, the 10-year Treasury rate, the 30-year mortgage rate and the yield on Baa corporate bonds |
| `us_detrended_money_gdp` | US real GDP, M1 and M2 as deviations from trend, quarterly, 1967Q1 to 2008Q2, with NBER recessions shaded |
| `us_interest_rates_detrended_gdp` | The federal funds rate, the 3-month Treasury bill rate and detrended US real GDP, quarterly, 1967Q1 to 2008Q2, with NBER recessions shaded |

| Chapter 11 | Shows |
| --- | --- |
| `us_phillips_scatter` | US inflation against the unemployment rate, quarterly, 1955Q1 to 2024Q4. Inflation is the percentage change of the GDP deflator from the same quarter of the year before |
| `us_labour_share_nonfarm` | The labour share in the US non-farm business sector: labour compensation, with that of the self-employed, over output, as an index (2017 = 100) |
| `us_natural_rate_real_funds_rate` | The actual US real interest rate and the two-sided Laubach-Williams estimate of the natural rate, quarterly, 1961Q1 to 2026Q3, in percent a year |
| `us_natural_rate_one_two_sided` | One-sided and two-sided Laubach-Williams estimates of the US natural real rate of interest, quarterly, 1961Q1 to 2026Q3, in percent a year |
| `us_trend_growth_one_two_sided` | One-sided and two-sided Laubach-Williams estimates of the trend growth rate of US potential output, quarterly, 1961Q1 to 2026Q3, in percent a year |
| `us_output_gap_laubach_williams` | One-sided and two-sided Laubach-Williams estimates of the US output gap, the deviation of real GDP from potential output in percent, quarterly, 1961Q1 to 2026Q3. From 2020 to 2024 the gap leaves out the direct effect of the COVID-19 pandemic on GDP, as the model estimates it |

| Chapter 14 | Shows |
| --- | --- |
| `policy_rates_lower_bound` | Policy rates in the United States, the euro area, the United Kingdom and Japan |
| `us_core_inflation_spf_forecast` | US core CPI inflation, first release, and the median forecast made one quarter earlier, quarterly, 2007Q2 to 2026Q3 |
| `us_gdp_growth_spf_forecast` | US real GDP growth, first release, and the median forecast made one quarter earlier, quarterly, 2007Q2 to 2026Q3 |
| `us_inflation_long_run_expectations` | US CPI inflation and the median forecast of average inflation over the next ten years, quarterly, 1991Q4 to 2026Q4 |

The three figures of forecasts and expectations share `spf.jl` and need the two files in
`data/spf/`, which are not in the repository:
[`../data/README.md`](../data/README.md#spf) says how to make them. Without them the build leaves
the three figures out.

| Chapter 18 | Shows |
| --- | --- |
| `us_house_prices` | S&P Case-Shiller 20-city house price index, monthly, 2000 to 2010 |
| `us_taylor_rule_funds_rate` | The federal funds rate and the rule of Taylor (1993), with headline and core CPI inflation, quarterly, 1987Q3 to 2011Q2 |
| `us_taylor_rule_funds_rate_2000s` | The same, 2000Q4 to 2006Q2 |
| `us_inflation_measures_2000s` | CPI, core CPI, PCE and core PCE inflation, year on year, quarterly, 2001Q1 to 2007Q3 |
| `us_jobless_recovery` | Unemployment rate and growth of output per hour in the non-farm business sector, quarterly, 2001Q1 to 2007Q3 |
| `us_shadow_vs_traditional_banks` | Liabilities of US shadow banks and traditional banks, quarterly, 1952Q1 to 2011Q3 |
| `us_market_vs_bank_based_assets` | Assets of market-based and bank-based intermediaries in the US, 2007Q2 |
| `lehman_balance_sheet_2007` | The balance sheet of Lehman Brothers, 30 November 2007 |
| `us_broker_dealer_repos` | Repos of the US primary dealers and equity of brokers and dealers, relative to the assets of brokers and dealers, quarterly, 1998Q1 to 2007Q4 |
| `us_leverage_asset_growth_by_sector` | Asset growth against leverage growth for US households, non-financial corporations, banks, and brokers and dealers, quarterly, 1963Q1 to 2006Q4 |
| `bear_stearns_cash` | The liquidity pool of Bear Stearns, daily, 22 February to 13 March 2008 |
| `fed_balance_sheet_composition` | Composition of the assets of the Federal Reserve, weekly, July 2007 to June 2011 |
| `central_bank_assets` | Assets of four central banks as percentages of GDP, monthly, 2007 to 2015 |

The HP filter in these figures is the two-sided `hp_filter`, applied to the log of each series.

The two Taylor rule figures share `taylor_rule.jl`.
