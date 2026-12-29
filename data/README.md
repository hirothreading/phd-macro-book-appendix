# Data

## `fred/`

Series from [FRED](https://fred.stlouisfed.org), Federal Reserve Bank of St. Louis. The files are
not in the repository. Get a free
[API key](https://fred.stlouisfed.org/docs/api/api_key.html), then download everything the
figures need with one command, run from the folder of `build.jl`:

```bash
export FRED_API_KEY="your key"
julia --project=. build.jl --download
```

This writes the files listed below to `data/fred/`. After that, building works offline and
without the key. The figures in the book use data downloaded on 25 December 2026.

Each file holds every observation at the series' own frequency. The lines that start with `#`
give the title, units, frequency, seasonal adjustment and download date. FRED dates an
observation by the first day of its period.

| File | Series | Source | Terms |
| --- | --- | --- | --- |
| `GDPC1.csv` | Real gross domestic product | US Bureau of Economic Analysis | Public domain, citation requested |
| `PCECC96.csv` | Real personal consumption expenditures | US Bureau of Economic Analysis | Public domain, citation requested |
| `GPDIC1.csv` | Real gross private domestic investment | US Bureau of Economic Analysis | Public domain, citation requested |
| `GDP.csv` | Gross domestic product, current dollars | US Bureau of Economic Analysis | Public domain, citation requested |
| `PCEC.csv` | Personal consumption expenditures, current dollars | US Bureau of Economic Analysis | Public domain, citation requested |
| `GPDI.csv` | Gross private domestic investment, current dollars | US Bureau of Economic Analysis | Public domain, citation requested |
| `CE16OV.csv` | Civilian employment, aged 16 and over, monthly, from the household survey (Current Population Survey) | US Bureau of Labor Statistics | Public domain, citation requested |
| `USREC.csv` | NBER-based recession indicator, from the month after the peak to the trough | Federal Reserve Bank of St. Louis, from the NBER's business cycle dates | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `LABSHPUSA156NRUG.csv` | Share of labour compensation in GDP at current national prices | **Third party:** Penn World Table 11.0, University of Groningen and University of California, Davis | Creative Commons Attribution 4.0. Cite Feenstra, Inklaar and Timmer (2015), "The Next Generation of the Penn World Table", *American Economic Review* 105(10), 3150–3182 |
| `UNRATE.csv` | Unemployment rate, monthly | US Bureau of Labor Statistics | Public domain, citation requested |
| `CPIAUCSL.csv` | Consumer price index for all urban consumers, all items, monthly | US Bureau of Labor Statistics | Public domain, citation requested |
| `GDPDEF.csv` | GDP implicit price deflator | US Bureau of Economic Analysis | Public domain, citation requested |
| `BOGAMBSL.csv` | Monetary base, seasonally adjusted and adjusted for changes in reserve requirements, monthly, 1959 to May 2013 (discontinued) | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `M1SL.csv` | M1, seasonally adjusted, monthly | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `M2SL.csv` | M2, seasonally adjusted, monthly | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `FEDFUNDS.csv` | Federal funds effective rate, monthly | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `TB3MS.csv` | 3-month Treasury bill rate, secondary market, discount basis, monthly | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `GS1.csv` | 1-year Treasury rate, constant maturity, monthly | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `GS10.csv` | 10-year Treasury rate, constant maturity, monthly | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `MORTG.csv` | Contract rate on 30-year, fixed-rate conventional home mortgage commitments, monthly, April 1971 to September 2016 (discontinued) | Board of Governors of the Federal Reserve System, from Freddie Mac's Primary Mortgage Market Survey | FRED marks it "Public Domain: Citation Requested", but the notes to the series say "Copyright, 2016, Freddie Mac. Reprinted with permission" |
| `BAA.csv` | Moody's seasoned Baa corporate bond yield, monthly | **Third party:** Moody's | **Not public domain.** FRED marks it "Copyrighted: Citation Required", and Moody's does not allow copies to be stored or passed on without its written consent |
| `PRS85006173.csv` | Labour share in the non-farm business sector, all workers, index (2017 = 100) | US Bureau of Labor Statistics | Public domain, citation requested |
| `LRHUTTTTEZQ156S.csv` | Harmonised unemployment rate, euro area (19 countries), quarterly, 1990Q3 to 2022Q4 | **Third party:** Organisation for Economic Co-operation and Development (OECD) | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `LRHUTTTTUSQ156S.csv` | Unemployment rate, aged 15 and over, United States, quarterly | **Third party:** Organisation for Economic Co-operation and Development (OECD) | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `LRHUTTTTJPQ156S.csv` | Unemployment rate, aged 15 and over, Japan, quarterly | **Third party:** Organisation for Economic Co-operation and Development (OECD) | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `LRHUTTTTFRQ156S.csv` | Unemployment rate, aged 15 and over, France, quarterly | **Third party:** Organisation for Economic Co-operation and Development (OECD) | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `LRHUTTTTITQ156S.csv` | Unemployment rate, aged 15 and over, Italy, quarterly | **Third party:** Organisation for Economic Co-operation and Development (OECD) | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `LRHUTTTTGBQ156S.csv` | Unemployment rate, aged 15 and over, United Kingdom, quarterly | **Third party:** Organisation for Economic Co-operation and Development (OECD) | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `JTSJOL.csv` | Job openings, total non-farm, monthly, from December 2000, from the Job Openings and Labor Turnover Survey | US Bureau of Labor Statistics | Public domain, citation requested |
| `CLF16OV.csv` | Civilian labour force, aged 16 and over, monthly | US Bureau of Labor Statistics | Public domain, citation requested |
| `SPCS20RSA.csv` | S&P Cotality Case-Shiller 20-City Composite Home Price Index, seasonally adjusted, monthly | **Third party:** S&P Dow Jones Indices LLC | **Not public domain.** FRED marks it "Copyrighted: Pre-Approval Required": ask S&P before you reproduce the data |
| `CPILFESL.csv` | Consumer price index for all urban consumers, all items less food and energy, monthly | US Bureau of Labor Statistics | Public domain, citation requested |
| `PCEPI.csv` | Price index of personal consumption expenditures, monthly | US Bureau of Economic Analysis | Public domain, citation requested |
| `PCEPILFE.csv` | Price index of personal consumption expenditures excluding food and energy, monthly | US Bureau of Economic Analysis | Public domain, citation requested |
| `GDPPOT.csv` | Real potential gross domestic product | US Congressional Budget Office | Public domain, citation requested |
| `OPHNFB.csv` | Output per hour of all workers in the non-farm business sector, index (2017 = 100) | US Bureau of Labor Statistics | Public domain, citation requested |
| `BOGZ1FL893169105Q.csv` | Commercial paper, all sectors, liability | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL662151003Q.csv` | Repurchase agreements of security brokers and dealers, liability | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL404090005Q.csv` | Total financial assets of government-sponsored enterprises | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL404190005Q.csv` | Total liabilities of government-sponsored enterprises | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `AGSEBMPTCMAHDFS.csv` | Mortgages in mortgage pools backed by agencies and government-sponsored enterprises | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL674090005Q.csv` | Total financial assets of issuers of asset-backed securities | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL674190005Q.csv` | Total liabilities of issuers of asset-backed securities | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `MMMFFAQ027S.csv` | Total financial assets of money market funds | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL704190005Q.csv` | Total liabilities of private depository institutions | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL664090005Q.csv` | Total financial assets of security brokers and dealers | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL664190005Q.csv` | Total liabilities of security brokers and dealers | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL614090005Q.csv` | Total financial assets of finance companies | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL474090005Q.csv` | Total financial assets of credit unions | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL754090005Q.csv` | Total financial assets of foreign banking offices in the US | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL764090005Q.csv` | Total financial assets of US-chartered depository institutions (commercial banks and savings institutions) | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1FL764190005Q.csv` | Total liabilities of US-chartered depository institutions | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `TABSHNO.csv` | Total assets of households and non-profit organisations | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `TLBSHNO.csv` | Total liabilities of households and non-profit organisations | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `TABSNNCB.csv` | Total assets of non-financial corporations | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `TLBSNNCB.csv` | Total liabilities of non-financial corporations | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `WALCL.csv` | Total assets of the Federal Reserve, weekly | Board of Governors of the Federal Reserve System, release H.4.1 | Public domain, citation requested |
| `TREAST.csv` | US Treasury securities held by the Federal Reserve, weekly | Board of Governors of the Federal Reserve System, release H.4.1 | Public domain, citation requested |
| `TREAS1T5.csv` | The same, maturing in 1 to 5 years | Board of Governors of the Federal Reserve System, release H.4.1 | Public domain, citation requested |
| `TREAS5T10.csv` | The same, maturing in 5 to 10 years | Board of Governors of the Federal Reserve System, release H.4.1 | Public domain, citation requested |
| `TREAS10Y.csv` | The same, maturing in over 10 years | Board of Governors of the Federal Reserve System, release H.4.1 | Public domain, citation requested |
| `FEDDT.csv` | Federal agency debt securities held by the Federal Reserve, weekly | Board of Governors of the Federal Reserve System, release H.4.1 | Public domain, citation requested |
| `WSHOMCB.csv` | Mortgage-backed securities held by the Federal Reserve, weekly | Board of Governors of the Federal Reserve System, release H.4.1 | Public domain, citation requested |
| `JPNASSETS.csv` | Total assets of the Bank of Japan, monthly | **Third party:** Bank of Japan | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `JPNNGDP.csv` | Gross domestic product of Japan, current yen | **Third party:** Cabinet Office of Japan | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `ECBASSETSW.csv` | Total assets of the Eurosystem, weekly | **Third party:** European Central Bank | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `EUNNGDP.csv` | Gross domestic product of the euro area (19 countries), current euros | **Third party:** Eurostat | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `UKASSETS.csv` | Total assets of the Bank of England, monthly, May 2006 to September 2014 (discontinued) | **Third party:** Bank of England | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `UKNGDP.csv` | Gross domestic product of the United Kingdom, current pounds | **Third party:** UK Office for National Statistics | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `GDPCTPI.csv` | GDP chain-type price index | US Bureau of Economic Analysis | Public domain, citation requested |
| `HOANBS.csv` | Hours worked by all workers in the non-farm business sector, index (2017 = 100) | US Bureau of Labor Statistics | Public domain, citation requested |
| `OUTNFB.csv` | Real value-added output of the non-farm business sector, index (2017 = 100) | US Bureau of Labor Statistics | Public domain, citation requested |
| `IPDNBS.csv` | Value-added output price deflator of the non-farm business sector, index (2017 = 100) | US Bureau of Labor Statistics | Public domain, citation requested |
| `B230RC0Q173SBEA.csv` | Population | US Bureau of Economic Analysis | Public domain, citation requested |
| `PPICRM.csv` | Producer price index for crude materials for further processing, monthly, April 1947 to December 2015 (discontinued) | US Bureau of Labor Statistics | Public domain, citation requested |
| `BOGNONBR.csv` | Non-borrowed reserves of depository institutions, monthly, 1959 to May 2013 (discontinued) | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `EXTENDNS.csv` | Extended credit borrowings of depository institutions from the Federal Reserve, monthly, not seasonally adjusted, May 1975 to December 2002 (discontinued) | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `TRARR.csv` | Total reserves, adjusted for changes in reserve requirements, monthly, 1959 to May 2013 (discontinued) | Board of Governors of the Federal Reserve System | Public domain, citation requested |
| `WTISPLC.csv` | Spot price of West Texas Intermediate crude oil, monthly | Federal Reserve Bank of St. Louis, which joins its series `OILPRICE` (to July 2013) and `MCOILWTICO` (from August 2013) | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |
| `PCND.csv` | Personal consumption expenditures on non-durable goods, current dollars | US Bureau of Economic Analysis | Public domain, citation requested |
| `PCESV.csv` | Personal consumption expenditures on services, current dollars | US Bureau of Economic Analysis | Public domain, citation requested |
| `PCDG.csv` | Personal consumption expenditures on durable goods, current dollars | US Bureau of Economic Analysis | Public domain, citation requested |
| `DNDGRA3Q086SBEA.csv` | Real personal consumption expenditures on non-durable goods, chain-type quantity index | US Bureau of Economic Analysis | Public domain, citation requested |
| `DSERRA3Q086SBEA.csv` | Real personal consumption expenditures on services, chain-type quantity index | US Bureau of Economic Analysis | Public domain, citation requested |
| `DDURRA3Q086SBEA.csv` | Real personal consumption expenditures on durable goods, chain-type quantity index | US Bureau of Economic Analysis | Public domain, citation requested |
| `HNOREMV.csv` | Real estate of households and non-profit organisations, at market value | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1LM165015205Q.csv` | Equipment of non-profit organisations, at current cost | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1LM155111005Q.csv` | Consumer durable goods of households and non-profit organisations, at current cost | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `NNBREMV.csv` | Real estate of non-financial noncorporate business, at market value | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1LM115015205Q.csv` | Equipment of non-financial noncorporate business, at current cost | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `BOGZ1LM115020005Q.csv` | Inventories of non-financial noncorporate business, at market value | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `NCBEILQ027S.csv` | Equities issued by non-financial corporations | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `TFAABSNNCB.csv` | Total financial assets of non-financial corporations | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `FGTCMAHDNS.csv` | Debt securities and loans held by the federal government | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `FGTRREQ027S.csv` | Trade receivables of the federal government | Board of Governors of the Federal Reserve System, Financial Accounts of the United States (Z.1) | Public domain, citation requested |
| `CNP16OV.csv` | Civilian non-institutional population, aged 16 and over, monthly, not seasonally adjusted | US Bureau of Labor Statistics | Public domain, citation requested |
| `COMPNFB.csv` | Hourly compensation of all workers in the non-farm business sector, index (2017 = 100) | US Bureau of Labor Statistics | Public domain, citation requested |
| `PRS85006023.csv` | Average weekly hours of all workers in the non-farm business sector, index (2017 = 100) | US Bureau of Labor Statistics | Public domain, citation requested |
| `FPI.csv` | Private fixed investment, current dollars | US Bureau of Economic Analysis | Public domain, citation requested |
| `ECBDFR.csv` | Rate on the deposit facility of the Eurosystem, daily, from January 1999 | **Third party:** European Central Bank | **Not public domain.** The notes to the series say "Copyright, 2021, European Central Bank (ECB). Reprinted with permission" |
| `IUDSOIA.csv` | Sterling overnight index average (SONIA), daily, from January 1997 | **Third party:** Bank of England | **Not public domain.** FRED marks it "Copyrighted: Citation Required". The Bank of England licenses the data under the Open Government Licence v3.0, with the statement "SONIA and/or SONIA Compounded Index data licensed under the Open Government Licence v3.0 and copyright the Governor and Company of the Bank of England" |
| `IRSTCI01JPM156N.csv` | Overnight call money rate, Japan, monthly, from July 1985 | **Third party:** Organisation for Economic Co-operation and Development (OECD) | **Not public domain.** FRED marks it "Copyrighted: Citation Required" |

The terms are those shown on the series' FRED pages and, for the Penn World Table, on
[its own site](https://www.rug.nl/ggdc/productivity/pwt/).

FRED's [legal notices](https://fred.stlouisfed.org/legal/) apply on top of the terms of each
series. They say that users may not store, cache or archive FRED content, or pass stored copies
to others, without the Bank's written consent. That is why the files are not distributed with
the code.

This product uses the FRED® API but is not endorsed or certified by the Federal Reserve Bank of
St. Louis.

## `spf/`

Forecasts and first-release data of the Federal Reserve Bank of Philadelphia. The files are not
in the repository, and `build.jl --download` does not fetch them: you make them from the Bank's
workbooks. Without them `build.jl` leaves out the three figures that use them. The figures in the
book use files made from the workbooks as downloaded on 27 December 2026.

| File | Content |
| --- | --- |
| `spf_median_forecasts.csv` | Median forecasts of the Survey of Professional Forecasters. Quarterly, surveys of 1968Q4 to 2026Q4 |
| `first_release_growth.csv` | First-release growth of real GDP and of consumer prices. Quarterly, 1965Q4 (CPI: 1998Q4) to 2026Q3 |

### How to make the files

Download five workbooks into one folder, from these pages of the Bank:

| Workbook | Page |
| --- | --- |
| `medianLevel.xlsx`, `medianGrowth.xlsx` | [Median forecasts](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/median-forecasts) of the Survey of Professional Forecasters |
| `ROUTPUTQvQd.xlsx` | [Real output](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/routput), Real-Time Data Set for Macroeconomists |
| `pcpiMvMd.xlsx` | [Consumer price index](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/pcpi), the same data set |
| `pcpixMvMd.xlsx` | [Core consumer price index](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/pcpix), the same data set |

Then run, from the folder of `build.jl`:

```bash
python3 data/make_spf_files.py <folder with the workbooks>
```

The script needs Python 3 and nothing beyond its standard library. It writes the two files to
`data/spf/`, replacing files of the same names. A later download has more quarters and may revise
earlier values.

### What the script does

Both files are comma-separated, with `date` (the first day of the quarter, as `2020-04-01`) in the first
column. Lines that start with `#` are comments, a value that is not available is an empty field, and
all values are in percent a year, rounded to four decimals.

**`spf_median_forecasts.csv`** copies columns of the two workbooks of median forecasts.
`date` is the quarter of the survey.

| Column of the file | Workbook | Sheet | Column of the sheet |
| --- | --- | --- | --- |
| `real_gdp_growth_next_quarter` | `medianGrowth.xlsx` | `RGDP` | `drgdp3` (real GNP before 1992) |
| `core_cpi_inflation_next_quarter` | `medianLevel.xlsx` | `CORECPI` | `CORECPI3` |
| `cpi_inflation_10_year` | `medianLevel.xlsx` | `CPI10` | `CPI10` |
| `cpi_inflation_5_year_5_year_forward` | `medianLevel.xlsx` | `CPI05YF05` | `CPI05YF05` |

**`first_release_growth.csv`** is computed from the vintages of the
[Real-Time Data Set for Macroeconomists](https://www.philadelphiafed.org/surveys-and-data/real-time-data-research/real-time-data-set-full-time-series-history).
Each row of these workbooks is a period of the data and each column a vintage.

| Column of the file | Workbook | Sheet | Growth rate |
| --- | --- | --- | --- |
| `real_gdp_growth` | `ROUTPUTQvQd.xlsx` (quarterly data; real GNP before the vintage of 1992Q1) | `ROUTPUT` | From the quarter before, annualised: 100[(Y_t/Y_{t-1})^4 - 1] |
| `core_cpi_inflation` | `pcpixMvMd.xlsx` (monthly data) | `pcpix` | The same, of the quarterly average of the index |
| `cpi_inflation_year_on_year` | `pcpiMvMd.xlsx` (monthly data) | `pcpi` | Of the quarterly average of the index from the same quarter of the year before: 100(P_t/P_{t-4} - 1) |

For each quarter t, take the first vintage that contains the whole quarter (all three months of a
monthly series), and take both terms of the ratio from that vintage. Leave the value empty if this
is the first vintage in the workbook, because the first release cannot then be told from a later
one. The CPI for October 2025 was not published, so the rates that need 2025Q4 are missing.

### Terms

The Bank's [terms of use](https://www.philadelphiafed.org/about-us/privacy-notice) say that the
content of its website "may be used for informational, educational, and research purposes only".
The same page also says: "Some of the content on this website may be copyrighted. Permission to use
such copyrighted material must be obtained from the owner." The terms do not mention redistribution. The licence of the code does not cover these files.

## `other/`

Data that are not on FRED and may be redistributed. They are in the repository.

| File | Content | Source |
| --- | --- | --- |
| `laubach_williams.csv` | Estimates of the US natural rate of interest, trend growth and the output gap from the Laubach-Williams model, one-sided and two-sided, and two inputs of the model: the policy rate and expected inflation. Quarterly, 1961Q1 to 2026Q3 | Federal Reserve Bank of New York, [*Measuring the Natural Rate of Interest*](https://www.newyorkfed.org/research/policy/rstar) |
| `primary_dealer_repos.csv` | Repurchase agreements of the primary dealers, overnight and term, amounts outstanding. Weekly, 28 January 1998 to 31 December 2008 | Federal Reserve Bank of New York, [Primary Dealer Statistics](https://www.newyorkfed.org/markets/counterparties/primary-dealers-statistics) |
| `lehman_balance_sheet_2007.csv` | Balance sheet of Lehman Brothers, 30 November 2007 | Lehman Brothers Holdings Inc., [Form 10-Q](https://www.sec.gov/Archives/edgar/data/806085/000110465908045115/a08-18147_110q.htm) for the quarter ended 31 May 2008, US Securities and Exchange Commission (SEC) |
| `bear_stearns_liquidity_2008.csv` | Liquidity pool of Bear Stearns, daily, 22 February to 13 March 2008 | Table in the [letter](https://www.sec.gov/news/press/2008/2008-48.htm) of the Chairman of the SEC to the Basel Committee, 20 March 2008 |

### `laubach_williams.csv`

**Terms.** © 2026 Federal Reserve Bank of New York. Content from the New York Fed subject to the
[Terms of Use](https://www.newyorkfed.org/privacy/termsofuse.html) at newyorkfed.org. They allow
anyone to copy, distribute and modify the content, on conditions: keep the source and the names of
the authors, mark modifications, do not suggest that the New York Fed endorses your use, and pass
the content on under the same terms. The MIT licence of the code does not cover this file.

**What was changed.** The file holds eight columns of the workbook
`Laubach_Williams_current_estimates.xlsx`, downloaded on 25 December 2026 (estimates based on data
available on November 25, 2026). The numbers are unchanged; the column names are new.

| Column | Sheet | Column in the sheet |
| --- | --- | --- |
| `rstar_one_sided`, `trend_growth_one_sided`, `output_gap_one_sided` | `data`, one-sided estimates | `rstar`, `g`, `Output gap` |
| `rstar_two_sided`, `trend_growth_two_sided`, `output_gap_two_sided` | `data`, two-sided estimates | `rstar`, `g`, `Output gap` |
| `policy_rate`, `expected_inflation` | `input data` | `interest`, `inflation.expectations` |

The chapter also states the average standard error of the two-sided natural rate, 1.2355 percentage
points, from the sheet `parameters` (cell B17). Up to 1964Q4 the policy rate is the discount rate of
the New York Fed, and from 1965Q1 the federal funds rate, both at a compounded annual rate.

The New York Fed publishes new estimates every quarter, and they revise the whole history. To
update the file, copy these columns from the new workbook.

The model is that of Laubach and Williams (2003), "Measuring the Natural Rate of Interest",
*Review of Economics and Statistics* 85(4), 1063–1070, adjusted for the COVID-19 pandemic as in
Holston, Laubach and Williams (2023), "Measuring the Natural Rate of Interest after COVID-19",
Federal Reserve Bank of New York Staff Reports 1063.

### `primary_dealer_repos.csv`

© 2026 Federal Reserve Bank of New York. Content from the New York Fed subject to the
[Terms of Use](https://www.newyorkfed.org/privacy/termsofuse.html) at newyorkfed.org, which also
cover data taken from its API. The conditions are those listed for `laubach_williams.csv`. The file
joins two pairs of series, downloaded on 25 December 2026: `PDFRPOC` (overnight and continuing) and
`PDFRPTA` (term) to June 2001, and `PDFMRPOC` and `PDFMRPTA` from July 2001, when the reporting form
(FR 2004) changed. The numbers are unchanged.

### `lehman_balance_sheet_2007.csv` and `bear_stearns_liquidity_2008.csv`

Numbers copied from public documents of the SEC's website. In the Lehman file, the column `group`
is ours: it puts the items of the balance sheet into the categories of the figure.
