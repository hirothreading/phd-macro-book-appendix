# The federal funds rate and the rates that the rule of Taylor (1993) prescribes with headline
# and with core CPI inflation, quarterly, 2000Q4 to 2006Q2, with NBER recessions shaded: a
# closer look at the years before the financial crisis in us_taylor_rule_funds_rate.
# Used in the chapter on financial crises. Data: FRED series FEDFUNDS (Federal Reserve Board),
# CPIAUCSL and CPILFESL (Bureau of Labor Statistics), GDPC1 (Bureau of Economic Analysis), GDPPOT
# (Congressional Budget Office) and USREC.

include("taylor_rule.jl")

const FIRST_DATE = Date(2000, 10, 1)
const LAST_DATE = Date(2006, 6, 30)

build_figure() = plot_taylor_rule(FIRST_DATE, LAST_DATE; xticks = 2001:2006)
