# The federal funds rate and the rates that the rule of Taylor (1993) prescribes with headline
# and with core CPI inflation, quarterly, 1987Q3 to 2011Q2, with NBER recessions shaded.
# Used in the chapter on financial crises. Data: FRED series FEDFUNDS (Federal Reserve Board),
# CPIAUCSL and CPILFESL (Bureau of Labor Statistics), GDPC1 (Bureau of Economic Analysis), GDPPOT
# (Congressional Budget Office) and USREC.

include("taylor_rule.jl")

const FIRST_DATE = Date(1987, 7, 1)
const LAST_DATE = Date(2011, 6, 30)

build_figure() = plot_taylor_rule(FIRST_DATE, LAST_DATE; xticks = 1988:4:2008)
