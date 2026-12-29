# Impulse responses of the federal funds rate, real GDP, the GDP deflator and M2 to a
# contractionary monetary policy shock of one standard deviation, from the VAR of Christiano,
# Eichenbaum and Evans (1999). Quarterly, 1965Q3 to 1995Q2, four lags. The funds rate is in
# percentage points and the other responses are in percent, with 95 percent bootstrap bands.
# As in the paper, the response of M2 comes from the VAR with M2, and the others from that with M1.
# Used in the chapter on the monetary DSGE model. Data: FRED series GDPC1, GDPDEF, PPICRM,
# FEDFUNDS, BOGNONBR, EXTENDNS, TRARR, M1SL and M2SL.

include("christiano_eichenbaum_evans.jl")

function build_figure()
    with_M1 = monetary_policy_responses("M1SL")
    with_M2 = monetary_policy_responses("M2SL")
    function panel(title, irfs, name)
        variable = findfirst(==(name), ORDER)
        return (; title, path = irfs.estimate[:, variable], lower = irfs.lower[:, variable],
                upper = irfs.upper[:, variable])
    end
    return response_grid([panel("Federal funds rate", with_M1, :funds_rate),
                          panel("GDP", with_M1, :gdp),
                          panel("GDP deflator", with_M1, :deflator),
                          panel("M2", with_M2, :money)]; ylabels = ["Percent", "Percent"])
end
