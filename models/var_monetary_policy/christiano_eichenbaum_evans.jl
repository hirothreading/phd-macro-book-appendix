# The benchmark VAR of Christiano, Eichenbaum and Evans (1999), in which the federal funds rate
# is the instrument of monetary policy.

include("../var/var.jl")
include("../var/plots.jl")
using DataFrames, Dates

const FIRST_QUARTER = Date(1965, 7, 1)
const LAST_QUARTER = Date(1995, 4, 1)
const LAGS = 4
const PERIODS = 15

"The variables in the order of the VAR. The Fed sees the first three when it sets the funds rate."
const ORDER = [:gdp, :deflator, :commodity_inflation, :funds_rate, :nonborrowed_reserves,
               :total_reserves, :money]

quarterly(series_id, name) = rename!(quarterly_average(load_fred(series_id)), :value => name)
log_percent(series) = 100 * log.(series)

"""
    nonborrowed_reserves_plus_extended_credit() -> DataFrame

Quarterly, in billions of dollars. FRED's series of extended credit starts in May 1975. Before
that month extended credit counts as zero.
"""
function nonborrowed_reserves_plus_extended_credit()
    monthly = leftjoin(rename!(load_fred("BOGNONBR"), :value => :nonborrowed),
                       rename!(load_fred("EXTENDNS"), :value => :extended); on = :date)
    monthly.value = monthly.nonborrowed + coalesce.(monthly.extended, 0.0)
    return rename!(quarterly_average(sort!(monthly[:, [:date, :value]], :date)),
                   :value => :nonborrowed_reserves)
end

"""
    cee_data(money) -> Matrix

Quarterly data in the order of `ORDER`; `money` is the FRED series of the money stock. The funds
rate is in percent, commodity prices are 100 times their log change in the quarter, and the other
variables are 100 times their logs. The first `LAGS` rows are the quarters before `FIRST_QUARTER`.
"""
function cee_data(money)
    commodities = quarterly("PPICRM", :price)
    commodities.commodity_inflation = [missing; 100 * diff(log.(commodities.price))]
    data = innerjoin(load_fred(:gdp => "GDPC1", :deflator => "GDPDEF"), commodities,
                     quarterly("FEDFUNDS", :funds_rate), nonborrowed_reserves_plus_extended_credit(),
                     quarterly("TRARR", :total_reserves), quarterly(money, :money); on = :date)
    filter!(:date => date -> FIRST_QUARTER - Month(3 * LAGS) <= date <= LAST_QUARTER, data)
    for name in (:gdp, :deflator, :nonborrowed_reserves, :total_reserves, :money)
        data[!, name] = log_percent(data[!, name])
    end
    return Matrix{Float64}(data[:, ORDER])
end

"""
    monetary_policy_responses(money) -> (; estimate, lower, upper)

Responses of the variables in `ORDER` (columns) to a shock to the funds rate of one standard
deviation, with a 95 percent bootstrap band.
"""
function monetary_policy_responses(money)
    var, _ = VARmodel(cee_data(money), LAGS)
    shock = findfirst(==(:funds_rate), ORDER)
    estimate = responses(var, "short"; periods = PERIODS)[:, :, shock]
    draws = bootstrap_responses(var, "short"; periods = PERIODS)[:, :, shock, :]
    return (; estimate, percentile_band(draws)...)
end
