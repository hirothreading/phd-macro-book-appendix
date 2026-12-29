# The VAR of Fuhrer and Moore in inflation, the Treasury bill rate and the output gap.

include("../var/autocorrelations.jl")
using BookCode, DataFrames, Dates

const FIRST_QUARTER = Date(1965, 1, 1)
const LAST_QUARTER = Date(1990, 10, 1)
const FIRST_TREND_QUARTER = Date(1959, 1, 1)

"The variables in the order of the VAR, and the number of lags of each."
const LAGS = (inflation = 4, bill_rate = 3, output_gap = 4)

"""
    fuhrer_moore_data() -> Matrix

Quarterly data in the order of `LAGS`, in percent. Inflation is 400 times the log change of the
deflator of non-farm business output. The output gap is 100 times the deviation of the log of non-farm
business output per person from a linear trend, fitted from `FIRST_TREND_QUARTER` on. The first
rows are the quarters before `FIRST_QUARTER` that serve as lags.
"""
function fuhrer_moore_data()
    data = load_fred(:output => "OUTNFB", :price => "IPDNBS", :population => "B230RC0Q173SBEA";
                     last_date = LAST_QUARTER)
    data.inflation = [missing; 400 * diff(log.(data.price))]
    filter!(:date => >=(FIRST_TREND_QUARTER), data)
    data.output_gap = 100 * loglinear_trend(data.output ./ data.population).cycle
    bill_rate = rename!(quarterly_average(load_fred("TB3MS")), :value => :bill_rate)
    data = innerjoin(data, bill_rate; on = :date)
    filter!(:date => >=(FIRST_QUARTER - Month(3 * maximum(LAGS))), data)
    return Matrix{Float64}(data[:, collect(keys(LAGS))])
end

estimate_fuhrer_moore() = estimate_var(fuhrer_moore_data(); lags = collect(LAGS))
