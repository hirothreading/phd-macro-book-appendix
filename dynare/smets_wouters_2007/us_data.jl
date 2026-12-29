# Build the seven series on which the model of Smets and Wouters (2007) is estimated, from the
# FRED files in data/fred/, and write them to data/us_data.csv for Dynare.
# Run from the folder of build.jl:
#     julia --project=. dynare/smets_wouters_2007/us_data.jl
#
# The construction follows the data appendix of the paper. The columns have the names of the
# measurement equation of the model. All are in percent, per quarter.

using BookCode, CSV, DataFrames, Dates

const FIRST_QUARTER = Date(1966, 1, 1)
const LAST_QUARTER = Date(2004, 10, 1)

"The seven observed series, one row per quarter from 1966Q1 to 2004Q4."
function us_data()
    quarterly = load_fred(:gdp => "GDPC1",                # real GDP
                          :deflator => "GDPDEF",          # GDP deflator
                          :consumption => "PCEC",         # nominal consumption
                          :investment => "FPI",           # nominal fixed private investment
                          :compensation => "COMPNFB",     # hourly compensation, non-farm business
                          :average_hours => "PRS85006023")    # average weekly hours, the same
    for (name, series_id) in [:employment => "CE16OV", :population => "CNP16OV",
                              :funds_rate => "FEDFUNDS"]
        series = rename!(quarterly_average(load_fred(series_id)), :value => name)
        quarterly = innerjoin(quarterly, series; on = :date)
    end
    # One quarter more at the start, for the growth rates.
    filter!(:date => date -> FIRST_QUARTER - Month(3) <= date <= LAST_QUARTER, quarterly)
    (; date, gdp, deflator, consumption, investment, compensation, average_hours, employment,
       population, funds_rate) = quarterly

    growth(level) = [missing; 100 * diff(log.(level))]
    log_hours = 100 * log.(average_hours .* employment ./ population)
    data = DataFrame(
        date = date,
        dlGDP = growth(gdp ./ population),
        dlCONS = growth(consumption ./ deflator ./ population),
        dlINV = growth(investment ./ deflator ./ population),
        dlWAG = growth(compensation ./ deflator),
        lHOURS = log_hours,
        dlP = growth(deflator),
        FEDFUNDS = funds_rate / 4)
    data = disallowmissing!(data[2:end, :])
    # The level of an index means nothing, so hours are measured from their sample mean.
    data.lHOURS .-= sum(data.lHOURS) / nrow(data)
    return data
end

function write_us_data()
    folder = mkpath(joinpath(@__DIR__, "data"))
    return CSV.write(joinpath(folder, "us_data.csv"), select(us_data(), Not(:date)))
end

abspath(PROGRAM_FILE) == @__FILE__() && println("Wrote ", relpath(write_us_data()))
