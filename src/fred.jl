# Download FRED series into data/fred/, and read them back from there.

const FRED_CACHE = joinpath(@__DIR__, "..", "data", "fred")
const FRED_API_URL = "https://api.stlouisfed.org/fred"

const DOWNLOAD_HELP = """
    To download the data, get a free API key from FRED
    (https://fred.stlouisfed.org/docs/api/api_key.html), then run in the folder of build.jl:
      export FRED_API_KEY="your key"
      julia --project=. build.jl --download"""

fred_file(series_id) = joinpath(FRED_CACHE, "$series_id.csv")

"What `load_fred` throws if a series is not in `data/fred/`."
struct MissingSeries <: MissingData
    series_id::String
end

missing_item(exception::MissingSeries) = "FRED series $(exception.series_id)"
data_help(::MissingSeries) = DOWNLOAD_HELP

Base.showerror(io::IO, exception::MissingSeries) =
    print(io, "The FRED series $(exception.series_id) is not in data/fred/.\n$DOWNLOAD_HELP")

"""
    download_fred(series_id)

Download every observation of a FRED series, at its own frequency, and write it to
`data/fred/<series_id>.csv`. Lines starting with `#` at the top of the file record the
title, units, frequency, seasonal adjustment and download date.

The API key is read from the environment variable `FRED_API_KEY`.
"""
function download_fred(series_id::AbstractString)
    series = only(fred_request("series", series_id).seriess)
    observations = fred_request("series/observations", series_id).observations

    mkpath(FRED_CACHE)
    open(fred_file(series_id), "w") do io
        println(io, "# Series: ", series_id)
        println(io, "# Title: ", series.title)
        println(io, "# Units: ", series.units)
        println(io, "# Frequency: ", series.frequency)
        println(io, "# Seasonal adjustment: ", series.seasonal_adjustment)
        println(io, "# Source: https://fred.stlouisfed.org/series/", series_id)
        println(io, "# Downloaded: ", today())
        println(io, "date,value")
        for observation in observations
            value = observation.value == "." ? "" : observation.value  # FRED marks gaps with "."
            println(io, observation.date, ",", value)
        end
    end
    return fred_file(series_id)
end

"The API key from the environment variable `FRED_API_KEY`. Fails if it is not set."
function fred_api_key()
    key = get(ENV, "FRED_API_KEY", "")
    isempty(key) && error("The environment variable FRED_API_KEY is not set.\n$DOWNLOAD_HELP")
    return key
end

function fred_request(endpoint, series_id)
    url = "$FRED_API_URL/$endpoint?series_id=$series_id&file_type=json&api_key=$(fred_api_key())"
    body = IOBuffer()
    response = Downloads.request(url; output = body, throw = false)

    # The messages leave out the address, because it contains the key.
    response isa Downloads.RequestError &&
        error("Could not reach FRED for series $series_id (is there an internet connection?).")
    response.status == 200 ||
        error("FRED refused the request for series $series_id (HTTP status $(response.status)). " *
              "Check the series ID and the key.")
    return JSON3.read(take!(body))
end

"""
    load_fred(series_id; first_date, last_date) -> DataFrame

Read a cached FRED series. The result has the columns `date` and `value`. FRED dates an
observation by the first day of its period, so 1950Q1 is 1950-01-01.

This function never downloads. It fails if the series is not in `data/fred/`.
"""
function load_fred(series_id::AbstractString;
                   first_date::Date = typemin(Date), last_date::Date = typemax(Date))
    isfile(fred_file(series_id)) || throw(MissingSeries(series_id))

    data = CSV.read(fred_file(series_id), DataFrame; comment = "#",
                    types = Dict(:date => Date, :value => Float64))
    filter!(:date => date -> first_date <= date <= last_date, data)
    return disallowmissing(data; error = false)
end

"""
    load_fred(name => series_id, ...; first_date, last_date) -> DataFrame

Read several cached series of the same frequency into one table, with a `date` column and
one column per series. Only dates that all series have are kept.

```julia
load_fred(:gdp => "GDPC1", :consumption => "PCECC96"; first_date = Date(1950, 1, 1))
```
"""
function load_fred(series::Pair{Symbol,String}...; kwargs...)
    tables = [rename!(load_fred(id; kwargs...), :value => name) for (name, id) in series]
    return reduce((left, right) -> innerjoin(left, right; on = :date), tables)
end

"""
    quarterly_average(monthly) -> DataFrame

Turn a monthly series, as returned by `load_fred`, into a quarterly one: the mean of the
three months of each quarter, dated by the first day of the quarter. Quarters without a value
for all three months are left out.
"""
function quarterly_average(monthly::DataFrame)
    observed = dropmissing(monthly)
    quarters = groupby(transform(observed, :date => ByRow(firstdayofquarter) => :date), :date)
    complete = filter(quarter -> nrow(quarter) == 3, quarters)
    return combine(complete, :value => (months -> sum(months) / 3) => :value)
end
