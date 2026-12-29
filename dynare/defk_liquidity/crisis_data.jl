# US data for the financial crisis, 2008Q3 to 2012Q3, measured as in Del Negro, Eggertsson,
# Ferrero and Kiyotaki (2017). Consumption excludes durable goods, which count as investment, and
# output is consumption plus investment. Output, consumption, investment and the value of capital
# are percentage deviations from a linear trend in logs, estimated from 2000Q1 to 2012Q3, and are
# set to zero in 2008Q3.
# Data: FRED series, see registry.toml.

using BookCode, DataFrames, Dates

const TREND_START, CRISIS_START, SAMPLE_END = Date(2000, 1, 1), Date(2008, 7, 1), Date(2012, 7, 1)

"Output, consumption, investment, inflation and the federal funds rate, one row per quarter."
function crisis_macro_data()
    data = load_fred(:nondurables => "PCND", :services => "PCESV", :durables => "PCDG",
                     :fixed_and_inventories => "GPDI",
                     :nondurables_quantity => "DNDGRA3Q086SBEA",
                     :services_quantity => "DSERRA3Q086SBEA",
                     :durables_quantity => "DDURRA3Q086SBEA",
                     :fixed_and_inventories_quantity => "GPDIC1";
                     first_date = TREND_START, last_date = SAMPLE_END)
    consumption = [:nondurables, :services]
    investment = [:durables, :fixed_and_inventories]

    deflator = load_fred("GDPDEF"; first_date = CRISIS_START - Quarter(1), last_date = SAMPLE_END)
    funds_rate = quarterly_average(load_fred("FEDFUNDS"; first_date = CRISIS_START,
                                             last_date = SAMPLE_END + Month(2)))
    return DataFrame(
        output = deviation_from_trend(log_quantity(data, [consumption; investment]), data.date),
        consumption = deviation_from_trend(log_quantity(data, consumption), data.date),
        investment = deviation_from_trend(log_quantity(data, investment), data.date),
        inflation = 100 * ((deflator.value[2:end] ./ deflator.value[1:end-1]) .^ 4 .- 1),
        funds_rate = funds_rate.value)
end

"""
    crisis_value_of_capital() -> Vector

The nominal value of the capital of households, noncorporate and corporate business, net of the
claims of the federal government on them. The capital of corporations is valued at the market
value of their equity plus their other liabilities, less their financial assets.
"""
function crisis_value_of_capital()
    data = load_fred(:household_real_estate => "HNOREMV",
                     :nonprofit_equipment => "BOGZ1LM165015205Q",
                     :consumer_durables => "BOGZ1LM155111005Q",
                     :noncorporate_real_estate => "NNBREMV",
                     :noncorporate_equipment => "BOGZ1LM115015205Q",
                     :noncorporate_inventories => "BOGZ1LM115020005Q",
                     :corporate_equity => "NCBEILQ027S",
                     :corporate_liabilities => "TLBSNNCB",
                     :corporate_financial_assets => "TFAABSNNCB",
                     :government_loans => "FGTCMAHDNS",
                     :government_trade_receivables => "FGTRREQ027S";
                     first_date = TREND_START, last_date = SAMPLE_END)
    value = data.household_real_estate + data.nonprofit_equipment + data.consumer_durables +
            data.noncorporate_real_estate + data.noncorporate_equipment +
            data.noncorporate_inventories +
            data.corporate_equity + data.corporate_liabilities - data.corporate_financial_assets -
            data.government_loans - data.government_trade_receivables
    return deviation_from_trend(log.(value), data.date)
end

"""
    log_quantity(data, components) -> Vector

The log of the real quantity of several components together, up to a constant. Its growth is the
average growth of the components, weighted by their shares in nominal spending (a Törnqvist
index). Chained quantities cannot be added up.
"""
function log_quantity(data, components)
    spending = Matrix(data[:, components])
    shares = spending ./ sum(spending; dims = 2)
    growth = diff(log.(Matrix(data[:, Symbol.(components, :_quantity)])); dims = 1)
    average_shares = (shares[1:end-1, :] + shares[2:end, :]) / 2
    return cumsum([0; vec(sum(average_shares .* growth; dims = 2))])
end

"""
    deviation_from_trend(x, dates) -> Vector

Percentage deviations of the log series `x` from its linear trend, from 2008Q3, where they are
set to zero.
"""
function deviation_from_trend(x, dates)
    trend = [ones(length(x)) eachindex(x)]
    deviation = 100 * (x - trend * (trend \ x))
    start = only(findall(==(CRISIS_START), dates))
    return deviation[start:end] .- deviation[start]
end
