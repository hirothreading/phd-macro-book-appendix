# Total assets of the Federal Reserve, the European Central Bank (the Eurosystem), the Bank of
# England and the Bank of Japan, percent of annual nominal GDP, monthly, January 2007 to December
# 2015. Assets are those at the end of the month, or on the last reporting day in it, and GDP is
# that of the quarter, at an annual rate. FRED's series for the Bank of England ends in September
# 2014.
# Used in the chapter on financial crises. Data: the four central banks and the statistical
# agencies, from FRED.

using BookCode, CairoMakie, DataFrames, Dates

const FIRST_DATE = Date(2007, 1, 1)
const LAST_DATE = Date(2015, 12, 31)

# FRED series of assets and GDP, and the factor that turns their ratio into percent of annual GDP:
#   Federal Reserve    millions of dollars / billions of dollars at an annual rate
#   ECB                millions of euros / millions of euros a quarter
#   Bank of England    millions of pounds / millions of pounds a quarter
#   Bank of Japan      hundreds of millions of yen / billions of yen at an annual rate
const CENTRAL_BANKS = [
    (name = "Bank of Japan", assets = "JPNASSETS", gdp = "JPNNGDP", factor = 100 / 10, colour = :purple),
    (name = "ECB", assets = "ECBASSETSW", gdp = "EUNNGDP", factor = 100 / 4, colour = :blue),
    (name = "Federal Reserve", assets = "WALCL", gdp = "GDP", factor = 100 / 1000, colour = :green),
    (name = "Bank of England", assets = "UKASSETS", gdp = "UKNGDP", factor = 100 / 4, colour = :red),
]

"The last observation in each month, dated by the first day of the month."
function end_of_month(data)
    months = groupby(transform(data, :date => ByRow(firstdayofmonth) => :date), :date)
    return combine(months, :value => last => :value)
end

"Assets as a percentage of annual GDP, monthly, with the columns `date` and `ratio`."
function assets_to_gdp(bank)
    assets = end_of_month(load_fred(bank.assets; first_date = FIRST_DATE, last_date = LAST_DATE))
    assets.quarter = firstdayofquarter.(assets.date)
    gdp = rename!(load_fred(bank.gdp), :date => :quarter, :value => :gdp)
    data = sort!(innerjoin(assets, gdp; on = :quarter), :date)
    data.ratio = bank.factor * data.value ./ data.gdp
    return data
end

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Percent of GDP", xticks = 2007:2016,
              yticks = 0:10:70)
    for bank in CENTRAL_BANKS
        data = assets_to_gdp(bank)
        lines!(ax, decimal_year.(data.date), data.ratio; color = bank.colour, label = bank.name)
    end
    ylims!(ax, 0, nothing)
    axislegend(ax; position = :lt)
    return fig
end
