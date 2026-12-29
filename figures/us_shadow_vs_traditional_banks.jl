# Liabilities of shadow banks and of traditional banks in the US, trillions of dollars,
# quarterly, 1952Q1 to 2011Q3.
# Shadow bank liabilities follow the gross measure of Pozsar, Adrian, Ashcraft and Boesky
# ("Shadow Banking", Federal Reserve Bank of New York Staff Report 458): the sum of commercial
# paper, repurchase agreements, the liabilities of government-sponsored enterprises (GSEs), the
# mortgage pools that GSEs and agencies guarantee, the liabilities of issuers of asset-backed
# securities, and money market funds. The sum counts some funds twice, for example when a money
# market fund holds commercial paper. Two differences from the paper: repurchase agreements are
# those of security brokers and dealers, of any maturity (the paper has the overnight agreements of
# the primary dealers), and net securities lending is left out.
# Traditional banks are the private depository institutions: commercial banks, savings
# institutions and credit unions.
# Used in the chapter on financial crises. Data: Financial Accounts of the United States (Z.1),
# Board of Governors of the Federal Reserve System, from FRED.

using BookCode, CairoMakie, Dates

const FIRST_DATE = Date(1952, 1, 1)
const LAST_DATE = Date(2011, 9, 30)

function build_figure()
    data = load_fred(:commercial_paper => "BOGZ1FL893169105Q",
                     :broker_dealer_repos => "BOGZ1FL662151003Q",
                     :gse_liabilities => "BOGZ1FL404190005Q",
                     :mortgage_pools => "AGSEBMPTCMAHDFS",
                     :abs_issuers => "BOGZ1FL674190005Q",
                     :money_market_funds => "MMMFFAQ027S",
                     :traditional => "BOGZ1FL704190005Q";
                     first_date = FIRST_DATE, last_date = LAST_DATE)
    shadow = data.commercial_paper + data.broker_dealer_repos + data.gse_liabilities +
             data.mortgage_pools + data.abs_issuers + data.money_market_funds
    years = decimal_year.(data.date)

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Trillions of dollars", xticks = 1950:10:2010)
    lines!(ax, years, shadow / 1e6; color = :blue, label = "Shadow bank liabilities")
    lines!(ax, years, data.traditional / 1e6; color = :red, label = "Traditional bank liabilities")
    axislegend(ax; position = :lt)
    return fig
end
