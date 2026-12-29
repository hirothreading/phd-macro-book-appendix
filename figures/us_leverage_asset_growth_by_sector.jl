# Growth of total assets against growth of leverage in four US sectors, quarterly, 1963Q1 to
# 2006Q4. Leverage is assets / (assets - liabilities), and growth is 100 times the change in the
# log from the quarter before.
# Follows figures 2.1 to 2.4 of Adrian and Shin, "Liquidity and Leverage" (Federal Reserve Bank of
# New York Staff Report 328, 2008; published in the Journal of Financial Intermediation 19(3), 2010),
# with current data. The sector of banks now includes savings
# institutions, which the Financial Accounts no longer show separately.
# Used in the chapter on financial crises. Data: Financial Accounts of the United States (Z.1),
# Board of Governors of the Federal Reserve System, from FRED.

using BookCode, CairoMakie, Dates

const FIRST_LEVEL = Date(1962, 10, 1)  # the first growth rate is that of 1963Q1
const LAST_LEVEL = Date(2006, 12, 31)

# Title of the panel, and the FRED series of total assets and total liabilities.
const SECTORS = [("Households", "TABSHNO", "TLBSHNO"),
                 ("Non-financial corporations", "TABSNNCB", "TLBSNNCB"),
                 ("Commercial banks and savings institutions", "BOGZ1FL764090005Q", "BOGZ1FL764190005Q"),
                 ("Security brokers and dealers", "BOGZ1FL664090005Q", "BOGZ1FL664190005Q")]

leverage(assets, liabilities) = assets / (assets - liabilities)
growth(x) = 100 * diff(log.(x))

function build_figure()
    set_theme!(textbook_theme())
    fig = Figure(size = (700, 580))
    for (panel, (title, assets_id, liabilities_id)) in enumerate(SECTORS)
        data = load_fred(:assets => assets_id, :liabilities => liabilities_id;
                         first_date = FIRST_LEVEL, last_date = LAST_LEVEL)
        row, column = fldmod1(panel, 2)
        ax = Axis(fig[row, column]; title, xlabel = "Leverage growth, percent a quarter",
                  ylabel = "Asset growth, percent a quarter")
        hlines!(ax, 0; color = :gray, linewidth = 0.8)
        vlines!(ax, 0; color = :gray, linewidth = 0.8)
        scatter!(ax, growth(leverage.(data.assets, data.liabilities)), growth(data.assets);
                 color = (:blue, 0.5), markersize = 7)
    end
    return fig
end
