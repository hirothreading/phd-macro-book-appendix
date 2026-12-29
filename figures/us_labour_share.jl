# The US labour share: labour compensation as a share of GDP at current national prices,
# annual, from 1950 to the last year in the Penn World Table (2023 in version 11.0), with NBER
# recessions shaded.
# Used in the introduction. Data: Penn World Table (Feenstra, Inklaar and Timmer, 2015), FRED
# series LABSHPUSA156NRUG, and FRED series USREC.

using BookCode, CairoMakie, Dates

function build_figure()
    data = load_fred("LABSHPUSA156NRUG")

    set_theme!(textbook_theme())
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel = "Labour share of GDP", xticks = 1950:10:2020)
    recession_bars!(ax, data.date, load_fred("USREC"); period = Year(1))
    lines!(ax, decimal_year.(data.date), data.value; color = :blue)
    return fig
end
