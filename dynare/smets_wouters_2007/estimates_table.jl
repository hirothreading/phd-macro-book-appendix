# What the two tables of priors and estimates share: the priors and the estimates of the paper
# (published_estimates.csv) beside our own (results/posterior.csv).

using CSV, DataFrames, Printf

two_decimals(x) = replace(@sprintf("%.2f", x), "-" => "\$-\$")

"""
    estimates_table(symbols) -> String

The LaTeX `tabular` for some of the estimated parameters. `symbols` is a list of pairs of a
parameter's name in the CSV files and its symbol. The table uses `\\hline` only, so it needs no
LaTeX package.
"""
function estimates_table(symbols)
    published = CSV.read(joinpath(@__DIR__, "published_estimates.csv"), DataFrame)
    posterior = CSV.read(joinpath(@__DIR__, "results", "posterior.csv"), DataFrame)
    row_of(estimates, name) = only(eachrow(filter(:parameter => ==(name), estimates)))
    rows = map(symbols) do (name, symbol)
        paper, ours = row_of(published, name), row_of(posterior, name)
        numbers = [paper.prior_mean, paper.prior_sd, paper.mode, paper.mean, ours.mode, ours.mean]
        interval = two_decimals(ours.p05) * " to " * two_decimals(ours.p95)
        cells = ["\$$symbol\$"; uppercasefirst(paper.prior); two_decimals.(numbers); interval]
        return join(cells, " & ") * "\\\\"
    end
    return """
    \\begin{tabular}{llccccccc}
    \\hline
     & \\multicolumn{3}{c}{Prior} & \\multicolumn{2}{c}{Paper} & \\multicolumn{3}{c}{Our estimates}\\\\
     & Distribution & Mean & St. dev. & Mode & Mean & Mode & Mean & 5 to 95 percent\\\\
    \\hline
    $(join(rows, "\n"))
    \\hline
    \\end{tabular}
    """
end
