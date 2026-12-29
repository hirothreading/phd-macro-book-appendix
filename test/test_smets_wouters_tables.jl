# The tables of priors and estimates of the model of Smets and Wouters (2007) against the files
# they are made from, the priors of the .mod file against those of the paper, and the numbers that
# the book quotes from the variance decomposition and the decomposition of GDP growth.

module TestSmetsWoutersTables

using Test, CSV, DataFrames

const FOLDER = joinpath(@__DIR__, "..", "dynare", "smets_wouters_2007")
read_results(file) = CSV.read(joinpath(FOLDER, "results", file), DataFrame)

const PUBLISHED = CSV.read(joinpath(FOLDER, "published_estimates.csv"), DataFrame)
const POSTERIOR = read_results("posterior.csv")

module Structural
include("../dynare/smets_wouters_2007/sw_structural_parameters.jl")
end
module Shocks
include("../dynare/smets_wouters_2007/sw_shock_processes.jl")
end

"The rows of a table: the symbol, the prior distribution, and the eight numbers."
function printed_rows(table)
    rows = filter(startswith("\$"), split(table, "\n"))
    return map(rows) do row
        cells = split(replace(row, "\$-\$" => "-", "\\\\" => "", " to " => " & "), " & ")
        return (; symbol = cells[1], prior = cells[2], numbers = parse.(Float64, cells[3:end]))
    end
end

@testset "Smets and Wouters: tables of the estimates" begin
    parameters = [first.(Structural.SYMBOLS); first.(Shocks.SYMBOLS)]
    @test sort(parameters) == sort(POSTERIOR.parameter) == sort(PUBLISHED.parameter)

    for part in (Structural, Shocks)
        rows = printed_rows(part.build_table())
        @test length(rows) == length(part.SYMBOLS)
        for ((name, symbol), row) in zip(part.SYMBOLS, rows)
            paper = only(PUBLISHED[PUBLISHED.parameter .== name, :] |> eachrow)
            ours = only(POSTERIOR[POSTERIOR.parameter .== name, :] |> eachrow)
            @test row.symbol == "\$$symbol\$"
            @test lowercase(row.prior) == paper.prior
            @test row.numbers[1:4] == [paper.prior_mean, paper.prior_sd, paper.mode, paper.mean]
            @test row.numbers[5:8] ==
                  round.([ours.mode, ours.mean, ours.p05, ours.p95]; digits = 2)
        end
    end
end

@testset "Smets and Wouters: priors of the .mod file" begin
    mod_file = read(joinpath(FOLDER, "smets_wouters_2007.mod"), String)
    block = match(r"estimated_params;(.*?)\nend;"s, mod_file).captures[1]
    prior = r"^(?:stderr )?(\w+),\s*[-\d.]+,\s*(\w+)_pdf,\s*([\d.]+),\s*([\d.]+);"m
    priors = Dict(m[1] => (replace(m[2], "inv_" => "inverse "), parse(Float64, m[3]),
                           parse(Float64, m[4])) for m in eachmatch(prior, block))
    @test length(priors) == nrow(PUBLISHED)
    for row in eachrow(PUBLISHED)
        distribution, mean, sd = priors[row.parameter]
        @test distribution == row.prior
        # The paper cuts the third decimal: 0.375 is printed as 0.37.
        @test floor(100 * mean + 1e-9) / 100 ≈ row.prior_mean
        @test floor(100 * sd + 1e-9) / 100 ≈ row.prior_sd
    end
end

@testset "Smets and Wouters: numbers quoted from the decompositions" begin
    shares = read_results("variance_decomposition.csv")
    share(variable, horizon, shocks...) =
        sum(only(shares[shares.variable .== variable .&& shares.horizon .== horizon, shock])
            for shock in shocks)
    horizons = unique(shares.horizon)
    demand = ("eta_b", "eta_g", "eta_i")
    @test round(share("Y", 1, demand...)) == 77
    @test round(share("Y", 4, demand...)) == 56
    @test round(share("Y", 40, "eta_a", "eta_w")) == 73
    @test all(share("pi", h, "eta_p", "eta_w") > 86 for h in horizons)
    @test all(share("Y", h, "eta_r") < 10 for h in horizons)

    # The horizons between those of the file, from the responses.
    irfs = read_results("mode_irfs.csv")
    variance(h, shock) = sum(abs2, irfs[irfs.variable .== "Y" .&& irfs.shock .== shock .&&
                                        irfs.period .< h, :response])
    productivity_and_wages(h) = 100 * (variance(h, "eta_a") + variance(h, "eta_w")) /
                                sum(variance(h, shock) for shock in unique(irfs.shock))
    @test productivity_and_wages(4) ≈ share("Y", 4, "eta_a", "eta_w") atol = 1e-6
    @test round(productivity_and_wages(8)) == 41
    @test findfirst(h -> productivity_and_wages(h) > 50, 1:20) == 12

    # Contributions to growth from fourth quarter to fourth quarter.
    quarterly = read_results("gdp_growth_decomposition.csv")
    annual = combine(groupby(quarterly, :year), names(quarterly, r"^eta_") .=> sum;
                     renamecols = false)
    groups = (productivity = annual.eta_a, demand = annual.eta_b + annual.eta_g + annual.eta_i,
              policy = annual.eta_r, markups = annual.eta_p + annual.eta_w)
    lowest(year) = argmin(map(group -> only(group[annual.year .== year]), groups))
    @test lowest(1974) == :markups
    @test all(lowest(year) == :demand for year in (1970, 1982, 1990, 2001))
    @test sort(annual.year[sortperm(groups.policy)[1:2]]) == [1980, 1981]
end

end
