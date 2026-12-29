# Solve the models of this folder with DSGE.jl and write their results. Run from this folder:
#
#     julia --project=. run.jl                 every model
#     julia --project=. run.jl rbc_baseline    one model (or several)
#     julia --project=. run.jl --check         solve, and compare with the saved files
#
# Each model has a folder with a file model.jl, whose function results() returns the files of
# the model's results/ folder as pairs of a file name and a table. --check writes nothing: it
# says by how much each table differs from the saved file, and fails if a difference is larger
# than the tolerance below.

using CSV, DataFrames

const TOLERANCE = 1e-9

model_names() = sort(filter(name -> isfile(joinpath(@__DIR__, name, "model.jl")), readdir(@__DIR__)))

"The results of a model. Each model is loaded in a module of its own, so that names do not clash."
function solve_model(name)
    scope = Module(Symbol(name))
    Core.eval(scope, :(include(file) = Base.include($scope, file)))
    Base.include(scope, joinpath(@__DIR__, name, "model.jl"))
    return Base.@invokelatest scope.results()
end

"""
The largest difference between the numbers of two tables, relative to the largest number of the
saved one. It is infinite if the tables differ in shape, in the names of the columns or in a
column of text.
"""
function difference(table, saved)
    names(table) == names(saved) && nrow(table) == nrow(saved) || return Inf
    numeric = [name for name in names(saved) if eltype(saved[!, name]) <: Real]
    all(string.(table[!, name]) == string.(saved[!, name]) for name in setdiff(names(saved), numeric)) ||
        return Inf
    new, old = Matrix{Float64}(table[:, numeric]), Matrix{Float64}(saved[:, numeric])
    return maximum(abs, new - old) / max(maximum(abs, old), 1.0)
end

function main(arguments)
    check = "--check" in arguments
    chosen = filter(!startswith("--"), arguments)
    unknown = setdiff(chosen, model_names())
    isempty(unknown) || error("No such model: $(join(unknown, ", ")). There are: $(join(model_names(), ", ")).")
    failures = 0
    for name in (isempty(chosen) ? model_names() : chosen)
        folder = mkpath(joinpath(@__DIR__, name, "results"))
        for (file, table) in solve_model(name)
            path = joinpath(folder, file)
            if !check
                CSV.write(path, table)
                println("wrote  $name/results/$file")
            elseif !isfile(path)
                failures += 1
                println("MISSING  $name/results/$file")
            else
                gap = difference(table, CSV.read(path, DataFrame))
                failures += gap > TOLERANCE
                println(gap > TOLERANCE ? "DIFFERS  " : "same  ", "$name/results/$file  ($gap)")
            end
        end
    end
    failures == 0 || error("$failures files are missing or differ from the solution.")
end

main(ARGS)
