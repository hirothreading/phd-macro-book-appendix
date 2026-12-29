# Build the figures and tables listed in registry.toml. Run with --help for the options.

import TOML
using BookCode
using BookCode: MissingData, data_help, fred_api_key, missing_item

const HELP = """
Usage: julia --project=. build.jl [option] [target ...]

A target is an ID (us_gdp_hp_deviations) or a chapter (ch01). Without a target, everything
in registry.toml is meant.

  (no option)   build the targets into output/
  --list        list the targets
  --download    download the FRED series that the targets use into data/fred/, replacing
                the cached files (needs FRED_API_KEY)
  --help        show this message

What needs data that are not there is left out; data/README.md says how to get them.
"""

const REGISTRY = TOML.parsefile(joinpath(@__DIR__, "registry.toml"))

# What a script has to define, by the kind of its registry entry.
const BUILD_FUNCTIONS = Dict("figure" => "build_figure", "table" => "build_table")
const SCRIPT_FOLDERS = ["figures", "models", "dynare"]

"""
    check_registry()

Stop unless every registry entry is complete and has its script, and every script that
builds a figure or a table has its registry entry.
"""
function check_registry()
    problems = String[]
    for (id, entry) in REGISTRY
        absent = [field for field in ("kind", "script", "chapter", "label", "source")
                  if !haskey(entry, field)]
        if !isempty(absent)
            push!(problems, "$id: the entry has no $(join(absent, ", "))")
        elseif !haskey(BUILD_FUNCTIONS, entry["kind"])
            push!(problems, "$id: kind is \"$(entry["kind"])\", not \"figure\" or \"table\"")
        elseif basename(entry["script"]) != "$id.jl"
            push!(problems, "$id: the script should be called $id.jl, not $(entry["script"])")
        elseif !isfile(joinpath(@__DIR__, entry["script"]))
            push!(problems, "$id: there is no script $(entry["script"])")
        elseif !defines(joinpath(@__DIR__, entry["script"]), BUILD_FUNCTIONS[entry["kind"]])
            push!(problems, "$id: the script does not define $(BUILD_FUNCTIONS[entry["kind"]])()")
        end
    end

    registered = [get(entry, "script", "") for entry in values(REGISTRY)]
    for script in output_scripts()
        script in registered || push!(problems, "$script is not in registry.toml")
    end

    isempty(problems) || error("registry.toml and the scripts do not match:\n  " *
                               join(sort(problems), "\n  "))
end

defines(path, name) = occursin(Regex("^(function )?$name\\(", "m"), read(path, String))

"The scripts that define `build_figure()` or `build_table()`, as paths from this folder."
function output_scripts()
    scripts = String[]
    for folder in filter(isdir, joinpath.(@__DIR__, SCRIPT_FOLDERS))
        for (root, _, files) in walkdir(folder), file in filter(endswith(".jl"), files)
            path = joinpath(root, file)
            any(name -> defines(path, name), values(BUILD_FUNCTIONS)) &&
                push!(scripts, replace(relpath(path, @__DIR__), '\\' => '/'))
        end
    end
    return scripts
end

"The IDs that the targets stand for, ordered by chapter and name."
function select(targets)
    ids = sort(collect(keys(REGISTRY)); by = id -> (REGISTRY[id]["chapter"], id))
    isempty(targets) && return ids
    for target in targets
        any(id -> target in (id, REGISTRY[id]["chapter"]), ids) ||
            error("\"$target\" is not an ID or a chapter in registry.toml. Use --list to see them.")
    end
    return filter(id -> id in targets || REGISTRY[id]["chapter"] in targets, ids)
end

"""
Run one script in a module of its own, so that names in different scripts do not clash.
The module gets an `include`, so that a figure script can load its model with
`include("model.jl")`.
"""
function build(id)
    entry = REGISTRY[id]
    script = Module(Symbol(id))
    Core.eval(script, :(include(path) = Base.include($script, path)))
    Base.include(script, joinpath(@__DIR__, entry["script"]))
    output = Core.eval(script, Expr(:call, Symbol(BUILD_FUNCTIONS[entry["kind"]])))
    return entry["kind"] == "figure" ? save_figure(output, id) : save_table(output, id)
end

function build_all(ids)
    failed, without_data, helps = String[], String[], String[]
    for id in ids
        try
            println("Built ", relpath(build(id)))
        catch exception
            if exception isa MissingData
                push!(without_data, id)
                push!(helps, data_help(exception))
                println("Left out $id: no $(missing_item(exception))")
                continue
            end
            push!(failed, id)
            @error "Could not build $id" exception = (exception, catch_backtrace())
        end
    end
    problems = String[]
    isempty(failed) ||
        push!(problems, "$(length(failed)) of $(length(ids)) failed: $(join(failed, ", "))")
    isempty(without_data) ||
        push!(problems, "$(length(without_data)) of $(length(ids)) not built, because data are " *
                        "missing (listed above).\n$(join(unique(helps), "\n"))")
    isempty(problems) || error(join(problems, "\n"))
end

function download(ids)
    fred_api_key()      # without a key, stop here and not once per series
    failed = String[]
    for series_id in sort(unique(reduce(vcat, get(REGISTRY[id], "fred", String[]) for id in ids)))
        try
            println("Downloaded ", relpath(download_fred(series_id)))
        catch exception
            exception isa ErrorException || rethrow()
            push!(failed, series_id)
            println(stderr, exception.msg)
        end
        sleep(1)        # a series takes two requests, and FRED allows 120 a minute
    end
    isempty(failed) || error("$(length(failed)) series not downloaded: $(join(failed, ", "))")
end

function list(ids)
    for id in ids
        println(rpad(REGISTRY[id]["chapter"], 6), rpad(REGISTRY[id]["kind"], 8), id)
    end
end

function main(arguments)
    options = filter(startswith("-"), arguments)
    targets = filter(!startswith("-"), arguments)
    if "--help" in options
        print(HELP)
        return
    end
    options in ([], ["--list"], ["--download"]) || error("Unknown options: $(join(options, " ")).\n$HELP")

    check_registry()
    ids = select(targets)
    if options == ["--list"]
        list(ids)
    elseif options == ["--download"]
        download(ids)
    else
        build_all(ids)
    end
end

try
    main(ARGS)
catch exception
    exception isa ErrorException || rethrow()
    println(stderr, "Error: ", exception.msg)
    exit(1)
end
