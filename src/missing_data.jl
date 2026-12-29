# What the loaders throw when a data file that is not in the repository is not there.

"""
    MissingData

The exceptions for data that have to be downloaded or made before something can be built.
`build.jl` leaves out what needs them. A subtype defines `missing_item`, which names what is
missing, and `data_help`, which says how to get it.
"""
abstract type MissingData <: Exception end

"What `require_file` throws. `file` is the path from the folder of `build.jl`."
struct MissingFile <: MissingData
    file::String
    help::String
end

missing_item(exception::MissingFile) = "file $(exception.file)"
data_help(exception::MissingFile) = exception.help

Base.showerror(io::IO, exception::MissingFile) =
    print(io, "The file $(exception.file) is not there.\n$(exception.help)")

"""
    require_file(path, help) -> path

Return `path` if there is such a file, and throw `MissingFile` otherwise. `help` says how to
get the file.
"""
require_file(path, help) =
    isfile(path) ? path : throw(MissingFile(relpath(path, joinpath(@__DIR__, "..")), help))
