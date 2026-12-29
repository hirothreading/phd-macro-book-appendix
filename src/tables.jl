# Write tables that the book reads with \input.

const TABLE_OUTPUT = joinpath(@__DIR__, "..", "output", "tables")

"""
    latex_tabular(header, rows; align) -> String

A LaTeX `tabular` with booktabs rules. `header` is a list of column titles and `rows` a list
of rows. Cells are written as they are, so round numbers and escape LaTeX characters first.
`align` is the column specification: by default the first column is left-aligned and the
others are centred.

```julia
latex_tabular(["Variable", "Std. dev."], [["Output", "1.72"], ["Hours", "1.59"]])
```
"""
function latex_tabular(header, rows; align = "l" * "c"^(length(header) - 1))
    all(row -> length(row) == length(header), rows) ||
        error("Every row needs $(length(header)) cells, like the header.")
    table_row(cells) = "    " * join(cells, " & ") * " \\\\"
    lines = ["\\begin{tabular}{$align}", "    \\toprule", table_row(header), "    \\midrule",
             table_row.(rows)..., "    \\bottomrule", "\\end{tabular}"]
    return join(lines, "\n") * "\n"
end

"""
    save_table(tabular, id) -> path

Save the text of a table as `output/tables/<id>.tex`.
"""
function save_table(tabular::AbstractString, id::AbstractString)
    mkpath(TABLE_OUTPUT)
    path = joinpath(TABLE_OUTPUT, "$id.tex")
    write(path, tabular)
    return path
end
