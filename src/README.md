# BookCode

The functions that the scripts share. A script loads them with `using BookCode`.

| File | Functions |
| --- | --- |
| `fred.jl` | `load_fred` reads a FRED series from `data/fred/`; `download_fred` downloads one; `quarterly_average` turns monthly data into quarterly data |
| `missing_data.jl` | `require_file` stops a script whose data file is not there, and `build.jl` then leaves the figure out |
| `filters.jl` | `hp_filter`, `loglinear_trend` |
| `plotting.jl` | `textbook_theme`, `recession_bars!`, `decimal_year`, `save_figure` |
| `tables.jl` | `latex_tabular`, `save_table` |
| `blanchard_kahn.jl` | The method of Blanchard and Kahn (1980): `determinacy`, `blanchard_kahn` |
| `linear_re.jl` | Linear rational expectations models: `solve_linear_re`, `eliminate_static`, `impulse_responses`, `simulate` |
| `irf_plots.jl` | `irf_grid` draws a grid of impulse responses |

Each function has a docstring that says exactly what it computes. In Julia, type `?hp_filter`
after `using BookCode` to read it.
