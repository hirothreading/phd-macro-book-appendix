# Impulse responses to a one percent technology shock in the RBC model with investment adjustment
# costs (dotted lines) and without them (solid lines), over 40 quarters. There are external habits
# in both cases. Used in the chapter on real dynamics in the RBC model. Reads the responses that
# run_rbc_habits.m writes.

include("irf_comparison.jl")

build_figure() = compare_irfs("irfs_habits.csv" => "Without adjustment costs",
                              "irfs_habits_adjustment_costs.csv" => "With adjustment costs")
