# Impulse responses to a one percent technology shock in the RBC model with external habits
# (dotted lines) and without them (solid lines), over 40 quarters. There are no adjustment
# costs in either case. Used in the chapter on real dynamics in the RBC model. Reads the responses
# that run_rbc_habits.m writes.

include("irf_comparison.jl")

build_figure() = compare_irfs("irfs_no_habits.csv" => "Without habits",
                              "irfs_habits.csv" => "With habits")
