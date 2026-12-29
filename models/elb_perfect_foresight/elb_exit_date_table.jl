# The search for the last period with a zero interest rate under commitment, in the experiment of Galí
# (2015): the smallest multiplier on the bound and the interest rate in the period after it, for five
# guesses. Used in the chapter on the effective lower bound.

using BookCode, Printf

include("model.jl")

function build_table(; guesses = 5:9)
    m, r = PerfectForesightModel(), known_fall()
    rows = map(guesses) do t_C
        (; smallest_ζ, next_rate) = exit_date_check(m, r, t_C)
        result = next_rate < 0 ? "Too short" : smallest_ζ < 0 ? "Too long" : "Passes"
        [string(t_C), number(1e4 * smallest_ζ), number(400 * next_rate), result]
    end
    header = ["Guess \$t_{C}\$", "Smallest \$\\zeta_{t}\$, times \$10^{4}\$",
              "\$i_{t_{C}+1}\$, percent a year", "Result"]
    return latex_tabular(header, rows; align = "cccc")
end

"A number with one decimal, in mathematics mode so that the minus sign is right."
number(value) = @sprintf("\$%.1f\$", value)
