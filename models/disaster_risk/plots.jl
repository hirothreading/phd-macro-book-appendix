# The look that the figures of this folder share: one style for each quantity and each return.

using BookCode, CairoMakie

const QUANTITIES = [(:I, "Investment", (; color = :blue, linestyle = :solid)),
                    (:Y, "Output", (; color = :black, linestyle = :solid)),
                    (:C, "Consumption", (; color = :red, linestyle = :dash)),
                    (:K, "Capital", (; color = :green, linestyle = :dashdot)),
                    (:N, "Hours", (; color = :purple, linestyle = :dot))]

const RISK_FREE = (:risk_free, "Risk-free rate", (; color = :blue, linestyle = :solid))
const GOVERNMENT_BOND = (:government_bond, "Government bond", (; color = :green, linestyle = :dashdot))
const EQUITY = (:equity, "Equity", (; color = :black, linestyle = :dash))
const LEVERED = (:levered, "Levered equity", (; color = :red, linestyle = :solid))

"Draw one line for each variable. The zero line is grey, so that it does not look like a response."
function response_lines!(ax, irf, variables; zero_line = true)
    zero_line && hlines!(ax, 0; color = :gray60, linewidth = 1)
    for (name, label, style) in variables
        lines!(ax, QUARTERS, irf[name]; label, style...)
    end
end
