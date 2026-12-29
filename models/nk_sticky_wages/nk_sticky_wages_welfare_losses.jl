# Welfare losses under four monetary policies in the New Keynesian model with sticky prices and
# sticky wages: the expected loss in a single period, times 10⁵, with technology shocks of one
# percent as the only shocks. Used in the chapter on labour market rigidities.

using BookCode, Printf

include("welfare.jl")

const POLICIES = ["Taylor Rule" => taylor_rule,
                  "Price Inflation Targeting" => price_inflation_targeting,
                  "Wage Inflation Targeting" => wage_inflation_targeting,
                  "Gap Targeting" => gap_targeting]

function build_table()
    p = StickyWageParameters()
    sd = TECHNOLOGY_SHOCK_SD / 100      # the loss is in squared log points, not in percent
    rows = [[name, @sprintf("%.2f", 1e5 * period_loss(p, policy(p, sd)))]
            for (name, policy) in POLICIES]
    return latex_tabular(["Policy", "\$\\mathbb{L}\\times10^{5}\$"], rows)
end
