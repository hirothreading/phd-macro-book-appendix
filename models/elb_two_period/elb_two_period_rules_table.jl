# Interest rate rules at the effective lower bound in the two-period model: outcomes and losses under
# optimal policy and under each rule. Used in the chapter on the effective lower bound.

using BookCode, Printf

include("model.jl")

function build_table()
    m = TwoPeriodModel(; r₁ = RULES_SHOCK)
    equilibrium(rule) = rule_equilibrium(rule, m)
    policies = ["Discretion" => discretion(m),
                "Commitment" => commitment(m),
                "Taylor rule" => equilibrium(TaylorRule()),
                "Price-level targeting, \$\\phi_{pl}=1.5\$" => equilibrium(PriceLevelRule()),
                "Inertia, actual rate, \$\\rho_{i}=0.5\$" => equilibrium(InertialRule(; i₀ = m.ρ)),
                "Inertia, notional rate, \$\\rho_{i}=0.5\$" => equilibrium(NotionalInertialRule(; n₀ = m.ρ)),
                "Inertia, either rate, \$\\rho_{i}=0.8\$" => equilibrium(InertialRule(; ρ_i = 0.8, i₀ = m.ρ)),
                "Reifschneider-Williams, \$\\alpha_{z}=0.5\$" => equilibrium(ReifschneiderWilliamsRule()),
                "Reifschneider-Williams, \$\\alpha_{z}=1\$" => equilibrium(ReifschneiderWilliamsRule(; α_z = 1.0))]
    unit = 100 / loss(m, discretion(m))
    rows = map(policies) do (name, s)
        losses = unit * period_losses(m, s)
        [name; number.([400 * s.i; 100 * s.x; 400 * s.π]); number.([losses; sum(losses)]; digits = 1)]
    end
    header = ["Policy", "\$i_{1}\$", "\$i_{2}\$", "\$x_{1}\$", "\$x_{2}\$", "\$\\pi_{1}\$", "\$\\pi_{2}\$",
              "Period 1", "Period 2", "Total"]
    return latex_tabular(header, rows; align = "l" * "r"^9)
end

"A number with a fixed number of decimals and a minus sign, and without a negative zero."
function number(value; digits = 2)
    rounded = round(value; digits) + 0.0
    text = Printf.format(Printf.Format("%.$(digits)f"), abs(rounded))
    return rounded < 0 ? "\$-\$" * text : text
end
