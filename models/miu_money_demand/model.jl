# The demand for real money balances in the money-in-the-utility-function model. Interest rates are
# net rates per period: 0.1 is 10 percent.

"Parameters of the CES utility function, with the values the book uses."
@kwdef struct MoneyDemandParameters
    a::Float64 = 0.9     # weight of consumption in utility
    b::Float64 = 2.56    # inverse of the interest elasticity of money demand
    c::Float64 = 1.0     # consumption
end

"Real money balances: m(i) = ((1-a)/a)^(1/b) (i/(1+i))^(-1/b) c, with R = 1 + i."
function money_demand(i, p::MoneyDemandParameters)
    (; a, b, c) = p
    return ((1 - a) / a)^(1 / b) * (i / (1 + i))^(-1 / b) * c
end

"""
The nominal interest rate at which the household holds `m`: the inverse of `money_demand`. It
exists if the opportunity cost of money, Υ = i/(1+i), is below 1.
"""
function interest_rate(m, p::MoneyDemandParameters)
    (; a, b, c) = p
    Υ = (1 - a) / a * (c / m)^b
    Υ < 1 || error("No interest rate is high enough to make the household hold only m = $m.")
    return Υ / (1 - Υ)
end
