# Discounting of the future in the standard New Keynesian model and in three published calibrations, and
# the larger root of the system, which says whether the effect of an announced cut in the interest rate
# grows (above one) or dies out (below one) with the horizon. Used in the chapter on the effective lower
# bound.

using BookCode, Printf

include("model.jl")

# α₁ and α₂ as implied by McKay, Nakamura and Steinsson (2017, equation 1), Angeletos and Lian (2018,
# online appendix, Proposition 10) and Gabaix (2020, draft of June 2019, Table 1)
const CALIBRATIONS = [("Standard", "It does not", "0", "0"),
                      ("McKay et al. (2017)", "Uninsured income risk", "0.03", "0"),
                      ("Angeletos and Lian", "Lack of common knowledge", "0.0025", "0.083"),
                      ("Gabaix", "Bounded rationality", "0.15", "0.20")]
# The flatter Phillips curve of Eggertsson and Woodford (2003), whose σ is the inverse of ours
const FLATTER = (; σ = 2.0, κ = 0.02)

function build_table()
    rows = map(CALIBRATIONS) do (model, reason, α₁, α₂)
        discounting = (; α₁ = parse(Float64, α₁), α₂ = parse(Float64, α₂))
        larger_root(; parameters...) = first(roots(DiscountingModel(; discounting..., parameters...)))
        [model, reason, α₁, α₂, @sprintf("%.2f", larger_root()), @sprintf("%.2f", larger_root(; FLATTER...))]
    end
    header = ["Model", "Why the future counts for less", "\$\\alpha_{1}\$", "\$\\alpha_{2}\$",
              "\$\\lambda_{1}\$, baseline", "\$\\lambda_{1}\$, flatter"]
    return latex_tabular(header, rows; align = "llcccc")
end
