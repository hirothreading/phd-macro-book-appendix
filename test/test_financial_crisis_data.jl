# The data files on the financial crisis in data/other/, and the numbers of the chapter that come
# from them.

module LehmanBalanceSheet
include("../figures/lehman_balance_sheet_2007.jl")
end

module BearStearns
include("../figures/bear_stearns_cash.jl")
end

module BrokerDealerRepos
include("../figures/us_broker_dealer_repos.jl")
end

@testset "Financial crisis data" begin
    @testset "Lehman's balance sheet" begin
        balance_sheet = LehmanBalanceSheet.load_balance_sheet()
        total(side) = sum(balance_sheet.amount[balance_sheet.side .== side])
        # Total assets as published, in millions of dollars. Both sides add up to it.
        @test total("Assets") == total("Liabilities and equity") == 691_063

        # "Short-term liabilities made up around 80 percent" of liabilities and equity.
        liabilities = LehmanBalanceSheet.shares(balance_sheet, "Liabilities and equity")
        is_short_term = in.(liabilities.group, Ref(LehmanBalanceSheet.SHORT_TERM))
        @test count(is_short_term) == 4
        @test sum(liabilities.share[is_short_term]) ≈ 78.9 atol = 0.05
    end

    @testset "Bear Stearns' liquidity" begin
        data = BearStearns.load_liquidity()
        on(month, day) = only(data.liquidity[data.date .== BearStearns.Date(2008, month, day)])
        @test all(diff(data.date) .== BearStearns.Day(1))
        # "The firm's reserves, which had been \$18 billion that Monday, had dwindled to almost nothing."
        @test on(3, 10) == 18.1
        @test on(3, 13) == 2.0
    end

    @testset "Primary dealers' repos" begin
        repos = BrokerDealerRepos.quarter_end_repos()
        @test size(repos, 1) == 44  # 1998Q1 to 2008Q4
        first_quarter_2007 = repos[repos.date .== BrokerDealerRepos.Date(2007, 1, 1), :]
        @test only(first_quarter_2007.overnight) == 2_294_417  # Wednesday 28 March 2007
    end
end
