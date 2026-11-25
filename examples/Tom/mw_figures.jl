using Latexify
using CairoMakie
using DataFrames
using Distributions
using Random
using LinearAlgebra

using Pkg
Pkg.activate(".")

using Revise
using ArithmeticReductionDegradationModels
import ArithmeticReductionDegradationModels as ARD

include("nearest_time.jl")

# Define the multilinear ARD processes
indicators = [:ind1, :ind2]
μ = Dict(ind => 2. for ind in indicators)
Σ = Dict((ind1, ind2) => (ind1 == ind2 ? 0.4 : 0.2) for ind1 in indicators, ind2 in indicators)
ρ = Dict((:ind1, "P") => ARD.Efficiency(.5, ARD.ARD1()), (:ind2, "P") => ARD.Efficiency(.2, ARD.ARDinf()), (:ind1, "C") => ARD.Efficiency(.8, ARD.ARD1()), (:ind2, "C") => ARD.Efficiency(.5, ARD.ARDinf()), (:ind1, "T") => ARD.Efficiency(.9, ARD.ARD1()), (:ind2, "T") => ARD.Efficiency(.9, ARD.ARDinf()))
mvw = ARD.MvWienerAR(μ, Σ, ρ)

# Define the inspection dates
T = 15.
inspection_dates = convert(Vector{Float64}, range(0, T, 500))

# Maintenance dates and types
τ = T .* [.17, .4, .5, .8]
maint_types = unique(key[2] for key in keys(ρ))
maintenances = DataFrame(DATE=τ, TYPE=["P", "C", "P", "T"])

# Generation of the random processes trajectories
nb_seed = 3
Random.seed!(nb_seed)
X = ARD.mw_rand(mvw, inspection_dates)
Random.seed!(nb_seed)
Y = ARD.rand(mvw, inspection_dates, maintenances; delete_before_after = true)
Y1 = Y[:ind1]
Y∞ = Y[:ind2]

# Global variable for label size
lbsize = 50.
lbsize2 = 40.
maint_vsize = 8.
ind_size = 3.

##### BIVARIATE UNMAINTAINED PROCESS #####
# Two figures, one for each characteristic
fig = Figure(resolution = (1920, 1080))

    # Axis definition
    ax1 = Axis(fig[1, 1], ylabel = "Indicator (1)", ylabelsize=lbsize2, xgridvisible=false)
    ax2 = Axis(fig[2, 1], ylabel = "Indicator (2)", ylabelsize=lbsize2, xlabel = "Time", xlabelsize=lbsize2, xgridvisible=false)
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, X[:ind2], color=:red, linewidth=ind_size)

    # Drift directing curve
    drift_ind1 = lines!(ax1, inspection_dates, mvw.drift[:ind1] .* inspection_dates, color=:blue, alpha=0.8, linewidth=ind_size)
    drift_ind2 = lines!(ax2, inspection_dates, mvw.drift[:ind2] .* inspection_dates, color=:red, alpha=0.8, linewidth=ind_size)

    ylims!(ax1, -2.5, 37.)

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics//mw_unmaintained_2fig.png", fig)



# One figure with both characteristics
fig = Figure(resolution = (1920, 1080))

    # Axis definition
    ax1 = Axis(fig[1, 1], ylabel = "Degradation level", ylabelsize=lbsize2, xlabel = "Time", xlabelsize=lbsize2, xgridvisible=false)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size)
    ind2 = lines!(ax1, inspection_dates, X[:ind2], color=:red, linewidth=ind_size)

    # Drift directing curve
    drift_ind1 = lines!(ax1, inspection_dates, mvw.drift[:ind1] .* inspection_dates, color=:blue, alpha=0.8, linewidth=ind_size)
    drift_ind2 = lines!(ax1, inspection_dates, mvw.drift[:ind2] .* inspection_dates, color=:red, alpha=0.8, linewidth=ind_size)

    ylims!(ax1, -2.5, 40.)

    # Display and save the figure
    display(fig)
save("/Users/berger/Documents/latex/pics/mw_unmaintained_1fig.png", fig)



μ_list = [Dict(:ind1 => 1., :ind2 => 2.), Dict(ind => 2. for ind in indicators), Dict(ind => 2. for ind in indicators), Dict(ind => 2. for ind in indicators)]
Σ_list = [Dict((ind1, ind2) => ind1==ind2 ? .4 : .2 for ind1 in indicators, ind2 in indicators),
    Dict((ind1, ind2) => ind1==ind2 ? .4 : .37 for ind1 in indicators, ind2 in indicators),
    Dict((:ind1, :ind1) => 2., (:ind1, :ind2) => .2, (:ind2, :ind1) => .2, (:ind2, :ind2) => .3),
    Dict((ind1, ind2) => ind1==ind2 ? .4 : 0. for ind1 in indicators, ind2 in indicators)]

for i in eachindex(μ_list)
    fig = Figure(resolution = (1920, 1080))
    ax = Axis(fig[1, 1], xgridvisible=false, xlabelsize=lbsize2)
    mvw = ARD.MvWienerAR(μ_list[i], Σ_list[i], ρ)
    Random.seed!(nb_seed)
    X = ARD.mw_rand(mvw, inspection_dates)
    ind1 = lines!(ax, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size)
    ind2 = lines!(ax, inspection_dates, X[:ind2], color=:red, linewidth=ind_size)
    drift_ind1 = lines!(ax, inspection_dates, mvw.drift[:ind1] .* inspection_dates, color=:blue, alpha=0.8, linewidth=ind_size)
    drift_ind2 = lines!(ax, inspection_dates, mvw.drift[:ind2] .* inspection_dates, color=:red, alpha=0.8, linewidth=ind_size)
    ylims!(ax, -2.5, 40.)
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_unmaintained_4mw$i.png", fig)
end


##### BIVARIATE ARD1 PROCESS WITH FIVE MAINTENANCE ACTIONS, MAIN FIGURE ######
# Inspection dates indices
I = [1, 35, 70, 130, 270, 410, 464, 500]
I_ind1 = I[[1, 4, 5, 6, 8]]
I_ind2 = I[[1, 2, 3, 7, 8]]

# ARD1 figure
fig = Figure(resolution = (1920, 1080))

    # Axis definition for the first figure
    ax1 = Axis(fig[1, 1], ylabel = L"\textrm{Indicator } (1): ARD_1", ylabelsize=lbsize2, xgridvisible=false, xticklabelsize=20., ygridvisible=false)
    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel="Maintenance Dates", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize2,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax1, axτ1)
    linkyaxes!(ax1, axτ1)

    # Axis definition for the second figure (now in row 3)
    ax2 = Axis(fig[2, 1], ylabel = L"\textrm{Indicator } (2): ARD_\infty", ylabelsize=lbsize2, xgridvisible=false, xticklabelsize=20., ygridvisible=false)
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, Y∞, color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)
    ylims!(ax2, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], Y1[I_ind1], color=:black, markersize=20.)
    observations_ind2 = scatter!(ax2, inspection_dates[I_ind2], Y∞[I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)
    vlines!(ax2, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Legend
    axislegend(ax1, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(1)} = 0.5", L"\rho_2^{(1)} = 0.8", L"\rho_3^{(1)} = 0.9"], position = :lt, labelsize=lbsize2)
    axislegend(ax2, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(2)} =0.2", L"\rho_2^{(2)} =0.5", L"\rho_3^{(2)} = 0.9"], position = :lt, labelsize=lbsize2)

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_main_figure.png", fig)


# No ticks for the axis of fig 1 and 3
# ARD1 figure
fig = Figure(resolution = (1920, 1080))

    # Axis definition for the first figure
    ax1 = Axis(fig[1, 1],
        xticks=([], []), xgridvisible=false,
        ylabel = L"\textrm{Indicator } (1): ARD_1", ygridvisible=false, ylabelsize=lbsize2)
    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel="Maintenance Dates", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize2,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax1, axτ1)
    linkyaxes!(ax1, axτ1)

    # Axis definition for the second figure (now in row 3)
    ax2 = Axis(fig[2, 1],
        xlabel="Inspection Dates", xticks=(inspection_dates[I], [L"t_{1, 1}", L"t_{1, 2}", L"t_{1, 3}", L"t_{2, 1}", L"t_{4, 1}", L"t_{5, 1}", L"t_{5, 2}", L"t_{5, 3}"]), xticklabelsize=lbsize, xlabelsize=lbsize2,
        ylabel = L"\textrm{Indicator } (2): ARD_\infty", ygridvisible=false, ylabelsize=lbsize2)
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, Y∞, color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)
    ylims!(ax2, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], Y1[I_ind1], color=:black, markersize=20.)
    observations_ind2 = scatter!(ax2, inspection_dates[I_ind2], Y∞[I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)
    vlines!(ax2, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Legend
    # axislegend(ax1, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(1)} = 0.5", L"\rho_2^{(1)} = 0.8", L"\rho_3^{(1)} = 0.9"], position = :lt, labelsize=lbsize2)
    # axislegend(ax2, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(2)} =0.2", L"\rho_2^{(2)} =0.5", L"\rho_3^{(2)} = 0.9"], position = :lt, labelsize=lbsize2)

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_main_figure_without_phi.png", fig)


# illustration of the maintenance effects with arrows
fig = Figure(resolution = (1920, 1080))

    # Axis definition for the first figure
    ax1 = Axis(fig[1, 1],
        xticks=([], []), xgridvisible=false,
        ylabel = L"\textrm{Indicator } (1): ARD_1", ygridvisible=false, ylabelsize=lbsize2)
    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel="Maintenance Dates", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize2,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax1, axτ1)
    linkyaxes!(ax1, axτ1)

    # Axis definition for the second figure (now in row 3)
    ax2 = Axis(fig[2, 1],
        xticks=([], []), xgridvisible=false,
        ylabel = L"\textrm{Indicator } (2): ARD_\infty", ygridvisible=false, ylabelsize=lbsize2)
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, Y∞, color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)
    ylims!(ax2, -2.5, 35.)

    # Legend
    axislegend(ax1, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(1)} = 0.5", L"\rho_2^{(1)} = 0.8", L"\rho_3^{(1)} = 0.9"], position = :lt, labelsize=lbsize2)
    axislegend(ax2, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(2)} =0.2", L"\rho_2^{(2)} =0.5", L"\rho_3^{(2)} = 0.9"], position = :lt, labelsize=lbsize2)

    # ARD1 arrows
    arrows2d!(ax1, (inspection_dates[nearest_time(τ[4], inspection_dates)] + 1.3, Y1[nearest_time(τ[4], inspection_dates) - 1]), (0., Y1[nearest_time(τ[4], inspection_dates)] - Y1[nearest_time(τ[4], inspection_dates) - 1]), color = :blue, tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8)
    text!(ax1, inspection_dates[nearest_time(τ[4], inspection_dates) - 30] + 1., (Y1[nearest_time(τ[4], inspection_dates) - 1] + Y1[nearest_time(τ[4], inspection_dates)]) / 2 - 1.5, text=L"- \rho_2 x", color=:blue, fontsize=lbsize)
    arrows2d!(ax1, (inspection_dates[nearest_time(τ[3], inspection_dates)] + 1., Y1[nearest_time(τ[3], inspection_dates)]), (0., Y1[nearest_time(τ[4], inspection_dates) - 1] - Y1[nearest_time(τ[3], inspection_dates)]), color = :blue)
    text!(ax1, inspection_dates[nearest_time(τ[3], inspection_dates) + 10] + 1., (Y1[nearest_time(τ[3], inspection_dates)] + Y1[nearest_time(τ[4], inspection_dates) - 1]) / 2, text=L"x", color=:blue, fontsize=lbsize)
    hlines!(ax1, Y1[nearest_time(τ[4], inspection_dates) - 1], color=:blue, linestyle=:dash, linewidth=1.)
    hlines!(ax1, Y1[nearest_time(τ[3], inspection_dates)], color=:blue, linestyle=:dash, linewidth=1.)

    # ARD∞ arrows
    arrows2d!(ax2, (inspection_dates[nearest_time(τ[4], inspection_dates)] + 1.3, Y∞[nearest_time(τ[4], inspection_dates) - 1]), (0., Y∞[nearest_time(τ[4], inspection_dates)] - Y∞[nearest_time(τ[4], inspection_dates) - 1]), color = :red, tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8)
    text!(ax2, inspection_dates[nearest_time(τ[4], inspection_dates) - 30] + 1., (Y∞[nearest_time(τ[4], inspection_dates) - 1] + Y∞[nearest_time(τ[4], inspection_dates)]) / 2 - 1, text=L"- \rho_2 x", color=:red, fontsize=lbsize)
    arrows2d!(ax2, (inspection_dates[nearest_time(τ[3], inspection_dates)] + 1., 0.), (0., Y∞[nearest_time(τ[4], inspection_dates) - 1]), color = :red)
    text!(ax2, inspection_dates[nearest_time(τ[3], inspection_dates) + 10] + 1., (Y∞[nearest_time(τ[3], inspection_dates) - 1] + Y∞[nearest_time(τ[4], inspection_dates) - 1]) / 2, text=L"x", color=:red, fontsize=lbsize)
    hlines!(ax2, Y∞[nearest_time(τ[4], inspection_dates) - 1], color=:red, linestyle=:dash, linewidth=1.)
    hlines!(ax2, 0., color=:red, linestyle=:dash, linewidth=1.)

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_main_figure_ARD_illustration.png", fig)


# Text for number of inspections, without the φ in the x-axis labels
# ARD1 figure
fig = Figure(resolution = (1920, 1080))

    # Axis definition for the first figure
    ax1 = Axis(fig[1, 1],
        xticks=([], []), xgridvisible=false,
        ylabel = L"\textrm{Indicator } (1): ARD_1", ygridvisible=false, ylabelsize=lbsize2)
    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel="Maintenance Dates", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize2,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax1, axτ1)
    linkyaxes!(ax1, axτ1)

    # Axis definition for the second figure (now in row 3)
    ax2 = Axis(fig[2, 1],
        xlabel="Inspection Dates", xticks=(inspection_dates[I], [L"t_{1, 1}", L"t_{1, 2}", L"t_{1, 3}", L"t_{2, 1}", L"t_{4, 1}", L"t_{5, 1}", L"t_{5, 2}", L"t_{5, 3}"]), xticklabelsize=lbsize, xlabelsize=lbsize2,
        ylabel = L"\textrm{Indicator } (2): ARD_\infty", ygridvisible=false, ylabelsize=lbsize2)
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, Y∞, color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)
    ylims!(ax2, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], Y1[I_ind1], color=:black, markersize=20.)
    observations_ind2 = scatter!(ax2, inspection_dates[I_ind2], Y∞[I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)
    vlines!(ax2, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Legend
    # axislegend(ax1, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(1)} = 0.5", L"\rho_2^{(1)} = 0.8", L"\rho_3^{(1)} = 0.9"], position = :lt, labelsize=lbsize2)
    # axislegend(ax2, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(2)} =0.2", L"\rho_2^{(2)} =0.5", L"\rho_3^{(2)} = 0.9"], position = :lt, labelsize=lbsize2)

    # Add text for number of observations
    text!(ax1, (0. + τ[1]) / 2 - 1., 15., text=L"\mathcal{N}_1 = 3", color=:black, fontsize=lbsize)
    text!(ax1, (τ[1] + τ[2]) / 2 - .5, 15., text=L"\mathcal{N}_2 = 1", color=:black, fontsize=lbsize)
    text!(ax1, (τ[2] + τ[3]) / 2 - .5, 15., text=L"\mathcal{N}_3 = 0", color=:black, fontsize=lbsize)
    text!(ax1, (τ[3] + τ[4]) / 2 - .5, 15., text=L"\mathcal{N}_4 = 1", color=:black, fontsize=lbsize)
    text!(ax1, (τ[4] + T) / 2 - 1., 15., text=L"\mathcal{N}_5 = 3", color=:black, fontsize=lbsize)

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_main_figure_virtual_numerotation.png", fig)

# Text for number of inspections, without the φ in the x-axis labels
# ARD1 figure
fig = Figure(resolution = (1920, 1080))

    # Axis definition for the first figure
    ax1 = Axis(fig[1, 1],
        xticks=([], []), xgridvisible=false,
        ylabel = L"\textrm{Indicator } (1): ARD_1", ygridvisible=false, ylabelsize=lbsize2)
    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel=L"\textrm{Maintenance Dates}-\mathcal{K} = 4", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax1, axτ1)
    linkyaxes!(ax1, axτ1)

    # Axis definition for the second figure (now in row 3)
    ax2 = Axis(fig[2, 1],
        xlabel="Inspection Dates", xticks=(inspection_dates[I], [L"t_{1, 1}", L"t_{1, 2}", L"t_{1, 3}", L"t_{2, 1}", L"t_{4, 1}", L"t_{5, 1}", L"t_{5, 2}", L"t_{5, 3}"]), xticklabelsize=lbsize, xlabelsize=lbsize2,
        ylabel = L"\textrm{Indicator } (2): ARD_\infty", ygridvisible=false, ylabelsize=lbsize2)
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, Y∞, color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)
    ylims!(ax2, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], Y1[I_ind1], color=:black, markersize=20.)
    observations_ind2 = scatter!(ax2, inspection_dates[I_ind2], Y∞[I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)
    vlines!(ax2, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Legend
    # axislegend(ax1, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(1)} = 0.5", L"\rho_2^{(1)} = 0.8", L"\rho_3^{(1)} = 0.9"], position = :lt, labelsize=lbsize2)
    # axislegend(ax2, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(2)} =0.2", L"\rho_2^{(2)} =0.5", L"\rho_3^{(2)} = 0.9"], position = :lt, labelsize=lbsize2)

    # Add text for number of observations for the first characteristic
    text!(ax1, [((0. + τ[1]) / 2 - .5, 15.), ((0. + τ[1]) / 2 - .5, 25.)], text=[L"N_1^{(1)} = 1", L"\nu_1^{(1)} = 1"], color=:black, fontsize=lbsize)
    text!(ax1, [((τ[1] + τ[2]) / 2 - .5, 15.), ((τ[1] + τ[2]) / 2 - .5, 25.)], text=[L"N_2^{(1)} = 1", L"\nu_2^{(1)} = 2"], color=:black, fontsize=lbsize)
    text!(ax1, [((τ[3] + τ[4]) / 2 - .5, 15.), ((τ[3] + τ[4]) / 2 - .5, 25.)], text=[L"N_3^{(1)} = 1", L"\nu_3^{(1)} = 4"], color=:black, fontsize=lbsize)
    text!(ax1, [((τ[4] + T) / 2 - .5, 15.), ((τ[4] + T) / 2 - .5, 25.)], text=[L"N_4^{(1)} = 2", L"\nu_4^{(1)} = 5"], color=:black, fontsize=lbsize)

    # Add text for number of observations for the second characteristic
    text!(ax2, [((0. + τ[1]) / 2 - .5, 15.), ((0. + τ[1]) / 2 - .5, 25.)], text=[L"N_1^{(2)} = 3", L"\nu_1^{(2)} = 1"], color=:black, fontsize=lbsize)
    text!(ax2, [((τ[4] + T) / 2 - .5, 15.), ((τ[4] + T) / 2 - .5, 25.)], text=[L"N_2^{(2)} = 2", L"\nu_2^{(2)} = 5"], color=:black, fontsize=lbsize)

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_main_figure_observed_numerotation.png", fig)



# One figure with both characteristics
fig = Figure(resolution = (1920, 1080))

    # Axis definition
    ax1 = Axis(fig[1, 1], ylabel = "Degradation level", ylabelsize=lbsize2, xlabel = "Time", xlabelsize=lbsize2, xgridvisible=false)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size)
    ind2 = lines!(ax1, inspection_dates, X[:ind2], color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], X[:ind1][I_ind1], color=:black, markersize=20.)
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind2], X[:ind2][I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Add text for number of observations
    text!(ax1, (0. + τ[1]) / 2 - 1., 15., text=L"\mathcal{N}_1 = 2", color=:black, fontsize=lbsize)
    text!(ax1, (τ[1] + τ[2]) / 2 - .5, 15., text=L"\mathcal{N}_2 = 1", color=:black, fontsize=lbsize)
    text!(ax1, (τ[2] + τ[3]) / 2 - .5, 15., text=L"\mathcal{N}_3 = 0", color=:black, fontsize=lbsize)
    text!(ax1, (τ[3] + τ[4]) / 2 - .5, 15., text=L"\mathcal{N}_4 = 1", color=:black, fontsize=lbsize)
    text!(ax1, (τ[4] + T) / 2 - 1., 15., text=L"\mathcal{N}_5 = 3", color=:black, fontsize=lbsize)

    #all virtual increments
    ps=Point2f.([(t, 0) for t in sort(vcat(0., inspection_dates[I[2:end]], τ))])
    text_virtual_var = [L"\Delta X_{1, 2}^{(1)}", L"\Delta X_{1, 3}^{(1)}", L"\Delta X_{1, 4}^{(1)}", L"\Delta X_{2, 1}^{(1)}", L"\Delta X_{2, 2}^{(1)}", L"\Delta X_{3, 1}^{(1)}", L"\Delta X_{4, 1}^{(1)}", L"\Delta X_{4, 2}^{(1)}", L"\Delta X_{5, 1}^{(1)}", L"\Delta X_{5, 2}^{(1)}", L"\Delta X_{5, 3}^{(1)}"]
    for i in 1:length(ps)-1
        arrows2d!(ax1, ps[i], ps[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax1, (ps[i][1] + ps[i+1][1]) / 2 - .5, -2, text=text_virtual_var[i], color=:black, fontsize=lbsize - 5)
    end

    # virtual increments for the sole last observations of the second characteristic
    #ps=Point2f.([(t, 0) for t in inspection_dates[I][end-2:end]])
    #for i in 1:length(ps)-1
    #    arrows2d!(ax1, ps[i], ps[i+1],
    #    argmode = :endpoint,
    #    tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
    #    )
    #    text!(ax1, (ps[i][1] + ps[i+1][1]) / 2 - .5, -2, text=text_virtual_var[i], color=:black, fontsize=lbsize - 5)
    #end
I
    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_unmaintained_virtual_observations.png", fig)




# One figure with both characteristics
fig = Figure(resolution = (1920, 1080))

    # Axis definition
    ax1 = Axis(fig[1, 1], ylabel = "Degradation level", ylabelsize=lbsize2, xlabel = "Time", xlabelsize=lbsize2, xgridvisible=false)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size, alpha=.6)
    ind1ARD = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    all_observations_ind1 = scatter!(ax1, inspection_dates[I], X[:ind1][I], color=:grey, markersize=20.)
    observations_ind1_ARD = scatter!(ax1, inspection_dates[I_ind1], Y1[I_ind1], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Add text for number of observations
    text!(ax1, (0. + τ[1]) / 2 - 1., 15., text=L"\mathcal{N}_1 = 2", color=:black, fontsize=lbsize)
    text!(ax1, (τ[1] + τ[2]) / 2 - .5, 15., text=L"\mathcal{N}_2 = 1", color=:black, fontsize=lbsize)
    text!(ax1, (τ[2] + τ[3]) / 2 - .5, 15., text=L"\mathcal{N}_3 = 0", color=:black, fontsize=lbsize)
    text!(ax1, (τ[3] + τ[4]) / 2 - .5, 15., text=L"\mathcal{N}_4 = 1", color=:black, fontsize=lbsize)
    text!(ax1, (τ[4] + T) / 2 - 1., 15., text=L"\mathcal{N}_5 = 3", color=:black, fontsize=lbsize)

    #all virtual increments
    ps=Point2f.([(t, 30.) for t in sort(vcat(0., inspection_dates[I[2:end]], τ))])
    text_virtual_var = [L"\Delta X_{1, 2}^{(1)}", L"\Delta X_{1, 3}^{(1)}", L"\Delta X_{1, 4}^{(1)}", L"\Delta X_{2, 1}^{(1)}", L"\Delta X_{2, 2}^{(1)}", L"\Delta X_{3, 1}^{(1)}", L"\Delta X_{4, 1}^{(1)}", L"\Delta X_{4, 2}^{(1)}", L"\Delta X_{5, 1}^{(1)}", L"\Delta X_{5, 2}^{(1)}", L"\Delta X_{5, 3}^{(1)}"]
    for i in 1:length(ps)-1
        arrows2d!(ax1, ps[i], ps[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax1, (ps[i][1] + ps[i+1][1]) / 2 - .5, 30., text=text_virtual_var[i], color=:black, fontsize=lbsize - 5)
    end

    # observed increments for the sole last observations of the first characteristic
    ps1=Point2f.([(t, 0.) for t in vcat(0., inspection_dates[I_ind1[2:end]])])
    text_obs_var = [L"Z_0^{(1)}", L"Z_1^{(1)}", L"Z_2^{(1)}", L"\Delta Y_{3, 2}"]
    for i in 1:length(ps1)-1
        arrows2d!(ax1, ps1[i], ps1[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax1, (ps1[i][1] + ps1[i+1][1]) / 2 - .5, 0., text=text_obs_var[i], color=:black, fontsize=lbsize - 5)
    end
I
    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_unmaintained_observed_increments_matrix.png", fig)



fig = Figure(resolution = (1920, 1080))

    # Axis definition for the first figure
    ax1 = Axis(fig[1, 1], xticks=(inspection_dates[I_ind1], [L"t_{\nu_1^{(1)}, \phi_{1, 1}^{(1)}}", L"t_{\nu_2^{(1)}, \phi_{2, 1}^{(1)}}", L"t_{\nu_3^{(1)}, \phi_{3, 1}^{(1)}}", L"t_{\nu_4^{(1)}, \phi_{4, 1}^{(1)}}", L"t_{\nu_4^{(1)}, \phi_{4, 2}^{(1)}}"]), ylabel = L"\textrm{Indicator } (1): ARD_1", ylabelsize=lbsize2, xgridvisible=false, xticklabelsize=lbsize, ygridvisible=false)
    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel="Maintenance Dates", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize2,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax1, axτ1)
    linkyaxes!(ax1, axτ1)

    # Axis definition for the second figure (now in row 3)
    ax2 = Axis(fig[2, 1], xticks=(inspection_dates[I_ind2], [L"t_{\nu_1^{(2)}, \phi_{1, 1}^{(2)}}", L"t_{\nu_1^{(2)}, \phi_{1, 2}^{(2)}}", L"t_{\nu_1^{(2)}, \phi_{1, 3}^{(2)}}", L"t_{\nu_2^{(2)}, \phi_{2, 1}^{(2)}}", L"t_{\nu_2^{(2)}, \phi_{2, 2}^{(2)}}"]), ylabel = L"\textrm{Indicator } (2): ARD_\infty", ylabelsize=lbsize2, xgridvisible=false, xticklabelsize=lbsize, ygridvisible=false)
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, Y∞, color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)
    ylims!(ax2, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], Y1[I_ind1], color=:black, markersize=20.)
    observations_ind2 = scatter!(ax2, inspection_dates[I_ind2], Y∞[I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)
    vlines!(ax2, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Legend
    # axislegend(ax1, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(1)} = 0.5", L"\rho_2^{(1)} = 0.8", L"\rho_3^{(1)} = 0.9"], position = :lt, labelsize=lbsize2)
    # axislegend(ax2, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(2)} =0.2", L"\rho_2^{(2)} =0.5", L"\rho_3^{(2)} = 0.9"], position = :lt, labelsize=lbsize2)

    # virtual increments for the sole last observations of the second characteristic
    ps=Point2f.([(t, 0) for t in inspection_dates[I][end-2:end]])
    text_virtual_var = [L"\Delta X_{5, 2}^{(1)}", L"\Delta X_{5, 3}^{(1)}"]
    for i in 1:length(ps)-1
        arrows2d!(ax1, ps[i], ps[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax1, (ps[i][1] + ps[i+1][1]) / 2 - .5, 0., text=text_virtual_var[i], color=:black, fontsize=lbsize - 5)
    end
    
    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_main_figure_observed_increments_decompostition.png", fig)


fig = Figure(resolution = (1920, 1080))

    # Axis definition for the first figure
    ax1 = Axis(fig[1, 1], xticks=(inspection_dates[I_ind1], [L"t_{\nu_1^{(1)}, \phi_{1, 1}^{(1)}}", L"t_{\nu_2^{(1)}, \phi_{2, 1}^{(1)}}", L"t_{\nu_3^{(1)}, \phi_{3, 1}^{(1)}}", L"t_{\nu_4^{(1)}, \phi_{4, 1}^{(1)}}", L"t_{\nu_4^{(1)}, \phi_{4, 2}^{(1)}}"]), ylabel = L"\textrm{Indicator } (1): ARD_1", ylabelsize=lbsize2, xgridvisible=false, xticklabelsize=lbsize, ygridvisible=false)
    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel=L"\textrm{Maintenance Dates - }\mathcal{K} = 4", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize2,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax1, axτ1)
    linkyaxes!(ax1, axτ1)

    # Axis definition for the second figure (now in row 3)
    ax2 = Axis(fig[2, 1], xticks=(inspection_dates[I_ind2], [L"t_{\nu_1^{(2)}, \phi_{1, 1}^{(2)}}", L"t_{\nu_1^{(2)}, \phi_{1, 2}^{(2)}}", L"t_{\nu_1^{(2)}, \phi_{1, 3}^{(2)}}", L"t_{\nu_2^{(2)}, \phi_{2, 1}^{(2)}}", L"t_{\nu_2^{(2)}, \phi_{2, 2}^{(2)}}"]), ylabel = L"\textrm{Indicator } (2): ARD_\infty", ylabelsize=lbsize2, xgridvisible=false, xticklabelsize=lbsize, ygridvisible=false)
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, Y∞, color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)
    ylims!(ax2, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], Y1[I_ind1], color=:black, markersize=20.)
    observations_ind2 = scatter!(ax2, inspection_dates[I_ind2], Y∞[I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)
    vlines!(ax2, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Legend
    # axislegend(ax1, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(1)} = 0.5", L"\rho_2^{(1)} = 0.8", L"\rho_3^{(1)} = 0.9"], position = :lt, labelsize=lbsize2)
    # axislegend(ax2, merge = true, [maint_type1, maint_type2, maint_type3], [L"\rho_1^{(2)} =0.2", L"\rho_2^{(2)} =0.5", L"\rho_3^{(2)} = 0.9"], position = :lt, labelsize=lbsize2)

    # virtual increments for the sole last observations of the first characteristic
    ps1=Point2f.([(t, 20) for t in vcat(0., inspection_dates[I_ind1[2:end]])])
    text_obs_var = [L"Z_1^{(1)}", L"Z_2^{(1)}", L"Z_3^{(1)}", L"\Delta Y_{4, 1}^{(1)}"]
    for i in 1:length(ps1)-1
        arrows2d!(ax1, ps1[i], ps1[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax1, (ps1[i][1] + ps1[i+1][1]) / 2 - .5, 20, text=text_obs_var[i], color=:black, fontsize=lbsize)
    end

    # virtual increments for the sole last observations of the second characteristic
    ps2=Point2f.([(t, 20) for t in vcat(0., inspection_dates[I_ind2[2:end]])])
    text_obs_var = [L"\Delta Y_{1, 1}^{(2)}", L"\Delta Y_{1, 2}^{(2)}", L"Z_1^{(2)}", L"\Delta Y_{2, 1}^{(2)}"]
    for i in 1:length(ps2)-1
        arrows2d!(ax2, ps2[i], ps2[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax2, (ps2[i][1] + ps2[i+1][1]) / 2 - .5, 20, text=text_obs_var[i], color=:black, fontsize=lbsize)
    end

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_main_figure_observed_increments_illustration.png", fig)


# One figure with both characteristics
fig = Figure(resolution = (1920, 1080))

    # Axis definition
    ax1 = Axis(fig[1, 1], ylabel = "Degradation level", ylabelsize=lbsize2, xlabel = "Time", xlabelsize=lbsize2, xgridvisible=false)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size)
    ind2 = lines!(ax1, inspection_dates, X[:ind2], color=:red, linewidth=ind_size)
    # ARD Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linestyle=:dash, linewidth=ind_size)
    ind2 = lines!(ax1, inspection_dates, Y∞, color=:red, linestyle=:dash, linewidth=ind_size)


    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)

    vlines!(ax1, inspection_dates[I], color=:black, linewidth=1., linestyle=:dash)
I
    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_main_figure_laurent_version.png", fig)



fig = Figure(resolution = (1920, 1080))

    # Axis definition for the first figure
    ax1 = Axis(fig[1, 1]
            #, xticks=(inspection_dates[I_ind1], [L"t_{\nu_1^{(1)}, \phi_{1, 1}^{(1)}}", L"t_{\nu_2^{(1)}, \phi_{2, 1}^{(1)}}", L"t_{\nu_3^{(1)}, \phi_{3, 1}^{(1)}}", L"t_{\nu_4^{(1)}, \phi_{4, 1}^{(1)}}", L"t_{\nu_4^{(1)}, \phi_{4, 2}^{(1)}}"])
            , xticks=([], [])
            , xgridvisible=false
            , xticklabelsize=lbsize
            , ylabel = L"(1)"
            , ygridvisible=false
            , ylabelsize=lbsize2
            )
    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel="Maintenance Dates", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize2,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax1, axτ1)
    linkyaxes!(ax1, axτ1)

    ax2 = Axis(fig[2, 1]
            #, xticks=(inspection_dates[I_ind2], [L"t_{\nu_1^{(2)}, \phi_{1, 1}^{(2)}}", L"t_{\nu_1^{(2)}, \phi_{1, 2}^{(2)}}", L"t_{\nu_1^{(2)}, \phi_{1, 3}^{(2)}}", L"t_{\nu_2^{(2)}, \phi_{2, 1}^{(2)}}", L"t_{\nu_2^{(2)}, \phi_{2, 2}^{(2)}}"])
            , xticks=([], [])
            , xgridvisible=false
            , xticklabelsize=lbsize
            , ylabel = L"(2)"
            , ygridvisible=false
            , ylabelsize=lbsize2
            )
    linkxaxes!(ax1, ax2)
    linkyaxes!(ax1, ax2)

    # Axis definition for the second figure (now in row 3)
    ax3 = Axis(fig[3, 1],
        xlabel="Inspection Dates", xticks=(inspection_dates[I], [L"t_{1, 1}", L"t_{1, 2}", L"t_{1, 3}", L"t_{2, 1}", L"t_{4, 1}", L"t_{5, 1}", L"t_{5, 2}", L"t_{5, 3}"]), xticklabelsize=lbsize, xlabelsize=lbsize2,
        ylabel = L"(1) \& (2)", ygridvisible=false, ylabelsize=lbsize2)
    linkxaxes!(ax1, ax3)
    linkyaxes!(ax1, ax3)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, Y1, color=:blue, linewidth=ind_size)
    ind2 = lines!(ax2, inspection_dates, Y∞, color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax2, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax3, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax3, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax3, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)
    ylims!(ax2, -2.5, 35.)
    ylims!(ax3, -2.5, 40.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], Y1[I_ind1], color=:black, markersize=20.)
    observations_ind2 = scatter!(ax2, inspection_dates[I_ind2], Y∞[I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)
    vlines!(ax2, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

        # Main Wiener process trajectory
    ind1 = lines!(ax3, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size)
    ind2 = lines!(ax3, inspection_dates, X[:ind2], color=:red, linewidth=ind_size)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax3, inspection_dates[vcat(I, nearest_time(τ, inspection_dates))], X[:ind1][vcat(I, nearest_time(τ, inspection_dates))], color=:black, marker=:star6, markersize=20.)
    observations_ind1 = scatter!(ax3, inspection_dates[vcat(I, nearest_time(τ, inspection_dates))], X[:ind2][vcat(I, nearest_time(τ, inspection_dates))], color=:black, marker=:star6,markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    #all virtual increments
    ps1=Point2f.([(t, 20) for t in vcat(0., inspection_dates[I_ind1[2:end]])])
    text_obs_var = [L"Z_1^{(1)}", L"Z_2^{(1)}", L"Z_3^{(1)}", L"\Delta Y_{4, 1}^{(1)}"]
    for i in 1:length(ps1)-1
        arrows2d!(ax1, ps1[i], ps1[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax1, (ps1[i][1] + ps1[i+1][1]) / 2 - .5, ps1[i][2], text=text_obs_var[i], color=:black, fontsize=lbsize - 5)
    end

    # virtual increments for the sole last observations of the second characteristic
    ps2=Point2f.([(t, 20) for t in vcat(0., inspection_dates[I_ind2[2:end]])])
    text_obs_var = [L"\Delta Y_{1, 1}^{(2)}", L"\Delta Y_{1, 2}^{(2)}", L"Z_1^{(2)}", L"\Delta Y_{2, 1}^{(2)}"]
    for i in 1:length(ps2)-1
        arrows2d!(ax2, ps2[i], ps2[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax2, (ps2[i][1] + ps2[i+1][1]) / 2 - .5, ps2[i][2], text=text_obs_var[i], color=:black, fontsize=lbsize - 5)
    end

    # virtual increments for the sole last observations of the second characteristic
    ps3=Point2f.([(t, 13) for t in sort(vcat(inspection_dates[I], τ))])
    text_virtual_var = [L"\Delta X_{1, 1}", L"\Delta X_{1, 2}", L"\Delta X_{1, 3}", L"\Delta X_{2, 1}", L"\Delta X_{2, 2}", L"\Delta X_{3, 1}", L"\Delta X_{4, 1}", L"\Delta X_{4, 2}", L"\Delta X_{5, 1}", L"\Delta X_{5, 2}", L"\Delta X_{5, 3}"]
    for i in 1:length(ps3)-1
        arrows2d!(ax3, ps3[i], ps3[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax3, (ps3[i][1] + ps3[i+1][1]) / 2 - .5, ps3[i][2], text=text_virtual_var[i], color=:black, fontsize=lbsize - 15)
    end

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_Laurent_figure_redo.png", fig)



fig = Figure(resolution = (1920, 1080))

    axτ1 = Axis(fig[1, 1], 
        xaxisposition=:top, xlabel="Maintenance Dates", xticks=(τ, [L"\tau_{%$i}" for i in eachindex(τ)]), xgridvisible=false, xticklabelsize=lbsize, xlabelsize=lbsize2,
        yticks=([], []), yticklabelsvisible=false, ygridvisible=false)
    linkxaxes!(ax3, axτ1)
    linkyaxes!(ax3, axτ1)

    # Axis definition for the second figure (now in row 3)
    ax3 = Axis(fig[1, 1],
        xlabel="Inspection Dates", xticks=(inspection_dates[I], [L"t_{1, 1}", L"t_{1, 2}", L"t_{1, 3}", L"t_{2, 1}", L"t_{4, 1}", L"t_{5, 1}", L"t_{5, 2}", L"t_{5, 3}"]), xticklabelsize=lbsize, xlabelsize=lbsize2,
        ylabel = L"(1) \& (2)", ygridvisible=false, ylabelsize=lbsize2)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax3, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax3, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax3, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)
        # Main Wiener process trajectory
    ind1 = lines!(ax3, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size)
    ind2 = lines!(ax3, inspection_dates, X[:ind2], color=:red, linewidth=ind_size)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax3, inspection_dates[vcat(I, nearest_time(τ, inspection_dates))], X[:ind1][vcat(I, nearest_time(τ, inspection_dates))], color=:black, marker=:star6, markersize=20.)
    observations_ind1 = scatter!(ax3, inspection_dates[vcat(I, nearest_time(τ, inspection_dates))], X[:ind2][vcat(I, nearest_time(τ, inspection_dates))], color=:black, marker=:star6,markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # virtual increments for the sole last observations of the second characteristic
    ps3=Point2f.([(t, 13) for t in sort(vcat(inspection_dates[I], τ))])
    text_virtual_var = [L"\Delta X_{1, 1}", L"\Delta X_{1, 2}", L"\Delta X_{1, 3}", L"\Delta X_{2, 1}", L"\Delta X_{2, 2}", L"\Delta X_{3, 1}", L"\Delta X_{4, 1}", L"\Delta X_{4, 2}", L"\Delta X_{5, 1}", L"\Delta X_{5, 2}", L"\Delta X_{5, 3}"]
    for i in 1:length(ps3)-1
        arrows2d!(ax3, ps3[i], ps3[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax3, (ps3[i][1] + ps3[i+1][1]) / 2 - .5, ps3[i][2], text=text_virtual_var[i], color=:black, fontsize=lbsize)
    end

    # Display and save the figure
    display(fig)
    save("/Users/berger/Documents/latex/pics/mw_Laurent_figure_redo_only_underlying.png", fig)










    # virtual increments for the sole last observations of the first characteristic
    ps1=Point2f.([(t, 0) for t in vcat(0., inspection_dates[I_ind1[2:end]])])
    text_obs_var = [L"Z_1^{(1)}", L"Z_2^{(1)}", L"Z_3^{(1)}", L"\Delta Y_{4, 2}^{(1)}"]
    for i in 1:length(ps1)-1
        arrows2d!(ax1, ps1[i], ps1[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax1, (ps1[i][1] + ps1[i+1][1]) / 2 - .5, 0., text=text_obs_var[i], color=:black, fontsize=lbsize - 5)
    end

    # virtual increments for the sole last observations of the second characteristic
    ps2=Point2f.([(t, 0) for t in vcat(0., inspection_dates[I_ind2[2:end]])])
    text_obs_var = [L"\Delta Y_{1, 2}^{(2)}", L"\Delta Y_{1, 3}^{(2)}", L"Z_1^{(2)}", L"\Delta Y_{2, 2}^{(2)}"]
    for i in 1:length(ps2)-1
        arrows2d!(ax2, ps2[i], ps2[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax2, (ps2[i][1] + ps2[i+1][1]) / 2 - .5, 0., text=text_obs_var[i], color=:black, fontsize=lbsize - 5)
    end








    # Axis definition
    ax1 = Axis(fig[1, 1], ylabel = "Degradation level", ylabelsize=lbsize2, xlabel = "Time", xlabelsize=lbsize2, xgridvisible=false)

    # Main Wiener process trajectory
    ind1 = lines!(ax1, inspection_dates, X[:ind1], color=:blue, linewidth=ind_size)
    ind2 = lines!(ax1, inspection_dates, X[:ind2], color=:red, linewidth=ind_size)

    # Maintenance dates illustration with dashed colored vertical lines
    maint_type1 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[1]], linestyle=:dash, color=:green, linewidth=maint_vsize)
    maint_type2 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[2]], linestyle=:dash, color=:magenta, linewidth=maint_vsize)
    maint_type3 = vlines!(ax1, [τ[i] for i in eachindex(τ) if maintenances[i, "TYPE"] == maint_types[3]], linestyle=:dash, color=:brown, linewidth=maint_vsize)

    ylims!(ax1, -2.5, 35.)

    # Add observation points with red color and bigger markersize
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind1], X[:ind1][I_ind1], color=:black, markersize=20.)
    observations_ind1 = scatter!(ax1, inspection_dates[I_ind2], X[:ind2][I_ind2], color=:black, markersize=20.)
    vlines!(ax1, inspection_dates[I], color=:grey, linestyle=:dash, linewidth=1., alpha=0.8)

    # Add text for number of observations
    text!(ax1, (0. + τ[1]) / 2 - 1., 15., text=L"\mathcal{N}_1 = 2", color=:black, fontsize=lbsize)
    text!(ax1, (τ[1] + τ[2]) / 2 - .5, 15., text=L"\mathcal{N}_2 = 1", color=:black, fontsize=lbsize)
    text!(ax1, (τ[2] + τ[3]) / 2 - .5, 15., text=L"\mathcal{N}_3 = 0", color=:black, fontsize=lbsize)
    text!(ax1, (τ[3] + τ[4]) / 2 - .5, 15., text=L"\mathcal{N}_4 = 1", color=:black, fontsize=lbsize)
    text!(ax1, (τ[4] + T) / 2 - 1., 15., text=L"\mathcal{N}_5 = 3", color=:black, fontsize=lbsize)

    #all virtual increments
    ps=Point2f.([(t, 0) for t in sort(vcat(0., inspection_dates[I], τ))])
    text_virtual_var = [L"\Delta X_{1, 1}^{(1)}", L"\Delta X_{1, 2}^{(1)}", L"\Delta X_{1, 3}^{(1)}", L"\Delta X_{2, 1}^{(1)}", L"\Delta X_{2, 2}^{(1)}", L"\Delta X_{3, 1}^{(1)}", L"\Delta X_{4, 1}^{(1)}", L"\Delta X_{4, 2}^{(1)}", L"\Delta X_{5, 1}^{(1)}", L"\Delta X_{5, 2}^{(1)}", L"\Delta X_{5, 3}^{(1)}"]
    for i in 1:length(ps)-1
        arrows2d!(ax1, ps[i], ps[i+1],
        argmode = :endpoint,
        tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
        )
        text!(ax1, (ps[i][1] + ps[i+1][1]) / 2 - .5, -2, text=text_virtual_var[i], color=:black, fontsize=lbsize - 5)
    end

    # virtual increments for the sole last observations of the second characteristic
    #ps=Point2f.([(t, 0) for t in inspection_dates[I][end-2:end]])
    #for i in 1:length(ps)-1
    #    arrows2d!(ax1, ps[i], ps[i+1],
    #    argmode = :endpoint,
    #    tail = Point2f[(0, 0), (1, -0.5), (1, 0.5)], taillength = 8
    #    )
    #    text!(ax1, (ps[i][1] + ps[i+1][1]) / 2 - .5, -2, text=text_virtual_var[i], color=:black, fontsize=lbsize - 5)
    #end
I
    # Display and save the figure
    display(fig)