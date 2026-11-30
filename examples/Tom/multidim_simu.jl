using Pkg

Pkg.activate(".")

using Revise

using ArithmeticReductionDegradationModels
import ArithmeticReductionDegradationModels as ARD

using DataFrames
using LinearAlgebra
using Random
using CairoMakie

### PARAMETERS AND SETTINGS OF THE SIMULATIONS ###

# Names of the indicators and the maintenance types
indicators = [:ind1, :ind2]
maintenance_types = ["P"]

# Parameters of the multidimensional wiener process
μ = Dict(:ind1 => 1., :ind2 => 2.)
c11, c22 = .4, .2
c12 = .2 * (sqrt(c11) * sqrt(c22))
Σ = Dict((:ind1, :ind1) => c11, (:ind2, :ind2) => c22, (:ind1, :ind2) => c12, (:ind2, :ind1) => c12)

# Maintenance parameters for ARD models
ρ = Dict((:ind1, "P") => ARD.Efficiency(.5, ARD.ARDinf()), (:ind2, "P") => ARD.Efficiency(.5, ARD.ARDinf()))

# Instantiate the Multivariate Wiener ARD process
true_mvw = ARD.MvWienerAR(drift = μ, covariances = Σ, efficiencies = ρ)

# Instantiate the data
τ_types = ["P" for _ in 1:5]
degradationdata = ARD.DegradationData(true_mvw; nb_maint = 10, nb_inspec_per_IMI = 3, deletion=false, before=false, after = false)
deg = degradationdata.degradations
maint = degradationdata.maintenances

# Choose a total number of simulations N and a random seed for reproductability
N = 5000



############## SIMULATIONS ##################
# estimations = ARD.tests(true_mvw, degradationdata, N; n_seed = 3, show_time = true)
using JLD2
# jldsave("multidim_simu1.jld2"; estimations)
estimations_simu1 = load("multidim_simu1.jld2", "estimations")
#############################################



### PUT EVERYTHING IN VECTORS FOR THEM TO BE MANIPULATED MORE EASILY ###
# Drift estimations vectors
vec_drift1 = ARD.param.(truc, :drift; sel = :ind1)
vec_drift2 = ARD.param.(truc, :drift; sel = :ind2)

# Variance and covariance estimations vectors
vec_cov11 = ARD.param.(truc, :covariances, sel = (:ind1, :ind1))
vec_cov12 = ARD.param.(truc, :covariances, sel = (:ind1, :ind2))
vec_cov21 = ARD.param.(truc, :covariances, sel = (:ind2, :ind1))
vec_cov22 = ARD.param.(truc, :covariances, sel = (:ind2, :ind2))
covariance_keys = [(ind1, ind2) for (i, ind1) in enumerate(indicators) for (j, ind2) in enumerate(indicators) if i <= j]

# Efficiencies estimations vectors
vec_eff1P = getproperty.(ARD.param.(truc, :efficiencies, sel = (:ind1, "P")), :value)
vec_eff2P = getproperty.(ARD.param.(truc, :efficiencies, sel = (:ind2, "P")), :value)

### BOXPLOTS TO REPRESENT THE ESTIMATIONS

# Drift boxplots
boxplot_drift_simu1 = Figure()
ARD.boxplot_drift!(boxplot_drift_simu1, estimations_simu1)
boxplot_drift_simu1
save("/Users/berger/Documents/latex/pics//mw_simu1_drift_box.png", fig)

# Covariance boxplots
boxplot_cov_simu1 = Figure()
ARD.boxplot_covariance!(boxplot_cov_simu1, estimations_simu1)
boxplot_cov_simu1
save("/Users/berger/Documents/latex/pics//mw_simu1_cov_box.png", fig)

# Efficiency boxplots
boxplot_eff_simu1 = Figure()
ARD.boxplot_efficiency!(boxplot_eff_simu1, estimations_simu1)
boxplot_eff_simu1
save("/Users/berger/Documents/latex/pics//mw_simu1_rho_box.png", fig)