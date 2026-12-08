using Pkg

Pkg.activate(".")

using Revise

using ArithmeticReductionDegradationModels
import ArithmeticReductionDegradationModels as ARD

using DataFrames
using LinearAlgebra
using Random
using CairoMakie
using JLD2

# Total number of simulations N
N = 5000



################## SIMULATIONS 1 ###############################################################################

### PARAMETERS AND SETTINGS OF THE SIMULATIONS ###
# Names of the indicators and the maintenance types
indicators = [:ind1, :ind2]
maintenance_types = ["P"]

# Parameters of the multidimensional wiener process
μ = Dict(:ind1 => 1., :ind2 => 2.)
c11, c22 = .4, .2
cor12 = .2
c12 = cor12 * (sqrt(c11) * sqrt(c22))
Σ = Dict((:ind1, :ind1) => c11, (:ind2, :ind2) => c22, (:ind1, :ind2) => c12, (:ind2, :ind1) => c12)

# Maintenance parameters for ARD models
ρ = Dict((:ind1, "P") => ARD.Efficiency(.5, ARD.ARDinf()), (:ind2, "P") => ARD.Efficiency(.5, ARD.ARDinf()))

# Instantiate the Multivariate Wiener ARD process
true_mvw = ARD.MvWienerAR(drift = μ, covariances = Σ, efficiencies = ρ)

# Instantiate the data
τ_types = ["P" for _ in 1:5]
degradationdata = ARD.DegradationData(true_mvw; nb_maint = 10, nb_inspec_per_IMI = 3, deletion=false, before=false, after = false)

# Simulations and estimaion on each simulation
# estimations = ARD.tests(true_mvw, degradationdata, N; n_seed = 3, show_time = true)

# Save everything on a jdl2
# jldsave("multidim_simu1.jld2"; estimations)
estimations_simu1 = load("multidim_simu1.jld2", "estimations")

### BOXPLOTS TO REPRESENT THE ESTIMATIONS

# Drift boxplots
boxplot_drift_simu1 = Figure()
ARD.boxplot_drift!(boxplot_drift_simu1, estimations_simu1)
ylims!(0., 2.5)
boxplot_drift_simu1
save("/Users/berger/Documents/latex/pics//mw_simu1_drift_box.png", boxplot_drift_simu1)

# Covariance boxplots
boxplot_cov_simu1 = Figure()
ARD.boxplot_covariance!(boxplot_cov_simu1, estimations_simu1)
ylims!(-.2, 1.)
boxplot_cov_simu1
save("/Users/berger/Documents/latex/pics//mw_simu1_cov_box.png", boxplot_cov_simu1)

# Efficiency boxplots
boxplot_eff_simu1 = Figure()
ARD.boxplot_efficiency!(boxplot_eff_simu1, estimations_simu1)
ylims!(0., 1.)
boxplot_eff_simu1
save("/Users/berger/Documents/latex/pics//mw_simu1_rho_box.png", boxplot_eff_simu1)

################################################################################################################



################## SIMULATIONS 2 ###############################################################################

### PARAMETERS AND SETTINGS OF THE SIMULATIONS ###
# Names of the indicators and the maintenance types
indicators = [:ind1, :ind2]
maintenance_types = ["P"]

# Parameters of the multidimensional wiener process
μ = Dict(:ind1 => 1., :ind2 => 2.)
c11, c22 = .4, .2
cor12 = .2
c12 = cor12 * (sqrt(c11) * sqrt(c22))
Σ = Dict((:ind1, :ind1) => c11, (:ind2, :ind2) => c22, (:ind1, :ind2) => c12, (:ind2, :ind1) => c12)

# Maintenance parameters for ARD models
ρ = Dict((:ind1, "P") => ARD.Efficiency(.5, ARD.ARDinf()), (:ind2, "P") => ARD.Efficiency(.5, ARD.ARDinf()))

# Instantiate the Multivariate Wiener ARD process
true_mvw = ARD.MvWienerAR(drift = μ, covariances = Σ, efficiencies = ρ)

# Instantiate the data
τ_types = ["P" for _ in 1:5]
degradationdata = ARD.DegradationData(true_mvw; nb_maint = 10, nb_inspec_per_IMI = 3, deletion=false, before=false, after = false)
filter!(row -> (row.TYPE == :ind2 || row.DATE % 4 ∉ [1., 3.]), degradationdata.degradations)

# Simulations and estimaion on each simulation
# estimations = ARD.tests(true_mvw, degradationdata, N; n_seed = 4, show_time = true)

# Save everything on a jdl2
# jldsave("multidim_simu2.jld2"; estimations)
estimations_simu2 = load("multidim_simu2.jld2", "estimations")

### BOXPLOTS TO REPRESENT THE ESTIMATIONS

# Drift boxplots
boxplot_drift_simu2 = Figure()
ARD.boxplot_drift!(boxplot_drift_simu2, estimations_simu2)
ylims!(0, 2.5)
boxplot_drift_simu2
save("/Users/berger/Documents/latex/pics//mw_simu2_drift_box.png", boxplot_drift_simu2)

# Covariance boxplots
boxplot_cov_simu2 = Figure()
ARD.boxplot_covariance!(boxplot_cov_simu2, estimations_simu2)
ylims!(-.2, 1.)
boxplot_cov_simu2
save("/Users/berger/Documents/latex/pics//mw_simu2_cov_box.png", boxplot_cov_simu2)

# Efficiency boxplots
boxplot_eff_simu2 = Figure()
ARD.boxplot_efficiency!(boxplot_eff_simu2, estimations_simu2)
ylims!(0., 1.)
boxplot_eff_simu2
save("/Users/berger/Documents/latex/pics//mw_simu2_rho_box.png", boxplot_eff_simu2)

################################################################################################################



################## SIMULATIONS 3 ###############################################################################

### PARAMETERS AND SETTINGS OF THE SIMULATIONS ###
# Names of the indicators and the maintenance types
indicators = [:ind1, :ind2]
maintenance_types = ["P"]

# Parameters of the multidimensional wiener process
μ = Dict(:ind1 => 1., :ind2 => 2.)
c11, c22 = .4, .2
cor12 = .5
c12 = cor12 * (sqrt(c11) * sqrt(c22))
Σ = Dict((:ind1, :ind1) => c11, (:ind2, :ind2) => c22, (:ind1, :ind2) => c12, (:ind2, :ind1) => c12)

# Maintenance parameters for ARD models
ρ = Dict((:ind1, "P") => ARD.Efficiency(.5, ARD.ARDinf()), (:ind2, "P") => ARD.Efficiency(.5, ARD.ARDinf()))

# Instantiate the Multivariate Wiener ARD process
true_mvw = ARD.MvWienerAR(drift = μ, covariances = Σ, efficiencies = ρ)

# Instantiate the data
τ_types = ["P" for _ in 1:5]
degradationdata = ARD.DegradationData(true_mvw; nb_maint = 10, nb_inspec_per_IMI = 3, deletion=false, before=false, after = false)
filter!(row -> (row.TYPE == :ind2 || row.DATE % 4 ∉ [1., 3.]), degradationdata.degradations)

# Simulations and estimaion on each simulation
# estimations = ARD.tests(true_mvw, degradationdata, N; n_seed = 4, show_time = true)

# Save everything on a jdl2
# jldsave("multidim_simu3.jld2"; estimations)
estimations_simu3 = load("multidim_simu3.jld2", "estimations")

### BOXPLOTS TO REPRESENT THE ESTIMATIONS

# Drift boxplots
boxplot_drift_simu3 = Figure()
ARD.boxplot_drift!(boxplot_drift_simu3, estimations_simu3)
ylims!(0, 2.5)
boxplot_drift_simu3
save("/Users/berger/Documents/latex/pics//mw_simu3_drift_box.png", boxplot_drift_simu3)

# Covariance boxplots
boxplot_cov_simu3 = Figure()
ARD.boxplot_covariance!(boxplot_cov_simu3, estimations_simu3)
ylims!(-.2, 1.)
boxplot_cov_simu3
save("/Users/berger/Documents/latex/pics//mw_simu3_cov_box.png", boxplot_cov_simu3)

# Efficiency boxplots
boxplot_eff_simu3 = Figure()
ARD.boxplot_efficiency!(boxplot_eff_simu3, estimations_simu3)
ylims!(0., 1.)
boxplot_eff_simu3
save("/Users/berger/Documents/latex/pics//mw_simu3_rho_box.png", boxplot_eff_simu3)

################################################################################################################



################## SIMULATIONS 4 ###############################################################################

### PARAMETERS AND SETTINGS OF THE SIMULATIONS ###
# Names of the indicators and the maintenance types
indicators = [:ind1, :ind2]
maintenance_types = ["P"]

# Parameters of the multidimensional wiener process
μ = Dict(:ind1 => 1., :ind2 => 2.)
c11, c22 = .4, .2
cor12 = .6
c12 = cor12 * (sqrt(c11) * sqrt(c22))
Σ = Dict((:ind1, :ind1) => c11, (:ind2, :ind2) => c22, (:ind1, :ind2) => c12, (:ind2, :ind1) => c12)

# Maintenance parameters for ARD models
ρ = Dict((:ind1, "P") => ARD.Efficiency(.5, ARD.ARDinf()), (:ind2, "P") => ARD.Efficiency(.5, ARD.ARDinf()))

# Instantiate the Multivariate Wiener ARD process
true_mvw = ARD.MvWienerAR(drift = μ, covariances = Σ, efficiencies = ρ)

# Instantiate the data
τ_types = ["P" for _ in 1:5]
degradationdata = ARD.DegradationData(true_mvw; nb_maint = 10, nb_inspec_per_IMI = 3, deletion=false, before=false, after = false)
filter!(row -> (row.TYPE == :ind2 || row.DATE % 4 ∉ [1., 3.]), degradationdata.degradations)

# Simulations and estimaion on each simulation
estimations = ARD.tests(true_mvw, degradationdata, N; n_seed = 4, show_time = true)

# Save everything on a jdl2
jldsave("multidim_simu4.jld2"; estimations)
estimations_simu4 = load("multidim_simu4.jld2", "estimations")

### BOXPLOTS TO REPRESENT THE ESTIMATIONS

# Drift boxplots
boxplot_drift_simu4 = Figure()
ARD.boxplot_drift!(boxplot_drift_simu4, estimations_simu4)
ylims!(0., 2.5)
boxplot_drift_simu4
save("/Users/berger/Documents/latex/pics//mw_simu4_drift_box.png", boxplot_drift_simu4)

# Covariance boxplots
boxplot_cov_simu4 = Figure()
ARD.boxplot_covariance!(boxplot_cov_simu4, estimations_simu4)
ylims!(-.2, 1.)
boxplot_cov_simu4
save("/Users/berger/Documents/latex/pics//mw_simu4_cov_box.png", boxplot_cov_simu4)

# Efficiency boxplots
boxplot_eff_simu4 = Figure()
ARD.boxplot_efficiency!(boxplot_eff_simu4, estimations_simu4)
ylims!(0., 1.)
boxplot_eff_simu4
save("/Users/berger/Documents/latex/pics//mw_simu4_rho_box.png", boxplot_eff_simu4)

################################################################################################################



################## SIMULATIONS 4 ###############################################################################

### PARAMETERS AND SETTINGS OF THE SIMULATIONS ###
# Names of the indicators and the maintenance types
indicators = [:ind1, :ind2]
maintenance_types = ["P"]

# Parameters of the multidimensional wiener process
μ = Dict(:ind1 => 1., :ind2 => 2.)
c11, c22 = .4, .2
cor12 = .9
c12 = cor12 * (sqrt(c11) * sqrt(c22))
Σ = Dict((:ind1, :ind1) => c11, (:ind2, :ind2) => c22, (:ind1, :ind2) => c12, (:ind2, :ind1) => c12)

# Maintenance parameters for ARD models
ρ = Dict((:ind1, "P") => ARD.Efficiency(.5, ARD.ARDinf()), (:ind2, "P") => ARD.Efficiency(.5, ARD.ARDinf()))

# Instantiate the Multivariate Wiener ARD process
true_mvw = ARD.MvWienerAR(drift = μ, covariances = Σ, efficiencies = ρ)

# Instantiate the data
τ_types = ["P" for _ in 1:5]
degradationdata = ARD.DegradationData(true_mvw; nb_maint = 10, nb_inspec_per_IMI = 3, deletion=false, before=false, after = false)
filter!(row -> (row.TYPE == :ind2 || row.DATE % 4 ∉ [1., 3.]), degradationdata.degradations)

# Simulations and estimaion on each simulation
# estimations = ARD.tests(true_mvw, degradationdata, N; n_seed = 4, show_time = true)

# Save everything on a jdl2
# jldsave("multidim_simu5.jld2"; estimations)
estimations_simu5 = load("multidim_simu5.jld2", "estimations")

### BOXPLOTS TO REPRESENT THE ESTIMATIONS

# Drift boxplots
boxplot_drift_simu5 = Figure()
ARD.boxplot_drift!(boxplot_drift_simu5, estimations_simu5)
ylims!(0, 2.5)
boxplot_drift_simu5
save("/Users/berger/Documents/latex/pics//mw_simu5_drift_box.png", boxplot_drift_simu5)

# Covariance boxplots
boxplot_cov_simu5 = Figure()
ARD.boxplot_covariance!(boxplot_cov_simu5, estimations_simu5)
ylims!(-.2, 1.)
boxplot_cov_simu5
save("/Users/berger/Documents/latex/pics//mw_simu5_cov_box.png", boxplot_cov_simu5)

# Efficiency boxplots
boxplot_eff_simu5 = Figure()
ARD.boxplot_efficiency!(boxplot_eff_simu5, estimations_simu5)
ylims!(0., 1.)
boxplot_eff_simu5
save("/Users/berger/Documents/latex/pics//mw_simu5_rho_box.png", boxplot_eff_simu5)

################################################################################################################



################## SIMULATIONS 4 ###############################################################################

### PARAMETERS AND SETTINGS OF THE SIMULATIONS ###
# Names of the indicators and the maintenance types
indicators = [:ind1, :ind2]
maintenance_types = ["P"]

# Parameters of the multidimensional wiener process
μ = Dict(:ind1 => 1., :ind2 => 2.)
c11, c22 = .4, .2
cor12 = .9
c12 = cor12 * (sqrt(c11) * sqrt(c22))
Σ = Dict((:ind1, :ind1) => c11, (:ind2, :ind2) => c22, (:ind1, :ind2) => c12, (:ind2, :ind1) => c12)

# Maintenance parameters for ARD models
ρ = Dict((:ind1, "P") => ARD.Efficiency(.5, ARD.ARDinf()), (:ind2, "P") => ARD.Efficiency(.5, ARD.ARDinf()))

# Instantiate the Multivariate Wiener ARD process
true_mvw = ARD.MvWienerAR(drift = μ, covariances = Σ, efficiencies = ρ)

# Instantiate the data
τ_types = ["P" for _ in 1:5]
degradationdata = ARD.DegradationData(true_mvw; nb_maint = 10, nb_inspec_per_IMI = 3, deletion=false, before=false, after = false)
filter!(row -> ((row.TYPE == :ind1 && row.DATE % 4 ∉ [1., 3.]) || (row.TYPE == :ind2 && row.DATE % 4 ∉ [2.])), degradationdata.degradations)

# Simulations and estimaion on each simulation
# estimations = ARD.tests(true_mvw, degradationdata, N; n_seed = 4, show_time = true)

# Save everything on a jdl2
# jldsave("multidim_simu6.jld2"; estimations)
estimations_simu6 = load("multidim_simu6.jld2", "estimations")

### BOXPLOTS TO REPRESENT THE ESTIMATIONS

# Drift boxplots
boxplot_drift_simu6 = Figure()
ARD.boxplot_drift!(boxplot_drift_simu6, estimations_simu6)
ylims!(0, 2.5)
boxplot_drift_simu6
save("/Users/berger/Documents/latex/pics//mw_simu6_drift_box.png", boxplot_drift_simu6)

# Covariance boxplots
boxplot_cov_simu6 = Figure()
ARD.boxplot_covariance!(boxplot_cov_simu6, estimations_simu6)
ylims!(-.2, 2.)
boxplot_cov_simu6
save("/Users/berger/Documents/latex/pics//mw_simu6_cov_box.png", boxplot_cov_simu6)

# Efficiency boxplots
boxplot_eff_simu6 = Figure()
ARD.boxplot_efficiency!(boxplot_eff_simu6, estimations_simu6)
ylims!(0., 1.)
boxplot_eff_simu6
save("/Users/berger/Documents/latex/pics//mw_simu6_rho_box.png", boxplot_eff_simu6)

################################################################################################################

