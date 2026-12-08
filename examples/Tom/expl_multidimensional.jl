using Pkg
Pkg.activate(".")

using Revise

using ArithmeticReductionDegradationModels
import ArithmeticReductionDegradationModels as ARD

using DataFrames
using LinearAlgebra

indicators = [:ind1, :ind2]
maintenance_types = ["M", "C"]
μ = Dict(ind => 1. for ind in indicators)

c11, c22 = .4, .2
cor12 = .7
c12 = cor12 * (sqrt(c11) * sqrt(c22))
Σ = Dict((:ind1, :ind1) => c11, (:ind2, :ind2) => c22, (:ind1, :ind2) => c12, (:ind2, :ind1) => c12)

ρ = Dict((ind, mt) => ARD.Efficiency(.5, ind == :ind1 ? ARD.ARD1() : ARD.ARDinf()) for ind in indicators, mt in maintenance_types)

mvw = ARD.MvWienerAR(drift = μ, covariances = Σ, efficiencies = ρ)

degradationdata = ARD.DegradationData(mvw; nb_maint = 4, nb_inspec_per_IMI = 5, deletion=false, before=false, after = false)
deg = degradationdata.degradations
maint = degradationdata.maintenances

filter!(row -> row.DATE ∉ maint.DATE, deg)
# filter!(row -> row.NB_MAINTENANCES != 0 || row.TYPE != :ind1, degradationdata.degradations)
ARD.rand!(mvw, degradationdata)

ARD.time_subdivisions(deg, maint)

ARD.ARDmatrix(degradationdata, mvw)
ARD.ARDmatrix(degradationdata, mvw)[:ind1]
# ARD.ARDmatrix(degradationdata, mvw)[:ind2]

ARD.observation_matrix(degradationdata, mvw)
ARD.observation_matrix(degradationdata, mvw)[:ind1]
# ARD.observation_matrix(degradationdata, mvw)[:ind2]

ARD.combine_matrices(degradationdata, mvw)
ARD.combine_matrices(degradationdata, mvw)[:ind1]
# ARD.combine_matrices(degradationdata, mvw)[:ind2]

ARD.observed_correlation_matrix(degradationdata, mvw)
inv(ARD.observed_correlation_matrix(degradationdata, mvw))
ARD.observed_drift(degradationdata, mvw)
ARD.loglikelihood(degradationdata, mvw)

μ2 = Dict(ind => 1. for ind in indicators)

c112, c222 = 1., 1.
cor122 = 0.
c122 = cor122 * (sqrt(c11) * sqrt(c22))
Σ2 = Dict((:ind1, :ind1) => c112, (:ind2, :ind2) => c222, (:ind1, :ind2) => c122, (:ind2, :ind1) => c122)

ρ2 = Dict((ind, mt) => ARD.Efficiency(.0, ind == :ind1 ? ARD.ARD1() : ARD.ARDinf()) for ind in indicators, mt in maintenance_types)

mvw2 = ARD.MvWienerAR(drift = μ2, covariances = Σ2, efficiencies = ρ2)

ARD.loglikelihood(degradationdata, mvw2)
fit_mle(degradationdata, mvw2)
for t in 0.1:.1:1
    μ2 = Dict(ind => 1. for ind in indicators)

    c112, c222 = .0, 0
    cor122 = t
    c122 = cor122 * (sqrt(c11) * sqrt(c22))
    Σ2 = Dict((:ind1, :ind1) => c112, (:ind2, :ind2) => c222, (:ind1, :ind2) => c122, (:ind2, :ind1) => c122)

    ρ2 = Dict((ind, mt) => ARD.Efficiency(.0, ind == :ind1 ? ARD.ARD1() : ARD.ARDinf()) for ind in indicators, mt in maintenance_types)

    mvw2 = ARD.MvWienerAR(drift = μ2, covariances = Σ2, efficiencies = ρ2)

    println("corr = ", t)
    println("and loglikelihood = ", ARD.loglikelihood(degradationdata, mvw2))
end

#ARD1 parameters
wienerARD∞ = WienerARD∞(["M", "C"], 0., 1., [.5, .5])
ARD.fit_mle(wienerARD∞, degradationdata)
loglikelihood(wienerARD∞, [degradationdata], vcat(0., 1., [.5, .5]))


### Test for the insertion functions inside of matrices ###
ins1 = ARD.Insertion(3, 1, 2, .5)
ins2 = ARD.Insertion(5, 1, 3, .5)
ARD.build_block(4, [ins1, ins2])


### Test time_subdivision_tool ###
# Usual case
degradationdata = ARD.DegradationData(mvw; deletion=false, before=false, after = false)
ARD.time_subdivision(degradationdata.degradations, degradationdata.maintenances, 0)
ARD.time_subdivisions(degradationdata.degradations, degradationdata.maintenances; inspec_maint = false)
ARD.time_subdivisions(degradationdata.degradations, degradationdata.maintenances; inspec_maint = true)
# No observations before the first maintenance action
degradationdata = ARD.DegradationData(mvw; deletion=false, before=false, after = false)
filter!(row -> row.NB_MAINTENANCES != 0, degradationdata.degradations)
ARD.time_subdivisions(degradationdata.degradations, degradationdata.maintenances)



### Test for matrix builder ###
# without both before and after
degradationdata = ARD.DegradationData(mvw; K = 2, N_i = 1, τ_types = [maintenance_types[1], maintenance_types[2]], deletion=false, before = false, after = false)
ARD.rand!(mvw, degradationdata)
filter!(row -> row.NB_MAINTENANCES != 0 || row.TYPE != :ind1, degradationdata.degradations)

ARD.ARDmatrix(degradationdata, mvw)
ARD.ARDmatrix(degradationdata, mvw)[:ind1]
ARD.ARDmatrix(degradationdata, mvw)[:ind2]

ARD.observation_matrix(degradationdata, mvw)
ARD.observation_matrix(degradationdata, mvw)[:ind1]
ARD.observation_matrix(degradationdata, mvw)[:ind2]

ARD.combine_matrices(degradationdata, mvw)
ARD.combine_matrices(degradationdata, mvw)[:ind1]
ARD.combine_matrices(degradationdata, mvw)[:ind2]


# with before and after
degradationdata = ARD.DegradationData(mvw; K = 2, N_i = 1, τ_types = [maintenance_types[1], maintenance_types[2]], deletion=false, before=true, after = true)
ARD.rand!(mvw, degradationdata)
filter!(row -> row.NB_MAINTENANCES != 0 || row.TYPE != :ind1, degradationdata.degradations)

ARD.ARDmatrix(degradationdata, mvw)
ARD.ARDmatrix(degradationdata, mvw)[:ind1]
ARD.ARDmatrix(degradationdata, mvw)[:ind2]

ARD.observation_matrix(degradationdata, mvw)
ARD.observation_matrix(degradationdata, mvw)[:ind1]
ARD.observation_matrix(degradationdata, mvw)[:ind2]

ARD.combine_matrices(degradationdata, mvw)
ARD.combine_matrices(degradationdata, mvw)[:ind1]
ARD.combine_matrices(degradationdata, mvw)[:ind2]


# with before only
degradationdata = ARD.DegradationData(mvw; K = 2, N_i = 1, τ_types = [maintenance_types[1], maintenance_types[2]], deletion=false, before=true, after = false)
ARD.rand!(mvw, degradationdata)
filter!(row -> row.NB_MAINTENANCES != 0 || row.TYPE != :ind1, degradationdata.degradations)

ARD.ARDmatrix(degradationdata, mvw)
ARD.ARDmatrix(degradationdata, mvw)[:ind1]
ARD.ARDmatrix(degradationdata, mvw)[:ind2]

ARD.observation_matrix(degradationdata, mvw)
ARD.observation_matrix(degradationdata, mvw)[:ind1]
ARD.observation_matrix(degradationdata, mvw)[:ind2]

ARD.combine_matrices(degradationdata, mvw)
ARD.combine_matrices(degradationdata, mvw)[:ind1]
ARD.combine_matrices(degradationdata, mvw)[:ind2]


# with after only
degradationdata = ARD.DegradationData(mvw; K = 2, N_i = 1, τ_types = ["M", "C"], deletion=false, before=false, after = true)
ARD.rand!(mvw, degradationdata)
filter!(row -> row.NB_MAINTENANCES != 0 || row.TYPE != :ind1, degradationdata.degradations)

ARD.ARDmatrix(degradationdata, mvw)
ARD.ARDmatrix(degradationdata, mvw)[:ind1]
ARD.ARDmatrix(degradationdata, mvw)[:ind2]

ARD.observation_matrix(degradationdata, mvw)
ARD.observation_matrix(degradationdata, mvw)[:ind1]
ARD.observation_matrix(degradationdata, mvw)[:ind2]

ARD.combine_matrices(degradationdata, mvw)
ARD.combine_matrices(degradationdata, mvw)[:ind1]
ARD.combine_matrices(degradationdata, mvw)[:ind2]