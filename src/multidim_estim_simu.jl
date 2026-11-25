function tests(true_mvw::MvWienerAR, degradationdata::DegradationData, N::Int64; n_seed = 1, show_time = false)
    estimations = Vector{MvWienerAR}(undef, N)
    Random.seed!(n_seed)

    if show_time
        t1 = time()
    end

    Threads.@threads for i in 1:N
        degradationdata_i = rand(true_mvw, degradationdata)

        estimations[i] = fit_mle(true_mvw, degradationdata_i)
    end

    if show_time
        println("Elapsed time: ", time() - t1)
    end

    return estimations
end

function boxplot_drift!(fig::Figure, estimations::Vector{MvWienerAR})
    indicators = sort!(collect(keys(estimations[1].drift)), by=string)

    # Drift estimations vectors
    vec_drift = [ARD.param.(estimations, :drift; sel = indicator) for indicator in indicators]

    # Drift boxplots
    drift_axis = Vector{Axis}(undef, length(indicators))
    for i in eachindex(indicators)
        drift_axis[i] = Axis(fig[1,i]
            , xticklabelsvisible = false
            , xticksvisible = false
            , title = String(indicators[i])
            )
        boxplot!(drift_axis[i], ones(length(vec_drift1)),vec_drift1)
        i != firstindex(indicators) ? linkyaxes!(drift_axis[i - 1], drift_axis[i]) : nothing
    end
end


function machin()
    # Variance and covariance estimations vectors
    vec_cov11 = ARD.param.(truc, :covariances, sel = (:ind1, :ind1))
    vec_cov12 = ARD.param.(truc, :covariances, sel = (:ind1, :ind2))
    vec_cov21 = ARD.param.(truc, :covariances, sel = (:ind2, :ind1))
    vec_cov22 = ARD.param.(truc, :covariances, sel = (:ind2, :ind2))

    # Efficiencies estimations vectors
    vec_eff1P = getproperty.(ARD.param.(truc, :efficiencies, sel = (:ind1, "P")), :value)
    vec_eff2P = getproperty.(ARD.param.(truc, :efficiencies, sel = (:ind2, "P")), :value)


    covariance_keys = [(ind1, ind2) for (i, ind1) in enumerate(indicators) for (j, ind2) in enumerate(indicators) if i <= j]
    efficiency_keys = sort!(collect(keys(mvw.efficiencies)), by=key -> (string(key[1]), string(key[2])))

    # Covariances boxplots
    fig = Figure()
        ax11 = Axis(
            fig[1,1],
            xticklabelsvisible = false,
            xticksvisible = false,
            title = L"c^{(1, 1)}"
            )
        ax12 = Axis(
            fig[1,2],
            xticklabelsvisible = false,
            xticksvisible = false,
            title = L"c^{(1, 2)} = c^{(2, 1)}"
            )
        ax21 = Axis(
            fig[2,1],
            xticklabelsvisible = false,
            xticksvisible = false,
            title = L"c^{(1, 2)} = c^{(2, 1)}"
            )

        ax22 = Axis(
            fig[2,2],
            xticklabelsvisible = false,
            xticksvisible = false,
            title = L"c^{(2, 2)}"
            )
        boxplot!(ax11, ones(length(vec_cov11)),vec_cov11)
        boxplot!(ax12, ones(length(vec_cov12)),vec_cov12)
        boxplot!(ax21, ones(length(vec_cov21)),vec_cov21)
        boxplot!(ax22, ones(length(vec_cov22)),vec_cov22)
        linkyaxes!(ax11, ax12, ax21, ax22)

    # Efficiencies boxplots
    fig = Figure()
        ax1 = Axis(
            fig[1,1],
            xticklabelsvisible = false,
            xticksvisible = false,
            title = L"\rho_P^{(1)}"
            )
        ax2 = Axis(
            fig[1,2],
            xticklabelsvisible = false,
            xticksvisible = false,
            title = L"\rho_P^{(2)}"
            )
        boxplot!(ax1, ones(length(vec_eff1P)), vec_eff1P)
        boxplot!(ax2, ones(length(vec_eff2P)), vec_eff2P)
        linkyaxes!(ax1, ax2)
end