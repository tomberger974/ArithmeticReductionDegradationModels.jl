function tests(true_mvw::MvWienerAR, degradationdata::DegradationData, N::Int64; n_seed = 1, show_time = false)
    estimations = Vector{MvWienerAR}(undef, N)
    Random.seed!(n_seed)

    if show_time
        t1 = time()
    end

    Threads.@threads for i in 1:N
        degradationdata_i = rand(true_mvw, degradationdata)

        estimations[i] = fit_mle(true_mvw, degradationdata_i)
    
        i == 42 ? println(degradationdata_i) : nothing
    end

    if show_time
        println("Elapsed time: ", time() - t1)
    end

    return estimations
end

function boxplot_drift!(fig::Figure, estimations::Vector{MvWienerAR})
    indicators = sort!(collect(keys(estimations[1].drift)), by=string)

    # Drift estimations vectors
    vec_drift = [param.(estimations, :drift; sel = indicator) for indicator in indicators]

    # Drift boxplots
    drift_axis = Vector{Axis}(undef, length(indicators))
    for i in eachindex(indicators)
        drift_axis[i] = Axis(fig[1,i]
            , xticklabelsvisible = false
            , xticksvisible = false
            , title = String(indicators[i])
            )
        boxplot!(drift_axis[i], ones(length(vec_drift[i])), vec_drift[i])
    end
    linkyaxes!(drift_axis...)
    
    return nothing
end


function boxplot_covariance!(fig::Figure, estimations::Vector{MvWienerAR})
    indicators = sort!(collect(keys(estimations[1].drift)), by=string)
    covariance_keys = [(ind1, ind2) for ind1 in indicators for ind2 in indicators]
    
    # Variance estimations vectors
    vec_cov = Dict([key => param.(estimations, :covariances, sel = key) for key in covariance_keys])

    # Variance boxplots
    cov_axis = Array{Axis}(undef, length(indicators), length(indicators))
    for (i, ind1) in enumerate(indicators)
        for (j, ind2) in enumerate(indicators)
        cov_axis[i, j] = Axis(fig[i,j]
            , xticklabelsvisible = false
            , xticksvisible = false
            , title = "Cov("*String(ind1)*","*String(ind2)*")"
            )
        boxplot!(cov_axis[i, j], ones(length(vec_cov[(ind1, ind2)])), vec_cov[(ind1, ind2)])
        end
        linkyaxes!(cov_axis[i, :]...)
    end

    linkyaxes!(cov_axis[:, 1]...)

    return nothing
end

function boxplot_efficiency!(fig::Figure, estimations::Vector{MvWienerAR})
    efficiency_keys = sort!(collect(keys(estimations[1].efficiencies)), by=key -> (string(key[1]), string(key[2])))
    indicators = unique([key[1] for key in efficiency_keys])
    maintenance_types = unique([key[2] for key in efficiency_keys])

    # Variance estimations vectors
    vec_eff = Dict([key => getproperty.(param.(estimations, :efficiencies, sel = key), :value) for key in efficiency_keys])

    # Variance boxplots
    eff_axis = Array{Axis}(undef, length(indicators), length(maintenance_types))
    for (i, ind) in enumerate(indicators)
        for (j, maint_type) in enumerate(maintenance_types)
        eff_axis[i, j] = Axis(fig[i,j]
            , xticklabelsvisible = false
            , xticksvisible = false
            , title = String(ind)*"/"*String(maint_type)
            )
        boxplot!(eff_axis[i, j], ones(length(vec_eff[(ind, maint_type)])), vec_eff[(ind, maint_type)])
        end
    linkyaxes!(eff_axis[i, :]...)
    end

    linkyaxes!(eff_axis[:, 1]...)

    return nothing
end