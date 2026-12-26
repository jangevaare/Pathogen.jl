module QuestionDiagnostics

using DataFrames, Statistics
import MCMCDiagnosticTools as Diagnostics
import Pathogen: ParticleFit, posterior_estimates
import Plots

function elapsed_time(seconds)
    seconds === nothing && return missing
    isfinite(seconds) && seconds > 0 || throw(ArgumentError("Use positive elapsed seconds"))
    return Float64(seconds)
end

diagnostic_value(x) = ismissing(x) || isnan(x) ? missing : x

function series_precision(x; binary=false, tail=false, sparse=false)
    constant = allequal(x)
    if !constant && all(allequal,eachcol(x))
        # The chains disagree and none moved. Rank normalization can
        # introduce roundoff into a theoretically zero within-chain variance.
        return (; status=:stalled, rhat=Inf, bulk_ess=missing, tail_ess=missing, mcse=missing)
    end
    status = constant ? :constant : size(x,1) < 6 ? :short : sparse ? :sparse : :estimated
    if status in (:constant,:short)
        return (; status, rhat=missing, bulk_ess=missing, tail_ess=missing, mcse=missing)
    end
    maxlag = min(2500,size(x,1) ÷ 2 - 1)
    # Use the rank-normalized bulk statistic for a binary indicator. Folding
    # it at a midpoint median makes the entire series constant.
    diagnostic = Diagnostics.ess_rhat(x; kind=binary ? :bulk : :rank, maxlag)
    rhat = if size(x,2) < 2
        missing
    elseif !binary && ismissing(diagnostic_value(diagnostic.rhat))
        diagnostic_value(Diagnostics.rhat(x;kind=:bulk))
    else
        diagnostic_value(diagnostic.rhat)
    end
    sparse && return (; status, rhat, bulk_ess=missing, tail_ess=missing, mcse=missing)
    bulk_ess = diagnostic_value(diagnostic.ess)
    tail_ess = tail ? diagnostic_value(Diagnostics.ess(x; kind=:tail, maxlag)) : missing
    mcse = diagnostic_value(Diagnostics.mcse(x; kind=mean, maxlag))
    return (; status, rhat, bulk_ess, tail_ess, mcse)
end

function sparse_indicator(x, minimum)
    return any(col -> min(count(isone,col),count(iszero,col)) < minimum,eachcol(x))
end

"""
    chain_precision(rows; seconds=nothing, min_occurrences=10, sweeps=nothing)

Read retained `question_draws` rows from MCMC or a tempered run. The chains
must have matching, regularly spaced saved sweeps. Select a common range
with `sweeps` when each chain contains every sweep in that range. The
threshold applies to counts of defined answers and the two outcomes of
indicators. Sparse traces may have R̂. Their ESS and MCSE are undefined.
"""
function chain_precision(rows; seconds=nothing, min_occurrences::Integer=10, sweeps=nothing)
    isempty(rows) && throw(ArgumentError("Supply saved answers for at least one question"))
    min_occurrences > 0 || throw(ArgumentError("Use a positive occurrence threshold"))
    sweeps === nothing || sweeps isa AbstractRange{<:Integer} && !isempty(sweeps) && step(sweeps) > 0 ||
        throw(ArgumentError("Choose an increasing range of saved sweeps"))
    elapsed = elapsed_time(seconds)
    summary, by_chain = DataFrame(), DataFrame()
    for question in groupby(sort(rows,[:index,:chain,:sweep]),:index)
        label = (index=first(question.index), question=first(question.question),
                 estimator=first(question.estimator))
        groups = groupby(question,:chain)
        chains = sweeps === nothing ? groups : [filter(:sweep => in(sweeps),chain) for chain in groups]
        clock = sweeps === nothing ? first(chains).sweep : sweeps
        gaps = diff(clock)
        all(chain -> chain.sweep == clock,chains) &&
            (isempty(gaps) || first(gaps) > 0 && allequal(gaps)) || throw(ArgumentError(
                "Use matching, regularly spaced saved sweeps or supply a range saved by every chain"))
        values = hcat((chain.value for chain in chains)...)
        present = Float64.(.!ismissing.(values))
        occurrence = mean(present)
        used, draws = count(isone,present), length(values)
        observed = collect(skipmissing(values))
        estimate = isempty(observed) ? missing : mean(observed)
        for chain in chains
            v = chain.value
            observed_chain = collect(skipmissing(v))
            n = length(observed_chain)
            pairs = zip(v,Iterators.drop(v,1))
            presence_changes = count(p -> ismissing(first(p)) != ismissing(last(p)),pairs)
            value_changes = count(p -> !any(ismissing,p) && first(p) != last(p),pairs)
            push!(by_chain,(; label..., chain=first(chain.chain), used=n, draws=length(v),
                            occurrence=n/length(v), estimate=n == 0 ? missing : mean(observed_chain),
                            presence_changes, value_changes); cols=:union, promote=true)
        end

        denominator = series_precision(present;binary=true,sparse=sparse_indicator(present,min_occurrences))
        diagnostic_series = occurrence == 1 ? :value : :ratio_influence
        if ismissing(estimate)
            answer = (; status=:absent, rhat=missing, bulk_ess=missing, tail_ess=missing, mcse=missing)
        else
            conditional = occurrence < 1
            binary = all(v -> iszero(v) || isone(v),observed)
            sparse = any(col -> count(isone,col) < min_occurrences,eachcol(present)) ||
                binary && any(col -> min(count(==(0.),skipmissing(col)),
                                         count(==(1.),skipmissing(col))) < min_occurrences,eachcol(values))
            x = conditional ? (coalesce.(values,estimate) .- estimate) ./ occurrence : Float64.(values)
            answer = series_precision(x;binary=binary && !conditional,tail=!binary && !conditional,sparse)
        end
        push!(summary,(; label..., estimate, occurrence, used, draws, diagnostic_series,
                        estimate_status=answer.status, answer.rhat, answer.bulk_ess, answer.tail_ess,
                        answer.mcse, occurrence_status=denominator.status,
                        occurrence_rhat=denominator.rhat, occurrence_bulk_ess=denominator.bulk_ess,
                        occurrence_mcse=denominator.mcse, elapsed_seconds=elapsed,
                        bulk_ess_per_second=answer.bulk_ess/elapsed,
                        occurrence_ess_per_second=denominator.bulk_ess/elapsed); cols=:union, promote=true)
    end
    return (; summary, by_chain)
end

function select_question(rows,index)
    selected = filter(:index => ==(index),rows)
    isempty(selected) && throw(ArgumentError("No rows for question $index"))
    return selected
end

"""Plot a question's saved answers and their presence on the original sweeps."""
function question_trace(rows,index::Integer)
    selected = sort(select_question(rows,index),[:chain,:sweep])
    chains = groupby(selected,:chain)
    # A side legend shortens only the top axis and misaligns equal sweeps.
    answer = Plots.plot(; title=first(selected.question),ylabel="Answer",
                        legend=:outerbottom,legend_column=min(length(chains),4))
    presence = Plots.plot(; xlabel="Saved sweep",yticks=([0,1],["Undefined","Defined"]),
                         ylims=(-0.32,1.32),legend=false)
    palette = ("#0072B2", "#D55E00", "#008568", "#A64D79")
    styles = (:solid, :dash, :dot, :dashdot)
    # Cycle shapes independently so chain 5 remains distinct from chain 1.
    markers = (:circle, :utriangle, :rect, :diamond, :cross, :dtriangle, :xcross)
    spacing = min(0.16, 0.4 / max(1,length(chains)-1))
    for (j,chain) in enumerate(chains)
        point = (color=palette[mod1(j,length(palette))],markershape=markers[mod1(j,length(markers))],
                 markersize=3,markerstrokewidth=0.4)
        # A line alone hides a single defined answer between two gaps.
        Plots.plot!(answer,chain.sweep,coalesce.(chain.value,NaN);
                    point...,linestyle=styles[mod1(j,length(styles))],label="Chain $(first(chain.chain))")
        # Separate chains within each category, keeping sweep numbers exact.
        offset = ((length(chains)+1)/2 - j) * spacing
        Plots.scatter!(presence,chain.sweep,(.!ismissing.(chain.value)) .+ offset; point...)
    end
    return Plots.plot(answer,presence;layout=(2,1),link=:x,size=(760,480))
end

function particle_cdf(rows)
    defined = sort(rows[.!ismissing.(rows.value) .& isfinite.(rows.logweight),:],:value)
    isempty(defined) && return (; support=Float64[], probability=Float64[], log_occurrence=-Inf)
    values = Float64.(defined.value)
    peak = maximum(defined.logweight)
    cumulative = cumsum(exp.(defined.logweight .- peak))
    total = last(cumulative)
    # Keep the complete jump at a shared value, including binary answers.
    jumps = [i for i in eachindex(values) if i == length(values) || values[i] != values[i+1]]
    return (; support=values[jumps], probability=cumulative[jumps] ./ total,
            log_occurrence=min(0.,peak+log(total)))
end

"""Plot the weighted CDF of a particle question and label its undefined mass."""
function particle_distribution(rows,index::Integer)
    selected = select_question(rows,index)
    curve = particle_cdf(selected)
    label = first(selected.question)
    if isempty(curve.support)
        return Plots.plot(; title="$label\nNo defined answers with positive weight",framestyle=:none)
    end
    occurrence = exp(curve.log_occurrence)
    defined = occurrence < 0.001 ? "Defined log mass $(round(curve.log_occurrence;digits=2))" :
                                  "Defined mass $(round(occurrence;sigdigits=3))"
    undefined = round(max(0.,-expm1(curve.log_occurrence));sigdigits=3)
    title = "$label\n$defined | Undefined mass $undefined"
    return Plots.plot([first(curve.support);curve.support],[0.;curve.probability];
                      title,xlabel="Answer",ylabel="Conditional cumulative probability",
                      color="#0072B2",linewidth=2,legend=false,seriestype=:steppost,ylims=(0.,1.02))
end

"""
    particle_precision(runs, questions; seconds=nothing)

Compare independent particle fits to the same model and data. Give each
fit the same total weight and pool its defined mass and the corresponding
weighted answers. A fit with no defined answer contributes zero to both.
Estimate MCSE using the fit-level influence on this conditional ratio.
`seconds` gives the production sampling time for each fit. The helper
times extraction and adds it to the supplied time.
"""
function particle_precision(runs::AbstractVector{<:ParticleFit},questions; seconds=nothing)
    isempty(runs) && throw(ArgumentError("Supply at least one particle fit"))
    elapsed = seconds === nothing ? fill(missing,length(runs)) : elapsed_time.(seconds)
    length(elapsed) == length(runs) || throw(ArgumentError("Supply one elapsed time per fit"))
    by_fit = DataFrame()
    for (i,run) in enumerate(runs)
        extracted = @timed posterior_estimates(run,questions)
        estimates = extracted.value
        insertcols!(estimates,1,:fit => fill(i,nrow(estimates)),:index => collect(1:nrow(estimates)))
        estimates[!,:extraction_seconds] = fill(extracted.time,nrow(estimates))
        estimates[!,:elapsed_seconds] = fill(elapsed[i]+extracted.time,nrow(estimates))
        append!(by_fit,estimates;promote=true)
    end
    summary = DataFrame()
    for q in groupby(by_fit,:index)
        pooled = pool_particle_answers(q.estimate,q.log_occurrence)
        push!(summary,(; index=first(q.index), question=first(q.question), fits=length(runs),
                        pooled...);
              cols=:union, promote=true)
    end
    return (; summary, by_fit)
end

function replicate_mcse(x)
    return length(x) > 1 && !allequal(x) ? std(x)/sqrt(length(x)) : missing
end

function pool_particle_answers(estimates,logs)
    defined_fits = count(isfinite,logs)
    defined_fits == 0 && return (; defined_fits, pooled_estimate=missing, pooled_mcse=missing,
                                 mean_occurrence=0., log_mean_occurrence=-Inf,
                                 relative_occurrence_mcse=missing)
    peak = maximum(logs)
    mass = exp.(logs .- peak)
    average_mass = mean(mass)
    log_mean_occurrence = peak + log(average_mass)
    relative_occurrence_mcse = replicate_mcse(mass)/average_mass
    values = coalesce.(estimates,0.)
    scale = max(1.,maximum(abs,values))
    scaled = values ./ scale
    center = clamp(sum(mass .* scaled)/sum(mass),-1.,1.)
    pooled_estimate = center*scale
    # Only fits carry independent information for this error calculation.
    influence = mass .* (scaled .- center) ./ average_mass
    pooled_mcse = count(>(0.),mass) > 1 ? replicate_mcse(influence)*scale : missing
    return (; defined_fits, pooled_estimate, pooled_mcse, mean_occurrence=exp(log_mean_occurrence),
            log_mean_occurrence, relative_occurrence_mcse)
end

end
