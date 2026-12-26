# ---------------------------------------------------------------------------
# Markov-Calibrated Combinatorial Persistence Filtrations & Barcodes (v2.0)
# ---------------------------------------------------------------------------

function _build_fixedrate_rm(data, rr::Real)
    if isdefined(RecurrenceAnalysis, :GlobalRecurrenceRate)
        return RecurrenceAnalysis.RecurrenceMatrix(data, RecurrenceAnalysis.GlobalRecurrenceRate(Float64(rr)))
    else
        return RecurrenceAnalysis.RecurrenceMatrix(data, Float64(rr); fixedrate=true)
    end
end

function _build_fixedrate_jrm(data1, data2, rr::Real)
    if isdefined(RecurrenceAnalysis, :GlobalRecurrenceRate)
        return RecurrenceAnalysis.JointRecurrenceMatrix(data1, data2, RecurrenceAnalysis.GlobalRecurrenceRate(Float64(rr)))
    else
        return RecurrenceAnalysis.JointRecurrenceMatrix(data1, data2, Float64(rr); fixedrate=true)
    end
end

function _extract_motif_pval(entry)
    entry === missing && return NaN
    if entry isa AbstractVector
        return isempty(entry) ? NaN : Float64(entry[1])
    end
    return Float64(entry)
end


"""
    recurrence_persistence_scan(data;
                                data2=nothing,
                                rr_range=collect(0.05:0.05:0.50),
                                window_range=collect(1:15),
                                lmin::Int=2,
                                seqs::String="recurrences",
                                metric::String="determinism",
                                null_model::Symbol=:markov,
                                direction::Symbol=:diagonal,
                                period=nothing,
                                phase_offset::Int=0,
                                theiler::Int=1,
                                tail_method::Symbol=:auto,
                                cov_correction::Symbol=:none,
                                alpha_thresh::Real=0.05)

Compute a **Markov-calibrated combinatorial persistence landscape** across a recurrence-rate
filtration `rr_range`. At each recurrence rate ``RR \\in \\text{rr\\_range}``, builds a fixed-rate
`RecurrenceMatrix` (or `JointRecurrenceMatrix` if `data2 !== nothing`) and runs
[`rqa_moments_test`](@ref) with exact moments and saddle-point tails.

Extracts persistence birth/death intervals (`persistence_intervals`) and total significant
filtration span (`lifespans`) for every window where ``p(RR, w) < \\text{alpha\\_thresh}``.

Returns a `NamedTuple`:
`(rr_range, window_range, z_matrix, p_matrix, log_p_matrix, global_z, global_p, persistence_intervals, lifespans, max_z_by_window, min_p_by_window, alpha_thresh, null_model, direction, metric)`.
"""
function recurrence_persistence_scan(
    data;
    data2=nothing,
    rr_range=collect(0.05:0.05:0.50),
    window_range=collect(1:15),
    lmin::Int=2,
    seqs::String="recurrences",
    metric::String="determinism",
    null_model::Symbol=:markov,
    direction::Symbol=:diagonal,
    period::Union{Nothing, Int}=nothing,
    phase_offset::Int=0,
    theiler::Int=1,
    tail_method::Symbol=:auto,
    cov_correction::Symbol=:none,
    alpha_thresh::Real=0.05
)
    rrs = Float64.(collect(rr_range))
    ws = collect(window_range)
    n_rr = length(rrs)
    n_w = length(ws)
    n_rr >= 1 || throw(ArgumentError("rr_range cannot be empty"))
    n_w >= 1 || throw(ArgumentError("window_range cannot be empty"))

    z_mat = Matrix{Float64}(undef, n_rr, n_w)
    p_mat = Matrix{Float64}(undef, n_rr, n_w)
    lp_mat = Matrix{Float64}(undef, n_rr, n_w)
    global_z = Vector{Float64}(undef, n_rr)
    global_p = Vector{Float64}(undef, n_rr)

    for (ri, rr) in enumerate(rrs)
        rm = data2 === nothing ? _build_fixedrate_rm(data, rr) : _build_fixedrate_jrm(data, data2, rr)
        res = rqa_moments_test(
            rm;
            lmin=lmin,
            window_range=ws,
            seqs=seqs,
            metric=metric,
            null_model=null_model,
            direction=direction,
            period=period,
            phase_offset=phase_offset,
            theiler=theiler,
            tail_method=tail_method,
            cov_correction=cov_correction
        )
        z_mat[ri, :] .= res["ZScores"]
        p_mat[ri, :] .= res["PValues"]
        lp_mat[ri, :] .= res["LogPValues"]
        global_z[ri] = res["Global"].z_score
        global_p[ri] = res["Global"].p_value
    end

    # Extract contiguous birth–death persistence intervals across rr_range for each window
    step_rr = n_rr > 1 ? median(diff(rrs)) : 0.05
    intervals = Vector{Vector{Tuple{Float64, Float64}}}(undef, n_w)
    lifespans = Vector{Float64}(undef, n_w)
    max_z_by_w = Vector{Float64}(undef, n_w)
    min_p_by_w = Vector{Float64}(undef, n_w)

    for wi in 1:n_w
        sig = [isfinite(p_mat[ri, wi]) && p_mat[ri, wi] < alpha_thresh for ri in 1:n_rr]
        iv = Tuple{Float64, Float64}[]
        in_bar = false
        birth = 0.0
        for ri in 1:n_rr
            if sig[ri] && !in_bar
                birth = rrs[ri]
                in_bar = true
            elseif !sig[ri] && in_bar
                death = rrs[ri - 1]
                push!(iv, (birth, death))
                in_bar = false
            end
        end
        if in_bar
            push!(iv, (birth, rrs[end]))
        end
        intervals[wi] = iv
        # Total significant filtration measure (single-point bar counts as one grid step)
        lifespans[wi] = sum(b_d -> max(step_rr, b_d[2] - b_d[1] + step_rr), iv; init=0.0)
        max_z_by_w[wi] = maximum(@view z_mat[:, wi])
        min_p_by_w[wi] = minimum(@view p_mat[:, wi])
    end

    return (
        rr_range = rrs,
        window_range = ws,
        z_matrix = z_mat,
        p_matrix = p_mat,
        log_p_matrix = lp_mat,
        global_z = global_z,
        global_p = global_p,
        persistence_intervals = intervals,
        lifespans = lifespans,
        max_z_by_window = max_z_by_w,
        min_p_by_window = min_p_by_w,
        alpha_thresh = Float64(alpha_thresh),
        null_model = null_model,
        direction = direction,
        metric = metric
    )
end


"""
    plot_persistence_landscape(scan; title_prefix="", plot_size=(1250, 500), z_clip=8.0)

Visualize the output of [`recurrence_persistence_scan`](@ref):
- **Left panel:** Recurrence-rate × window heatmap of calibrated ``Z``-scores (highlighting persistent scales).
- **Right panel:** Significant persistence barcode intervals (``p < \\alpha``) across the recurrence-rate filtration.
"""
function plot_persistence_landscape(scan; title_prefix="", plot_size=(1250, 500), z_clip::Real=8.0)
    rrs = scan.rr_range
    ws = scan.window_range
    z_mat = clamp.(scan.z_matrix, -Float64(z_clip), Float64(z_clip))

    fig = CairoMakie.Figure(size = plot_size)
    if !isempty(title_prefix)
        CairoMakie.Label(fig[0, 1:2], title_prefix, fontsize = 17, font = :bold)
    end

    ax1 = CairoMakie.Axis(
        fig[1, 1],
        title = "Calibrated Z-Score Landscape ($(scan.null_model) null)",
        xlabel = "Recurrence Rate (RR)",
        ylabel = scan.direction == :diagonal ? "Off-diagonal Lag" : "Column Index"
    )
    hm = CairoMakie.heatmap!(ax1, rrs, Float64.(ws), z_mat; colormap = :RdBu, colorrange = (-Float64(z_clip), Float64(z_clip)))
    CairoMakie.Colorbar(fig[1, 1], hm; tellwidth=false, width=12, halign=:right, label="Z-score")

    ax2 = CairoMakie.Axis(
        fig[1, 2],
        title = "Combinatorial Persistence Barcode (p < $(scan.alpha_thresh))",
        xlabel = "Recurrence Rate (RR)",
        ylabel = scan.direction == :diagonal ? "Off-diagonal Lag" : "Column Index",
        limits = (minimum(rrs) - 0.02, maximum(rrs) + 0.02, minimum(ws) - 0.8, maximum(ws) + 0.8)
    )
    for (wi, w) in enumerate(ws)
        for (b, d) in scan.persistence_intervals[wi]
            if d > b
                CairoMakie.lines!(ax2, [b, d], [Float64(w), Float64(w)]; color = :crimson, linewidth = 4)
            end
            CairoMakie.scatter!(ax2, [b, d], [Float64(w), Float64(w)]; color = :crimson, markersize = 7)
        end
    end

    return fig
end


"""
    persistence_motifs(time_series; range = collect(0.1:0.1:0.9), n_windows=10,
                       null_model::Symbol=:iid, method::Symbol=:motifs, lmin::Int=2,
                       tail_method::Symbol=:auto)

Returns curves for p-values vs. recurrence rate in each window.
Supports `null_model=:iid | :markov | :periodic_markov` and `method=:motifs` (longest-run
probabilities) or `method=:moments` (exact BGF/saddle-point determinism test).
"""
function persistence_motifs(
    time_series;
    range = collect(0.1:0.1:0.9),
    n_windows::Int=10,
    null_model::Symbol=:iid,
    method::Symbol=:motifs,
    lmin::Int=2,
    tail_method::Symbol=:auto,
    period::Union{Nothing, Int}=nothing
)
    rrs = collect(range)
    if method == :moments
        scan = recurrence_persistence_scan(
            time_series;
            rr_range=rrs,
            window_range=collect(1:n_windows),
            lmin=lmin,
            null_model=null_model,
            period=period,
            tail_method=tail_method
        )
        fig = Figure()
        ax = Axis(fig[1, 1], limits = (0, 1, 0, 1),
                  xlabel="Recurrence Rates", ylabel="Probabilities")
        for j in 1:n_windows
            lines!(ax, rrs, scan.p_matrix[:, j], label="Window $j")
        end
        Legend(fig[1, 2], ax, "Motifs")
        return fig
    end

    all_motifs = []
    for cur_range in rrs
        time_series_mat = _build_fixedrate_rm(time_series, cur_range)
        motifs_result = SymbolicInference.rec_matrix_motifs(
            time_series_mat;
            window_range = collect(1:n_windows),
            n_motifs=1,
            null_model=(null_model == :periodic_markov ? :markov : null_model)
        )
        push!(all_motifs, motifs_result)
    end

    num_windows = length(all_motifs[1]["Probs"])
    fig = Figure()
    ax = Axis(fig[1, 1], limits = (0, 1, 0, 1),
              xlabel="Recurrence Rates",
              ylabel="Probabilities")

    for j in 1:num_windows
        y_vals = [_extract_motif_pval(all_motifs[i]["Probs"][j]) for i in 1:length(rrs)]
        lines!(ax, rrs, y_vals, label="Window $j")
    end

    Legend(fig[1, 2], ax, "Motifs")
    return fig
end

"""
    persistence_barcode(time_series; range = collect(0.1:0.1:0.9), n_windows=10, alpha_thresh=0.05,
                        null_model::Symbol=:iid, method::Symbol=:motifs, lmin::Int=2,
                        tail_method::Symbol=:auto)

Return barcode plot for each window.
Points are plotted whenever the p-value is smaller than `alpha_thresh`.
"""
function persistence_barcode(
    time_series;
    range = collect(0.1:0.1:0.9),
    n_windows::Int=10,
    alpha_thresh::Real=0.05,
    null_model::Symbol=:iid,
    method::Symbol=:motifs,
    lmin::Int=2,
    tail_method::Symbol=:auto,
    period::Union{Nothing, Int}=nothing
)
    rrs = collect(range)
    if method == :moments
        scan = recurrence_persistence_scan(
            time_series;
            rr_range=rrs,
            window_range=collect(1:n_windows),
            lmin=lmin,
            null_model=null_model,
            period=period,
            tail_method=tail_method,
            alpha_thresh=alpha_thresh
        )
        fig = Figure()
        ax = Axis(fig[1, 1], limits=(0, 1, 0, n_windows + 1),
                  xlabel="Recurrence Rates", ylabel="Windows")
        for cur_window in 1:n_windows
            inds = findall(x -> isfinite(x) && x < alpha_thresh, scan.p_matrix[:, cur_window])
            if !isempty(inds)
                scatter!(ax, rrs[inds], fill(cur_window, length(inds)), label="Window $cur_window")
            end
        end
        return fig
    end

    all_motifs = []
    for cur_range in rrs
        time_series_mat = _build_fixedrate_rm(time_series, cur_range)
        motifs_result = rec_matrix_motifs(
            time_series_mat;
            window_range=collect(1:n_windows),
            n_motifs=1,
            null_model=(null_model == :periodic_markov ? :markov : null_model)
        )
        push!(all_motifs, motifs_result)
    end

    fig = Figure()
    ax = Axis(fig[1, 1], limits=(0, 1, 0, n_windows + 1),
              xlabel="Recurrence Rates", ylabel="Windows")

    for cur_window in 1:n_windows
        y_vals = [_extract_motif_pval(all_motifs[j]["Probs"][cur_window]) for j in 1:length(rrs)]
        inds = findall(x -> isfinite(x) && x < alpha_thresh, y_vals)
        if !isempty(inds)
            scatter!(ax, rrs[inds], fill(cur_window, length(inds)), label="Window $cur_window")
        end
    end
    return fig
end

"""
    persistence_barcode(time_series1, time_series2; range = collect(0.1:0.1:0.9), n_windows=10,
                        alpha_thresh=0.05, null_model::Symbol=:iid, method::Symbol=:motifs,
                        lmin::Int=2, tail_method::Symbol=:auto)

Return barcode plot for each window of a joint recurrence filtration between `time_series1`
and `time_series2`. Points are plotted whenever the p-value is smaller than `alpha_thresh`.
"""
function persistence_barcode(
    time_series1, time_series2;
    range = collect(0.1:0.1:0.9),
    n_windows::Int=10,
    alpha_thresh::Real=0.05,
    null_model::Symbol=:iid,
    method::Symbol=:motifs,
    lmin::Int=2,
    tail_method::Symbol=:auto,
    period::Union{Nothing, Int}=nothing
)
    rrs = collect(range)
    if method == :moments
        scan = recurrence_persistence_scan(
            time_series1;
            data2=time_series2,
            rr_range=rrs,
            window_range=collect(1:n_windows),
            lmin=lmin,
            null_model=null_model,
            period=period,
            tail_method=tail_method,
            alpha_thresh=alpha_thresh
        )
        fig = Figure()
        ax = Axis(fig[1, 1], limits=(0, 1, 0, n_windows + 1),
                  xlabel="Recurrence Rates", ylabel="Windows")
        for cur_window in 1:n_windows
            inds = findall(x -> isfinite(x) && x < alpha_thresh, scan.p_matrix[:, cur_window])
            if !isempty(inds)
                scatter!(ax, rrs[inds], fill(cur_window, length(inds)), label="Window $cur_window")
            end
        end
        return fig
    end

    all_motifs = []
    for cur_range in rrs
        time_series_mat = _build_fixedrate_jrm(time_series1, time_series2, cur_range)
        motifs_result = rec_matrix_motifs(
            time_series_mat;
            window_range=collect(1:n_windows),
            n_motifs=1,
            null_model=(null_model == :periodic_markov ? :markov : null_model)
        )
        push!(all_motifs, motifs_result)
    end

    fig = Figure()
    ax = Axis(fig[1, 1], limits=(0, 1, 0, n_windows + 1),
              xlabel="Recurrence Rates", ylabel="Windows")

    for cur_window in 1:n_windows
        y_vals = [_extract_motif_pval(all_motifs[j]["Probs"][cur_window]) for j in 1:length(rrs)]
        inds = findall(x -> isfinite(x) && x < alpha_thresh, y_vals)
        if !isempty(inds)
            scatter!(ax, rrs[inds], fill(cur_window, length(inds)), label="Window $cur_window")
        end
    end
    return fig
end
