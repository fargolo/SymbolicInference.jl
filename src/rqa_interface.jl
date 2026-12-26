# ---------------------------------------------------------------------------
# Sparse, Streaming, Markov, Cyclostationary & Saddle-Point RQA Inference
# ---------------------------------------------------------------------------

function _to_binary_vec(v::AbstractVector, seqs::String)
    n = length(v)
    out = Vector{Int}(undef, n)
    if seqs == "poincare"
        @inbounds for i in 1:n
            out[i] = iszero(v[i]) ? 1 : 0
        end
    else
        @inbounds for i in 1:n
            out[i] = iszero(v[i]) ? 0 : 1
        end
    end
    return out
end

function _is_recurrence_wrapper(rec_matrix)
    return rec_matrix isa RecurrenceMatrix ||
           rec_matrix isa CrossRecurrenceMatrix ||
           rec_matrix isa JointRecurrenceMatrix
end

function _unwrap_matrix_storage(rec_matrix)
    if _is_recurrence_wrapper(rec_matrix) && hasproperty(rec_matrix, :data)
        return getproperty(rec_matrix, :data)
    end
    return rec_matrix
end

function _matrix_recurrence_rate(rec_matrix)
    if _is_recurrence_wrapper(rec_matrix)
        return Float64(RecurrenceAnalysis.recurrencerate(rec_matrix))
    elseif rec_matrix isa SparseArrays.AbstractSparseMatrixCSC
        tot = length(rec_matrix)
        tot == 0 && return 0.0
        nz = count(!iszero, SparseArrays.nonzeros(rec_matrix))
        return Float64(nz) / Float64(tot)
    else
        return Float64(mean(!iszero, rec_matrix))
    end
end

# Extract binary segments (bin_vec, start_pos_1based) for all windows in a single sparse pass
# without densifying SparseMatrixCSC / RecurrenceMatrix!
function _extract_rqa_segments_all(
    rec_matrix,
    is_cross::Bool,
    win_range::Vector{Int},
    direction::Symbol,
    theiler::Int,
    seqs::String
)
    storage = _unwrap_matrix_storage(rec_matrix)
    n_rows, n_cols = size(storage)
    K = length(win_range)
    default_val = seqs == "poincare" ? 1 : 0
    active_val = seqs == "poincare" ? 0 : 1

    segs_by_win = Vector{Vector{Tuple{Vector{Int}, Int}}}(undef, K)

    if storage isa SparseArrays.AbstractSparseMatrixCSC
        rv = SparseArrays.rowvals(storage)
        nzv = SparseArrays.nonzeros(storage)

        if direction == :diagonal
            w_min, w_max = extrema(win_range)
            span = w_max - w_min + 1
            w_map = zeros(Int, span)
            diag_vecs = Vector{Vector{Int}}(undef, K)
            for (idx, w) in enumerate(win_range)
                w_map[w - w_min + 1] = idx
                dlen = w >= 0 ? min(n_rows, n_cols - w) : min(n_rows + w, n_cols)
                diag_vecs[idx] = fill(default_val, max(0, dlen))
            end

            # Single O(nnz) pass over sparse columns
            @inbounds for j in 1:n_cols
                for ptr in SparseArrays.nzrange(storage, j)
                    iszero(nzv[ptr]) && continue
                    r = rv[ptr]
                    d = j - r
                    if w_min <= d <= w_max
                        idx = w_map[d - w_min + 1]
                        if idx != 0
                            pos = d >= 0 ? r : j
                            diag_vecs[idx][pos] = active_val
                        end
                    end
                end
            end

            for (idx, w) in enumerate(win_range)
                v = diag_vecs[idx]
                start_pos = w >= 0 ? 1 : (1 - w)
                segs_by_win[idx] = isempty(v) ? Tuple{Vector{Int}, Int}[] : [(v, start_pos)]
            end
            return segs_by_win
        elseif direction == :vertical
            for (idx, col) in enumerate(win_range)
                col_segs = Tuple{Vector{Int}, Int}[]
                ranges = if !is_cross && n_rows == n_cols && theiler > 0
                    rs = UnitRange{Int}[]
                    (col - theiler >= 1) && push!(rs, 1:(col - theiler))
                    (col + theiler <= n_rows) && push!(rs, (col + theiler):n_rows)
                    rs
                else
                    [1:n_rows]
                end

                for rg in ranges
                    isempty(rg) && continue
                    r_lo, r_hi = first(rg), last(rg)
                    v = fill(default_val, length(rg))
                    @inbounds for ptr in SparseArrays.nzrange(storage, col)
                        iszero(nzv[ptr]) && continue
                        r = rv[ptr]
                        if r_lo <= r <= r_hi
                            v[r - r_lo + 1] = active_val
                        end
                    end
                    push!(col_segs, (v, r_lo))
                end
                segs_by_win[idx] = col_segs
            end
            return segs_by_win
        else
            error("Unsupported direction '$direction'. Choose :diagonal or :vertical.")
        end
    else
        # Dense AbstractMatrix fallback (no extra copy if already dense)
        mat = storage
        for (idx, w_idx) in enumerate(win_range)
            if direction == :diagonal
                dvec = LinearAlgebra.diag(mat, w_idx)
                bvec = _to_binary_vec(dvec, seqs)
                start_pos = w_idx >= 0 ? 1 : (1 - w_idx)
                segs_by_win[idx] = isempty(bvec) ? Tuple{Vector{Int}, Int}[] : [(bvec, start_pos)]
            elseif direction == :vertical
                col_segs = Tuple{Vector{Int}, Int}[]
                if !is_cross && n_rows == n_cols && theiler > 0
                    if w_idx - theiler >= 1
                        push!(col_segs, (_to_binary_vec(@view(mat[1:(w_idx - theiler), w_idx]), seqs), 1))
                    end
                    if w_idx + theiler <= n_rows
                        push!(col_segs, (_to_binary_vec(@view(mat[(w_idx + theiler):n_rows, w_idx]), seqs), w_idx + theiler))
                    end
                else
                    push!(col_segs, (_to_binary_vec(@view(mat[:, w_idx]), seqs), 1))
                end
                segs_by_win[idx] = col_segs
            else
                error("Unsupported direction '$direction'. Choose :diagonal or :vertical.")
            end
        end
        return segs_by_win
    end
end

function _resolve_markov_params(markov_params, active_seqs::Vector{Vector{Int}}, seqs::String)
    if markov_params === nothing
        return AnalyticComb.estimate_markov_params(active_seqs; laplace=1.0)
    elseif markov_params isa NamedTuple
        p00 = Float64(markov_params.p00)
        p01 = Float64(markov_params.p01)
        p10 = Float64(markov_params.p10)
        p11 = Float64(markov_params.p11)
        if seqs == "poincare"
            p00, p01, p10, p11 = p11, p10, p01, p00
        end
        denom = p01 + p10
        p_stat = denom > 0 ? p01 / denom : 0.5
        return (p00 = p00, p01 = p01, p10 = p10, p11 = p11, p_stat = p_stat, q_stat = 1.0 - p_stat)
    else
        p00, p01, p10, p11 = Float64.(markov_params[1:4])
        if seqs == "poincare"
            p00, p01, p10, p11 = p11, p10, p01, p00
        end
        denom = p01 + p10
        p_stat = denom > 0 ? p01 / denom : 0.5
        return (p00 = p00, p01 = p01, p10 = p10, p11 = p11, p_stat = p_stat, q_stat = 1.0 - p_stat)
    end
end

function _resolve_periodic_markov_params(
    markov_params,
    segs_with_pos::Vector{Tuple{Vector{Int}, Int}},
    period::Union{Nothing, Int},
    phase_offset::Int,
    seqs::String
)
    if markov_params !== nothing
        P = Int(markov_params.period)
        p00 = Float64.(markov_params.p00)
        p01 = Float64.(markov_params.p01)
        p10 = Float64.(markov_params.p10)
        p11 = Float64.(markov_params.p11)
        p_stat = Float64.(markov_params.p_stat)
        q_stat = Float64.(markov_params.q_stat)
        if seqs == "poincare"
            p00, p01, p10, p11 = p11, p10, p01, p00
            p_stat, q_stat = q_stat, p_stat
        end
        C = [1.0 0.0; 0.0 1.0]
        for r in 1:P
            C = C * [p00[r] p01[r]; p10[r] p11[r]]
        end
        return (period = P, p00 = p00, p01 = p01, p10 = p10, p11 = p11,
                p_stat = p_stat, q_stat = q_stat, monodromy = C)
    end

    period === nothing && error("null_model=:periodic_markov requires specifying `period` (e.g. period=12) or supplying `markov_params`")
    P = Int(period)
    P >= 1 || error("period must be >= 1, got $P")

    # Estimate phase-aligned transitions respecting each segment's start_pos!
    n00 = fill(1.0, P)
    n01 = fill(1.0, P)
    n10 = fill(1.0, P)
    n11 = fill(1.0, P)
    ones_ph = zeros(Int, P)
    cnt_ph = zeros(Int, P)

    for (s, start_pos) in segs_with_pos
        len_s = length(s)
        len_s == 0 && continue
        off = phase_offset + start_pos - 1
        @inbounds for t in 1:len_s
            x = s[t]
            r = mod1(t + off, P)
            cnt_ph[r] += 1
            x == 1 && (ones_ph[r] += 1)
            if t < len_s
                b = s[t + 1]
                if x == 0 && b == 0
                    n00[r] += 1.0
                elseif x == 0 && b == 1
                    n01[r] += 1.0
                elseif x == 1 && b == 0
                    n10[r] += 1.0
                else
                    n11[r] += 1.0
                end
            end
        end
    end

    tot_len = sum(cnt_ph)
    emp_global = tot_len > 0 ? sum(ones_ph) / tot_len : 0.5
    p00 = Vector{Float64}(undef, P); p01 = Vector{Float64}(undef, P)
    p10 = Vector{Float64}(undef, P); p11 = Vector{Float64}(undef, P)
    for r in 1:P
        emp_r = cnt_ph[r] > 0 ? ones_ph[r] / cnt_ph[r] : emp_global
        row0 = n00[r] + n01[r]; row1 = n10[r] + n11[r]
        p01[r] = row0 > 0 ? n01[r] / row0 : emp_r
        p00[r] = 1.0 - p01[r]
        p10[r] = row1 > 0 ? n10[r] / row1 : (1.0 - emp_r)
        p11[r] = 1.0 - p10[r]
    end

    C = [1.0 0.0; 0.0 1.0]
    for r in 1:P
        C = C * [p00[r] p01[r]; p10[r] p11[r]]
    end
    pi1 = AnalyticComb._stationary_dist(C)
    q_stat = Vector{Float64}(undef, P)
    p_stat = Vector{Float64}(undef, P)
    cur = copy(pi1)
    for r in 1:P
        q_stat[r] = cur[1]
        p_stat[r] = cur[2]
        cur = vec(cur' * [p00[r] p01[r]; p10[r] p11[r]])
        sc = sum(cur)
        sc > 0.0 && (cur ./= sc)
    end
    return (period = P, p00 = p00, p01 = p01, p10 = p10, p11 = p11,
            p_stat = p_stat, q_stat = q_stat, monodromy = C)
end


# Compute run-indicator vector y_t matching the exact RQA statistic sum(y) == obs_seg
# Used for cross-window Bartlett covariance estimation.
function _run_indicator_vec(bseg::Vector{Int}, lmin::Int, bgf_mode::String, seqs::String)
    n = length(bseg)
    y = zeros(Float64, n)
    n < lmin && return y
    vals, lens = StatsBase.rle(bseg)
    pos = 1
    @inbounds for k in eachindex(vals)
        v = vals[k]
        len = lens[k]
        qualify_val = (seqs == "double") || (v == 1)
        if qualify_val
            if bgf_mode == "length_ge" && len >= lmin
                for j in pos:(pos + len - 1)
                    y[j] = 1.0
                end
            elseif (bgf_mode == "count_ge" || bgf_mode == "double_count_ge") && len >= lmin
                y[pos] = 1.0
            elseif bgf_mode == "count_eq" && len == lmin
                y[pos] = 1.0
            end
        end
        pos += len
    end
    return y
end

# Positive-definite Bartlett-tapered cross-window variance using run-indicator correlations
function _bartlett_cov_variance(
    win_range::Vector{Int},
    std_vec::Vector{Float64},
    indicator_vecs::Vector{Vector{Float64}},
    bandwidth::Union{Nothing, Int}
)
    K = length(win_range)
    var_indep = sum(abs2, std_vec)
    K <= 1 && return var_indep

    # Group pairs by positive window lag separation h = w_j - w_i
    w_diffs = Int[]
    for i in 1:K, j in (i + 1):K
        push!(w_diffs, abs(win_range[j] - win_range[i]))
    end
    isempty(w_diffs) && return var_indep
    max_sep = maximum(w_diffs)
    H = bandwidth === nothing ? min(max_sep, max(1, round(Int, 2.0 * sqrt(K)))) : max(0, Int(bandwidth))
    H == 0 && return var_indep

    # Estimate empirical lag-h correlation of run indicators across pairs with |w_j - w_i| == h
    rho_by_h = Dict{Int, Float64}()
    for h in 1:H
        corrs = Float64[]
        for i in 1:K, j in (i + 1):K
            abs(win_range[j] - win_range[i]) == h || continue
            a = indicator_vecs[i]
            b = indicator_vecs[j]
            L = min(length(a), length(b))
            L < 4 && continue
            va = @view a[1:L]
            vb = @view b[1:L]
            sa = std(va)
            sb = std(vb)
            if sa > 1e-12 && sb > 1e-12
                push!(corrs, cor(va, vb))
            end
        end
        if !isempty(corrs)
            rho_by_h[h] = max(0.0, mean(corrs))
        end
    end

    var_cov = var_indep
    for i in 1:K, j in (i + 1):K
        h = abs(win_range[j] - win_range[i])
        if 1 <= h <= H && haskey(rho_by_h, h)
            wt = 1.0 - h / (H + 1.0)
            var_cov += 2.0 * wt * rho_by_h[h] * std_vec[i] * std_vec[j]
        end
    end
    return max(var_indep, var_cov)
end


"""
    rec_matrix_motifs(rec_matrix::Union{RecurrenceMatrix,CrossRecurrenceMatrix,JointRecurrenceMatrix,AbstractMatrix};
                      seqs="recurrences", window_range=collect(1:6), n_motifs=2,
                      null_model::Symbol=:iid, markov_params=nothing, verbose=false)

Returns set of probabilities associated with consecutive runs in off-diagonals.

Argument `seqs` sets the type of consecutive sequences: either `'double'` (recurrences and non-recurrences),
`'recurrences'`, or `'poincare'` (non-recurrences). The diagonals given by `window_range` are considered,
along with `n_motifs` for each diagonal.

- `null_model=:iid` (default): uses `AnalyticComb.weighted_bin_runs_pval` with Bernoulli rate `p = RR`.
- `null_model=:markov`: uses `AnalyticComb.markov_bin_runs_pval` calibrated to 1st-order Markov transition
  probabilities (estimated from `rec_matrix` or supplied via `markov_params`).
"""
function rec_matrix_motifs(
    rec_matrix::Union{RecurrenceMatrix,CrossRecurrenceMatrix,JointRecurrenceMatrix,AbstractMatrix};
    seqs="recurrences", window_range=collect(1:6), n_motifs=2,
    null_model::Symbol=:iid, markov_params=nothing, verbose::Bool=false)

    if seqs ∉ ["double","recurrences","poincare"]
        println("'seqs' must be either 'double', 'recurrences' or 'poincare'")
        return(NaN)
    end
    null_model in (:iid, :markov) || error("'null_model' must be :iid or :markov")

    storage = _unwrap_matrix_storage(rec_matrix)
    mat_len = size(storage, 1)
    win_vec = collect(window_range)

    if mat_len < win_vec[end]
        println("Largest range in 'window_range' must be smaller than matrix length")
        return(NaN)
    end

    probs = []
    motifs_inds_duration = []

    p = _matrix_recurrence_rate(rec_matrix)
    q = 1.0 - p
    if verbose
        println("\n RR is: ", p)
        println("P and Q are: ", p, " and ", q)
    end

    # Sparse zero-densification diagonal extraction
    is_cross = rec_matrix isa CrossRecurrenceMatrix
    raw_diags = _extract_rqa_segments_all(rec_matrix, is_cross, win_vec, :diagonal, 0, "recurrences")
    active_diags = _extract_rqa_segments_all(rec_matrix, is_cross, win_vec, :diagonal, 0, seqs)

    mkv = nothing
    if null_model == :markov
        all_active = [segs[1][1] for segs in active_diags if !isempty(segs)]
        mkv = _resolve_markov_params(markov_params, all_active, seqs)
    end

    for (idx, i) in enumerate(win_vec)
        try
            diag_vec = isempty(raw_diags[idx]) ? Int[] : raw_diags[idx][1][1]
            cur_len = length(diag_vec)
            col_counts = StatsBase.rle(diag_vec)
            zipped_tups = collect(zip(col_counts[2], col_counts[1]))

            if seqs == "recurrences"
                zipped_tups = filter(x -> x[2] == 1, zipped_tups)
            elseif seqs == "poincare"
                zipped_tups = filter(x -> x[2] == 0, zipped_tups)
            end

            if verbose
                println("\n Zipped tuples: ")
                print(zipped_tups)
                println("\n Current segment length: ")
                print(cur_len)
            end

            cur_counts = first.(zipped_tups)
            max_vals_inds = partialsortperm(cur_counts, 1:n_motifs, rev=true)
            max_vals = cur_counts[max_vals_inds]

            if verbose
                println("\n Diagonal largest sequences sizes and current total length are")
                print(max_vals, " and ", cur_len)
            end

            p_eff, q_eff = seqs == "poincare" ? (q, p) : (p, q)
            cur_probs = if null_model == :iid
                map(x -> AnalyticComb.weighted_bin_runs_pval(p_eff, q_eff, x, cur_len), max_vals)
            else
                if seqs == "double"
                    map(max_vals) do x
                        z_tay = AnalyticComb.TaylorSeries.Taylor1(Float64, cur_len)
                        gf = AnalyticComb.markov_bin_runs_bgf(mkv.p00, mkv.p01, mkv.p10, mkv.p11, x, z_tay, 0.0; mode="double_count_ge")
                        clamp(1.0 - Float64(AnalyticComb.TaylorSeries.getcoeff(gf, cur_len)), 0.0, 1.0)
                    end
                else
                    map(x -> AnalyticComb.markov_bin_runs_pval(mkv.p00, mkv.p01, mkv.p10, mkv.p11, x, cur_len), max_vals)
                end
            end

            if verbose
                println("\n Probabilities:")
                print(cur_probs)
            end
            push!(probs, cur_probs)

            cur_inds = map(x -> sum(col_counts[2][1:(max_vals_inds[x]-1)]) + 1, 1:n_motifs)
            zipped_motifs_inds_duration = collect(zip(cur_inds, max_vals))
            push!(motifs_inds_duration, zipped_motifs_inds_duration)

        catch e
            if verbose
                println("\n Check if sequence has zero occurences or n_motifs is larger than the number of motifs in diagonal")
            end
            push!(probs, missing)
            push!(motifs_inds_duration, missing)
        end
    end

    dict_keys = ["Window", "Probs", "Motifs starts and duration"]

    return Dict(zip(dict_keys,
        [win_vec,
         probs,
         motifs_inds_duration]))
end


# Core RQA analytical moments + saddle-point tail evaluator operating directly on
# pre-extracted window segments `segments_by_win::Vector{Vector{Tuple{Vector{Int}, Int}}}`.
function _rqa_moments_from_segments(
    segments_by_win::Vector{Vector{Tuple{Vector{Int}, Int}}},
    win_range_eff::Vector{Int},
    p_rr::Float64;
    lmin::Int=2,
    seqs::String="recurrences",
    metric::String="determinism",
    null_model::Symbol=:iid,
    direction::Symbol=:diagonal,
    markov_params=nothing,
    period::Union{Nothing, Int}=nothing,
    phase_offset::Int=0,
    tail_method::Symbol=:auto,
    cov_correction::Symbol=:none,
    cov_bandwidth::Union{Nothing, Int}=nothing
)
    bgf_mode = if metric in ("determinism", "length_ge")
        seqs == "double" ? error("metric='determinism' requires seqs='recurrences' or 'poincare'") : "length_ge"
    elseif metric in ("motif_count", "count_ge")
        seqs == "double" ? "double_count_ge" : "count_ge"
    elseif metric in ("exact_length", "count_eq")
        seqs == "double" ? error("metric='exact_length' requires seqs='recurrences' or 'poincare'") : "count_eq"
    else
        error("Unsupported metric '$metric'. Choose 'determinism', 'motif_count', or 'exact_length'.")
    end

    tail_method in (:auto, :saddlepoint, :gaussian) ||
        error("'tail_method' must be :auto, :saddlepoint, or :gaussian")
    cov_correction in (:none, :bartlett, :auto) ||
        error("'cov_correction' must be :none, :bartlett, or :auto")

    q_rr = 1.0 - p_rr
    p_eff, q_eff = seqs == "poincare" ? (q_rr, p_rr) : (p_rr, q_rr)

    all_segs_with_pos = Tuple{Vector{Int}, Int}[]
    all_active_vecs = Vector{Int}[]
    for segs in segments_by_win
        for (bseg, spos) in segs
            push!(all_segs_with_pos, (bseg, spos))
            push!(all_active_vecs, bseg)
        end
    end

    mkv = nothing
    if null_model == :markov
        mkv = _resolve_markov_params(markov_params, all_active_vecs, seqs)
    elseif null_model == :periodic_markov
        mkv = _resolve_periodic_markov_params(markov_params, all_segs_with_pos, period, phase_offset, seqs)
    end

    use_sp = (tail_method == :saddlepoint || tail_method == :auto)
    eff_cov = if cov_correction == :auto
        markov_params !== nothing ? :bartlett : :none
    else
        cov_correction
    end

    K = length(win_range_eff)
    obs_vec = Vector{Float64}(undef, K)
    exp_vec = Vector{Float64}(undef, K)
    var_vec = Vector{Float64}(undef, K)
    std_vec = Vector{Float64}(undef, K)
    z_vec = Vector{Float64}(undef, K)
    pval_vec = Vector{Float64}(undef, K)
    log_pval_vec = Vector{Float64}(undef, K)
    pval_gauss_vec = Vector{Float64}(undef, K)
    chernoff_vec = Vector{Float64}(undef, K)
    rate_vec = Vector{Float64}(undef, K)
    indicator_vecs = Vector{Vector{Float64}}(undef, K)

    # Prebuild homogeneous automaton once if needed for saddlepoint/large-n segments
    hom_aut = if null_model == :iid
        AnalyticComb.markov_bin_runs_automaton(q_eff, p_eff, q_eff, p_eff, lmin; mode=bgf_mode, init_probs=(q_eff, p_eff))
    elseif null_model == :markov
        AnalyticComb.markov_bin_runs_automaton(mkv.p00, mkv.p01, mkv.p10, mkv.p11, lmin; mode=bgf_mode)
    else
        nothing
    end

    total_active_points = 0
    total_expected_active = 0.0
    p_active_null = if seqs == "double"
        1.0
    elseif null_model == :markov
        mkv.p_stat
    elseif null_model == :periodic_markov
        mean(mkv.p_stat)
    else
        p_eff
    end

    # Track segment metadata for exact global saddlepoint CGF when cov_correction == :none
    global_seg_specs = Tuple{Int, Int}[]  # (seg_len, seg_phase_offset)

    for (idx, w_idx) in enumerate(win_range_eff)
        segs = segments_by_win[idx]
        obs_w = 0.0
        exp_w = 0.0
        var_w = 0.0
        win_seg_specs = Tuple{Int, Int}[]
        ind_concat = Float64[]

        for (bseg, spos) in segs
            seg_len = length(bseg)
            seg_poff = phase_offset + spos - 1
            if seqs == "double"
                total_active_points += seg_len
            else
                total_active_points += count(==(1), bseg)
            end
            if null_model == :periodic_markov && seqs != "double"
                P = mkv.period
                # Exact expected active points summing phase marginals
                q_c, r_c = divrem(seg_len, P)
                exp_act = q_c * sum(mkv.p_stat)
                for t in 1:r_c
                    exp_act += mkv.p_stat[mod1(t + seg_poff, P)]
                end
                total_expected_active += exp_act
            else
                total_expected_active += seg_len * p_active_null
            end

            if eff_cov == :bartlett
                append!(ind_concat, _run_indicator_vec(bseg, lmin, bgf_mode, seqs))
            end

            seg_len < lmin && continue

            vals, lens = StatsBase.rle(bseg)
            run_lens = seqs == "double" ? lens : [lens[k] for k in eachindex(vals) if vals[k] == 1]

            obs_seg = if bgf_mode == "length_ge"
                Float64(sum(r for r in run_lens if r >= lmin; init=0))
            elseif bgf_mode in ("count_ge", "double_count_ge")
                Float64(count(r -> r >= lmin, run_lens))
            else
                Float64(count(r -> r == lmin, run_lens))
            end

            mom = if null_model == :iid
                AnalyticComb.weighted_bin_runs_moments(p_eff, q_eff, lmin, seg_len; mode=bgf_mode)
            elseif null_model == :markov
                AnalyticComb.markov_bin_runs_moments(mkv.p00, mkv.p01, mkv.p10, mkv.p11, lmin, seg_len; mode=bgf_mode)
            else
                AnalyticComb.periodic_markov_bin_runs_moments(mkv, lmin, seg_len; mode=bgf_mode, phase_offset=seg_poff)
            end

            obs_w += obs_seg
            exp_w += mom.mean
            var_w += mom.var
            push!(win_seg_specs, (seg_len, seg_poff))
            push!(global_seg_specs, (seg_len, seg_poff))
        end

        indicator_vecs[idx] = ind_concat
        std_w = sqrt(max(0.0, var_w))
        z_i = std_w > 0 ? (obs_w - exp_w) / std_w : 0.0
        p_gauss_i = Distributions.ccdf(Distributions.Normal(0.0, 1.0), z_i)
        lp_gauss_i = AnalyticComb._norm_log_ccdf(z_i)

        if use_sp && !isempty(win_seg_specs) && std_w > 1e-12
            sp_i = if length(win_seg_specs) == 1
                slen, spoff = win_seg_specs[1]
                if null_model == :iid || null_model == :markov
                    AnalyticComb.transfer_matrix_saddlepoint_pval(
                        hom_aut.T, hom_aut.mark_matrix, obs_w, slen;
                        init_dist=hom_aut.init_dist, final_vec=hom_aut.final_vec,
                        tail=:upper, discrete=true
                    )
                else
                    AnalyticComb.periodic_markov_bin_runs_saddlepoint_pval(
                        mkv, lmin, obs_w, slen; mode=bgf_mode, phase_offset=spoff, tail=:upper
                    )
                end
            else
                # Multi-segment window (e.g. vertical column split by Theiler band): sum segment CGFs
                cgf_sum = function (th::Float64)
                    K0 = 0.0; K1 = 0.0; K2 = 0.0; K3 = 0.0
                    for (slen, spoff) in win_seg_specs
                        c = if null_model == :iid || null_model == :markov
                            AnalyticComb.transfer_matrix_cgf(
                                hom_aut.T, hom_aut.mark_matrix, slen, th;
                                init_dist=hom_aut.init_dist, final_vec=hom_aut.final_vec
                            )
                        else
                            ord = th == 0.0 ? 3 : 2
                            v0, ls0 = AnalyticComb._periodic_bin_runs_eval_log_M(mkv, lmin, slen, 0.0, 2; mode=bgf_mode, phase_offset=spoff)
                            c0z = Float64(AnalyticComb.TaylorSeries.getcoeff(v0, 0))
                            lzn = (isfinite(ls0) && c0z > 0.0) ? (ls0 + log(c0z)) : -Inf
                            vt, lst = AnalyticComb._periodic_bin_runs_eval_log_M(mkv, lmin, slen, th, ord; mode=bgf_mode, phase_offset=spoff)
                            AnalyticComb._extract_cgf_from_taylor(vt, lst, lzn)
                        end
                        K0 += c.K; K1 += c.K1; K2 += c.K2; K3 += c.K3
                    end
                    return (K = K0, K1 = K1, K2 = K2, K3 = K3)
                end
                AnalyticComb.saddlepoint_pval_from_cgf(cgf_sum, obs_w; tail=:upper, discrete=true)
            end
            pval_vec[idx] = sp_i.p_value
            log_pval_vec[idx] = sp_i.log_p_value
            chernoff_vec[idx] = sp_i.chernoff_bound
            rate_vec[idx] = sp_i.rate_function
        else
            pval_vec[idx] = p_gauss_i
            log_pval_vec[idx] = lp_gauss_i
            chernoff_vec[idx] = z_i > 0 ? exp(-0.5 * z_i * z_i) : 1.0
            rate_vec[idx] = z_i > 0 ? 0.5 * z_i * z_i : 0.0
        end

        obs_vec[idx] = obs_w
        exp_vec[idx] = exp_w
        var_vec[idx] = var_w
        std_vec[idx] = std_w
        z_vec[idx] = z_i
        pval_gauss_vec[idx] = p_gauss_i
    end

    tot_obs = sum(obs_vec)
    tot_exp = sum(exp_vec)
    tot_var_indep = sum(var_vec)
    tot_var = if eff_cov == :bartlett
        _bartlett_cov_variance(win_range_eff, std_vec, indicator_vecs, cov_bandwidth)
    else
        tot_var_indep
    end
    cov_inflation = tot_var_indep > 0.0 ? tot_var / tot_var_indep : 1.0

    tot_std = sqrt(max(0.0, tot_var))
    tot_z = tot_std > 0 ? (tot_obs - tot_exp) / tot_std : 0.0
    tot_pval_gauss = Distributions.ccdf(Distributions.Normal(0.0, 1.0), tot_z)
    tot_pval_2s_gauss = 2.0 * Distributions.ccdf(Distributions.Normal(0.0, 1.0), abs(tot_z))
    tot_log_p_gauss = AnalyticComb._norm_log_ccdf(tot_z)
    cheb_bound = tot_z > 0 ? 1.0 / (1.0 + tot_z^2) : 1.0

    # Global saddlepoint tail (exact for independent windows; scales cleanly via CGF when eff_cov == :none)
    tot_pval = tot_pval_gauss
    tot_pval_2s = tot_pval_2s_gauss
    tot_log_p = tot_log_p_gauss
    tot_chernoff = tot_z > 0 ? exp(-0.5 * tot_z * tot_z) : 1.0
    tot_rate = tot_z > 0 ? 0.5 * tot_z * tot_z : 0.0

    if use_sp && eff_cov == :none && !isempty(global_seg_specs) && tot_std > 1e-12
        # Group identical (slen, spoff) specs to evaluate unique CGFs once with multiplicity!
        spec_counts = Dict{Tuple{Int, Int}, Int}()
        for sp_key in global_seg_specs
            key_eff = null_model == :periodic_markov ? (sp_key[1], mod(sp_key[2], mkv.period)) : (sp_key[1], 0)
            spec_counts[key_eff] = get(spec_counts, key_eff, 0) + 1
        end
        unique_specs = collect(spec_counts)

        # Precompute log_zn for each unique segment spec
        log_zns = Vector{Float64}(undef, length(unique_specs))
        for (u_idx, ((slen, spoff), _)) in enumerate(unique_specs)
            if null_model == :iid || null_model == :markov
                v0, ls0 = AnalyticComb._eval_homogeneous_log_M(hom_aut.T, hom_aut.mark_matrix, hom_aut.init_dist, hom_aut.final_vec, slen, 0.0, 2)
                c0z = Float64(AnalyticComb.TaylorSeries.getcoeff(v0, 0))
                log_zns[u_idx] = (isfinite(ls0) && c0z > 0.0) ? (ls0 + log(c0z)) : -Inf
            else
                v0, ls0 = AnalyticComb._periodic_bin_runs_eval_log_M(mkv, lmin, slen, 0.0, 2; mode=bgf_mode, phase_offset=spoff)
                c0z = Float64(AnalyticComb.TaylorSeries.getcoeff(v0, 0))
                log_zns[u_idx] = (isfinite(ls0) && c0z > 0.0) ? (ls0 + log(c0z)) : -Inf
            end
        end

        global_cgf = function (th::Float64)
            ord = th == 0.0 ? 3 : 2
            K0 = 0.0; K1 = 0.0; K2 = 0.0; K3 = 0.0
            for (u_idx, ((slen, spoff), mult)) in enumerate(unique_specs)
                c = if null_model == :iid || null_model == :markov
                    vt, lst = AnalyticComb._eval_homogeneous_log_M(hom_aut.T, hom_aut.mark_matrix, hom_aut.init_dist, hom_aut.final_vec, slen, th, ord)
                    AnalyticComb._extract_cgf_from_taylor(vt, lst, log_zns[u_idx])
                else
                    vt, lst = AnalyticComb._periodic_bin_runs_eval_log_M(mkv, lmin, slen, th, ord; mode=bgf_mode, phase_offset=spoff)
                    AnalyticComb._extract_cgf_from_taylor(vt, lst, log_zns[u_idx])
                end
                mf = Float64(mult)
                K0 += mf * c.K; K1 += mf * c.K1; K2 += mf * c.K2; K3 += mf * c.K3
            end
            return (K = K0, K1 = K1, K2 = K2, K3 = K3)
        end

        sp_g = AnalyticComb.saddlepoint_pval_from_cgf(global_cgf, tot_obs; tail=:upper, discrete=true)
        sp_g_2s = AnalyticComb.saddlepoint_pval_from_cgf(global_cgf, tot_obs; tail=:twosided, discrete=true)
        tot_pval = sp_g.p_value
        tot_log_p = sp_g.log_p_value
        tot_pval_2s = sp_g_2s.p_value
        tot_chernoff = sp_g.chernoff_bound
        tot_rate = sp_g.rate_function
    end

    det_obs = total_active_points > 0 ? tot_obs / total_active_points : NaN
    det_exp = total_expected_active > 0 ? tot_exp / total_expected_active : NaN

    global_summary = (
        observed = tot_obs,
        expected = tot_exp,
        var = tot_var,
        var_indep = tot_var_indep,
        cov_inflation_factor = cov_inflation,
        std = tot_std,
        z_score = tot_z,
        p_value = tot_pval,
        log_p_value = tot_log_p,
        p_value_twosided = tot_pval_2s,
        p_value_gaussian = tot_pval_gauss,
        chernoff_bound = tot_chernoff,
        rate_function = tot_rate,
        chebyshev_bound = cheb_bound,
        det_observed = bgf_mode == "length_ge" ? det_obs : NaN,
        det_expected = bgf_mode == "length_ge" ? det_exp : NaN
    )

    return Dict{String, Any}(
        "Window" => win_range_eff,
        "Observed" => obs_vec,
        "Expected" => exp_vec,
        "Std" => std_vec,
        "ZScores" => z_vec,
        "PValues" => pval_vec,
        "LogPValues" => log_pval_vec,
        "PValuesGaussian" => pval_gauss_vec,
        "ChernoffBounds" => chernoff_vec,
        "RateFunctions" => rate_vec,
        "Global" => global_summary,
        "NullModel" => String(null_model),
        "Direction" => String(direction),
        "MarkovParams" => mkv,
        "TailMethod" => String(tail_method),
        "CovCorrection" => String(eff_cov)
    )
end


"""
    rqa_moments_test(rec_matrix::Union{RecurrenceMatrix,CrossRecurrenceMatrix,JointRecurrenceMatrix,AbstractMatrix};
                     lmin::Int=2, window_range=nothing, seqs="recurrences", metric="determinism",
                     null_model::Symbol=:iid, direction::Symbol=:diagonal,
                     markov_params=nothing, period=nothing, phase_offset::Int=0,
                     theiler::Int=1, tail_method::Symbol=:auto,
                     cov_correction::Symbol=:none, cov_bandwidth=nothing)

Perform analytical hypothesis testing on Recurrence Quantification Analysis (RQA) diagonal
(`direction=:diagonal`, e.g. Determinism `DET`) or vertical (`direction=:vertical`, e.g. Laminarity `LAM`
and Trapping Time `TT`) statistics using exact finite-``n`` moments and saddle-point / large-deviation
tail probabilities from `AnalyticComb.jl` — extracting segments directly from sparse recurrence
matrices without dense allocation.

# Arguments
- `rec_matrix`: A `RecurrenceMatrix`, `CrossRecurrenceMatrix`, `JointRecurrenceMatrix`, or binary `AbstractMatrix`.
- `lmin::Int=2`: Minimum run length threshold ``l_{\\min}`` (standard RQA default is 2).
- `window_range=nothing`: Off-diagonal lags (`direction=:diagonal`, defaults to `1:6`) or column indices
  (`direction=:vertical`, defaults to `1:size(rec_matrix, 2)`).
- `seqs="recurrences"`: Sequence type (`"recurrences"` for 1-runs, `"poincare"` for 0-runs, or `"double"` for both).
- `metric="determinism"`: `"determinism"` (`"length_ge"`), `"motif_count"` (`"count_ge"`), or `"exact_length"` (`"count_eq"`).
- `null_model::Symbol=:iid`:
  - `:iid`: Bernoulli trials with ``p = RR``.
  - `:markov`: 1st-order homogeneous Markov chain calibrated on the recurrence segments or supplied via `markov_params`.
  - `:periodic_markov`: Cyclostationary period-`period` Markov chain (e.g. `period=12` for monthly seasonality or `period=3` for DNA codon frames).
- `direction::Symbol=:diagonal`: `:diagonal` or `:vertical` (with Theiler exclusion `theiler`).
- `markov_params=nothing`: Optional external reference Markov or periodic-Markov parameters.
- `period=nothing`: Cycle period ``P \\ge 1`` when `null_model=:periodic_markov`.
- `phase_offset::Int=0`: Phase alignment offset for index 1 under `:periodic_markov`.
- `theiler::Int=1`: Main-diagonal exclusion half-width for `direction=:vertical` on square matrices.
- `tail_method::Symbol=:auto`: `:auto` / `:saddlepoint` (exact Lugannani–Rice large-deviation tails & Chernoff bounds) or `:gaussian`.
- `cov_correction::Symbol=:none`: Cross-window variance adjustment for global aggregation:
  `:none` (independent-window analytical variance), `:bartlett` (Bartlett-tapered cross-window run-indicator covariance),
  or `:auto` (`:bartlett` when external `markov_params` are provided, `:none` otherwise).
- `cov_bandwidth=nothing`: Optional lag bandwidth ``H`` for `:bartlett` covariance correction.

# Returns
A `Dict{String, Any}` containing `"Window"`, `"Observed"`, `"Expected"`, `"Std"`, `"ZScores"`, `"PValues"`,
`"LogPValues"`, `"PValuesGaussian"`, `"ChernoffBounds"`, `"RateFunctions"`, `"Global"`,
`"NullModel"`, `"Direction"`, `"MarkovParams"`, `"TailMethod"`, and `"CovCorrection"`.
"""
function rqa_moments_test(
    rec_matrix::Union{RecurrenceMatrix,CrossRecurrenceMatrix,JointRecurrenceMatrix,AbstractMatrix};
    lmin::Int=2, window_range=nothing, seqs="recurrences", metric="determinism",
    null_model::Symbol=:iid, direction::Symbol=:diagonal,
    markov_params=nothing, period::Union{Nothing, Int}=nothing, phase_offset::Int=0,
    theiler::Int=1, tail_method::Symbol=:auto,
    cov_correction::Symbol=:none, cov_bandwidth::Union{Nothing, Int}=nothing)

    if seqs ∉ ["double", "recurrences", "poincare"]
        error("'seqs' must be either 'double', 'recurrences' or 'poincare'")
    end
    null_model in (:iid, :markov, :periodic_markov) ||
        error("'null_model' must be :iid, :markov, or :periodic_markov")
    direction in (:diagonal, :vertical) || error("'direction' must be :diagonal or :vertical")

    storage = _unwrap_matrix_storage(rec_matrix)
    n_rows, n_cols = size(storage)
    is_cross = rec_matrix isa CrossRecurrenceMatrix

    win_range_eff = if window_range === nothing
        direction == :vertical ? collect(1:n_cols) : collect(1:6)
    else
        collect(window_range)
    end
    isempty(win_range_eff) && error("window_range cannot be empty")

    if direction == :diagonal
        max_diag = min(n_rows, n_cols) - lmin
        maximum(win_range_eff) <= max_diag || error("Diagonal length must be at least lmin ($lmin)")
    else
        (1 <= minimum(win_range_eff) && maximum(win_range_eff) <= n_cols) ||
            error("Vertical column indices must lie within 1:$n_cols")
    end

    p_rr = _matrix_recurrence_rate(rec_matrix)
    segments_by_win = _extract_rqa_segments_all(rec_matrix, is_cross, win_range_eff, direction, theiler, seqs)

    return _rqa_moments_from_segments(
        segments_by_win, win_range_eff, p_rr;
        lmin=lmin, seqs=seqs, metric=metric,
        null_model=null_model, direction=direction,
        markov_params=markov_params, period=period, phase_offset=phase_offset,
        tail_method=tail_method, cov_correction=cov_correction, cov_bandwidth=cov_bandwidth
    )
end


# ---------------------------------------------------------------------------
# Matrix-Free Streaming RQA (O(N * |window_range|) time, O(N) memory)
# Enables analytical RQA on N >= 50,000 climate, EEG, or genomic series!
# ---------------------------------------------------------------------------

function _as_point_matrix(data)
    if data isa AbstractVector{<:Real}
        return reshape(Float64.(data), length(data), 1)
    elseif data isa AbstractMatrix{<:Real}
        return Float64.(data)
    else
        # StateSpaceSet or iterable of point vectors
        n = length(data)
        n == 0 && return zeros(Float64, 0, 1)
        d = length(data[1])
        M = Matrix{Float64}(undef, n, d)
        @inbounds for i in 1:n
            pt = data[i]
            for j in 1:d
                M[i, j] = Float64(pt[j])
            end
        end
        return M
    end
end

@inline function _point_dist(X::Matrix{Float64}, i::Int, Y::Matrix{Float64}, j::Int, metric_norm::Symbol)
    d = size(X, 2)
    if metric_norm == :euclidean
        s = 0.0
        @inbounds for c in 1:d
            diff = X[i, c] - Y[j, c]
            s += diff * diff
        end
        return sqrt(s)
    elseif metric_norm == :chebyshev
        m = 0.0
        @inbounds for c in 1:d
            diff = abs(X[i, c] - Y[j, c])
            diff > m && (m = diff)
        end
        return m
    else
        error("Unsupported metric_norm '$metric_norm'. Choose :euclidean or :chebyshev.")
    end
end

"""
    streaming_rqa_moments_test(data, epsilon=nothing;
                               data2=nothing, fixed_rate=nothing, metric_norm::Symbol=:euclidean,
                               lmin::Int=2, window_range=collect(1:20), seqs="recurrences",
                               metric="determinism", null_model::Symbol=:markov,
                               markov_params=nothing, period=nothing, phase_offset::Int=0,
                               tail_method::Symbol=:auto, cov_correction::Symbol=:none,
                               cov_bandwidth=nothing)

Matrix-free streaming analytical RQA hypothesis test over off-diagonal lags `window_range`.
Computes recurrence indicators directly from `data` (a 1D vector, `N × d` matrix, or `StateSpaceSet`)
in ``O(N \\cdot |\\text{window\\_range}|)`` time and ``O(N)`` memory without ever allocating an
``N \\times N`` recurrence matrix — suitable for long climate, EEG, or genomic series (``N \\ge 50{,}000``).

Specify either distance threshold `epsilon` or target recurrence rate `fixed_rate` (e.g. `fixed_rate=0.10`),
which calibrates `epsilon` automatically via pairwise distance quantiles. Optionally supply `data2`
for matrix-free cross-recurrence analysis.
"""
function streaming_rqa_moments_test(
    data,
    epsilon::Union{Nothing, Real}=nothing;
    data2=nothing,
    fixed_rate::Union{Nothing, Real}=nothing,
    metric_norm::Symbol=:euclidean,
    lmin::Int=2,
    window_range=collect(1:20),
    seqs::String="recurrences",
    metric::String="determinism",
    null_model::Symbol=:markov,
    markov_params=nothing,
    period::Union{Nothing, Int}=nothing,
    phase_offset::Int=0,
    tail_method::Symbol=:auto,
    cov_correction::Symbol=:none,
    cov_bandwidth::Union{Nothing, Int}=nothing
)
    if seqs ∉ ["double", "recurrences", "poincare"]
        error("'seqs' must be either 'double', 'recurrences' or 'poincare'")
    end
    null_model in (:iid, :markov, :periodic_markov) ||
        error("'null_model' must be :iid, :markov, or :periodic_markov")
    metric_norm in (:euclidean, :chebyshev) ||
        error("'metric_norm' must be :euclidean or :chebyshev")

    X = _as_point_matrix(data)
    Y = data2 === nothing ? X : _as_point_matrix(data2)
    size(X, 2) == size(Y, 2) || throw(ArgumentError("data and data2 must have equal state-space dimension"))
    n_rows = size(X, 1)
    n_cols = size(Y, 1)

    win_range_eff = collect(window_range)
    isempty(win_range_eff) && error("window_range cannot be empty")
    max_diag = min(n_rows, n_cols) - lmin
    maximum(win_range_eff) <= max_diag || error("Diagonal length must be at least lmin ($lmin)")

    eps_eff = if epsilon !== nothing
        Float64(epsilon)
    elseif fixed_rate !== nothing
        (0.0 < fixed_rate < 1.0) || throw(ArgumentError("fixed_rate must lie in (0, 1)"))
        # Deterministic subsample of distances across sampled lags to estimate quantile epsilon
        rng_q = Random.MersenneTwister(2026)
        n_samp = min(20_000, n_rows * max(1, min(n_cols, 50)))
        dists = Vector{Float64}(undef, n_samp)
        @inbounds for s in 1:n_samp
            i = rand(rng_q, 1:n_rows)
            j = rand(rng_q, 1:n_cols)
            dists[s] = _point_dist(X, i, Y, j, metric_norm)
        end
        Float64(StatsBase.quantile(dists, Float64(fixed_rate)))
    else
        throw(ArgumentError("Specify either `epsilon` or `fixed_rate`"))
    end

    K = length(win_range_eff)
    segments_by_win = Vector{Vector{Tuple{Vector{Int}, Int}}}(undef, K)
    tot_rec = 0
    tot_pts = 0
    is_poinc = (seqs == "poincare")

    for (idx, w) in enumerate(win_range_eff)
        dlen = w >= 0 ? min(n_rows, n_cols - w) : min(n_rows + w, n_cols)
        bvec = Vector{Int}(undef, dlen)
        r0 = w >= 0 ? 1 : (1 - w)
        c0 = w >= 0 ? (1 + w) : 1
        @inbounds for k in 0:(dlen - 1)
            hit = _point_dist(X, r0 + k, Y, c0 + k, metric_norm) <= eps_eff
            hit && (tot_rec += 1)
            bvec[k + 1] = is_poinc ? (hit ? 0 : 1) : (hit ? 1 : 0)
        end
        tot_pts += dlen
        segments_by_win[idx] = [(bvec, r0)]
    end

    p_rr = tot_pts > 0 ? tot_rec / tot_pts : 0.0
    res = _rqa_moments_from_segments(
        segments_by_win, win_range_eff, p_rr;
        lmin=lmin, seqs=seqs, metric=metric,
        null_model=null_model, direction=:diagonal,
        markov_params=markov_params, period=period, phase_offset=phase_offset,
        tail_method=tail_method, cov_correction=cov_correction, cov_bandwidth=cov_bandwidth
    )
    res["Epsilon"] = eps_eff
    res["RecurrenceRate"] = p_rr
    return res
end
