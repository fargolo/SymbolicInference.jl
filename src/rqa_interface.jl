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

function _extract_rqa_segments(
    mat::AbstractMatrix,
    is_cross::Bool,
    w_idx::Int,
    direction::Symbol,
    theiler::Int
)
    if direction == :diagonal
        return [vec(LinearAlgebra.diag(mat, w_idx))]
    elseif direction == :vertical
        n_rows, n_cols = size(mat)
        if !is_cross && n_rows == n_cols && theiler > 0
            segs = Vector{Vector{eltype(mat)}}()
            if w_idx - theiler >= 1
                push!(segs, vec(mat[1:(w_idx - theiler), w_idx]))
            end
            if w_idx + theiler <= n_rows
                push!(segs, vec(mat[(w_idx + theiler):n_rows, w_idx]))
            end
            return segs
        else
            return [vec(mat[:, w_idx])]
        end
    else
        error("Unsupported direction '$direction'. Choose :diagonal or :vertical.")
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
            return (p00 = p11, p01 = p10, p10 = p01, p11 = p00)
        end
        return (p00 = p00, p01 = p01, p10 = p10, p11 = p11)
    else
        p00, p01, p10, p11 = Float64.(markov_params[1:4])
        if seqs == "poincare"
            return (p00 = p11, p01 = p10, p10 = p01, p11 = p00)
        end
        return (p00 = p00, p01 = p01, p10 = p10, p11 = p11)
    end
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

    mat = Matrix(rec_matrix)
    mat_len = size(mat, 1)
    
    if mat_len < window_range[end]
        println("Largest range in 'window_range' must be smaller than matrix length")
        return(NaN)
    end 
    
    probs = []
    motifs_inds_duration = []

    p = rec_matrix isa AbstractMatrix && !(rec_matrix isa RecurrenceMatrix || rec_matrix isa CrossRecurrenceMatrix || rec_matrix isa JointRecurrenceMatrix) ?
        Float64(mean(!iszero, mat)) :
        Float64(RecurrenceAnalysis.recurrencerate(rec_matrix))
    q = 1.0 - p
    if verbose
        println("\n RR is: ", p)
        println("P and Q are: ", p, " and ", q)
    end

    mkv = nothing
    if null_model == :markov
        all_active = [_to_binary_vec(LinearAlgebra.diag(mat, i), seqs) for i in window_range]
        mkv = _resolve_markov_params(markov_params, all_active, seqs)
    end

    for i in window_range
        try
            cur_len = mat_len - i
            diag_vec = LinearAlgebra.diag(mat, i)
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
        [window_range,
         probs,
         motifs_inds_duration]))
end


"""
    rqa_moments_test(rec_matrix::Union{RecurrenceMatrix,CrossRecurrenceMatrix,JointRecurrenceMatrix,AbstractMatrix};
                     lmin::Int=2, window_range=nothing, seqs="recurrences", metric="determinism",
                     null_model::Symbol=:iid, direction::Symbol=:diagonal,
                     markov_params=nothing, theiler::Int=1)

Perform analytical hypothesis testing on Recurrence Quantification Analysis (RQA) diagonal
(`direction=:diagonal`, e.g. Determinism `DET`) or vertical (`direction=:vertical`, e.g. Laminarity `LAM`
and Trapping Time `TT`) statistics using exact moments (`mean`, `var`, `std`) derived from
Bivariate Generating Functions (BGFs) in `AnalyticComb.jl`.

# Arguments
- `rec_matrix`: A `RecurrenceMatrix`, `CrossRecurrenceMatrix`, `JointRecurrenceMatrix`, or binary `AbstractMatrix`.
- `lmin::Int=2`: Minimum run length threshold ``l_{\\min}`` (standard RQA default is 2).
- `window_range=nothing`: Off-diagonal lags (`direction=:diagonal`, defaults to `1:6`) or column indices
  (`direction=:vertical`, defaults to `1:size(rec_matrix, 2)`).
- `seqs="recurrences"`: Sequence type (`"recurrences"` for 1-runs, `"poincare"` for 0-runs, or `"double"` for both).
- `metric="determinism"`:
  - `"determinism"` (or `"length_ge"`): Total number of points in runs of length ``\\ge l_{\\min}`` (numerator of `DET` or `LAM`).
  - `"motif_count"` (or `"count_ge"`): Number of distinct runs/lines of length ``\\ge l_{\\min}``.
  - `"exact_length"` (or `"count_eq"`): Count of lines of exact length ``l_{\\min}`` (line-length histogram ``P(l_{\\min})``).
- `null_model::Symbol=:iid`: `:iid` (Bernoulli trials with ``p = RR``) or `:markov` (1st-order Markov chain
  calibrated on the recurrence segments or supplied via `markov_params`).
- `direction::Symbol=:diagonal`: `:diagonal` (lag off-diagonals) or `:vertical` (columns, with Theiler exclusion
  `theiler` around the main diagonal for square non-cross recurrence matrices).
- `markov_params=nothing`: Optional `(p00, p01, p10, p11)` NamedTuple or Tuple calibrated on external reference noise.
- `theiler::Int=1`: Main-diagonal exclusion half-width for `direction=:vertical` on square matrices.

# Returns
A `Dict{String, Any}` containing `"Window"`, `"Observed"`, `"Expected"`, `"Std"`, `"ZScores"`, `"PValues"`,
`"Global"`, `"NullModel"`, `"Direction"`, and `"MarkovParams"`.
"""
function rqa_moments_test(
    rec_matrix::Union{RecurrenceMatrix,CrossRecurrenceMatrix,JointRecurrenceMatrix,AbstractMatrix};
    lmin::Int=2, window_range=nothing, seqs="recurrences", metric="determinism",
    null_model::Symbol=:iid, direction::Symbol=:diagonal,
    markov_params=nothing, theiler::Int=1)

    if seqs ∉ ["double", "recurrences", "poincare"]
        error("'seqs' must be either 'double', 'recurrences' or 'poincare'")
    end
    null_model in (:iid, :markov) || error("'null_model' must be :iid or :markov")
    direction in (:diagonal, :vertical) || error("'direction' must be :diagonal or :vertical")

    mat = Matrix(rec_matrix)
    n_rows, n_cols = size(mat)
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

    bgf_mode = if metric in ("determinism", "length_ge")
        seqs == "double" ? error("metric='determinism' requires seqs='recurrences' or 'poincare'") : "length_ge"
    elseif metric in ("motif_count", "count_ge")
        seqs == "double" ? "double_count_ge" : "count_ge"
    elseif metric in ("exact_length", "count_eq")
        seqs == "double" ? error("metric='exact_length' requires seqs='recurrences' or 'poincare'") : "count_eq"
    else
        error("Unsupported metric '$metric'. Choose 'determinism', 'motif_count', or 'exact_length'.")
    end

    p = rec_matrix isa AbstractMatrix && !(rec_matrix isa RecurrenceMatrix || rec_matrix isa CrossRecurrenceMatrix || rec_matrix isa JointRecurrenceMatrix) ?
        Float64(mean(!iszero, mat)) :
        Float64(RecurrenceAnalysis.recurrencerate(rec_matrix))
    q = 1.0 - p
    p_eff, q_eff = seqs == "poincare" ? (q, p) : (p, q)

    segments_by_win = Vector{Vector{Vector{Int}}}(undef, length(win_range_eff))
    all_active_segs = Vector{Vector{Int}}()
    for (idx, w_idx) in enumerate(win_range_eff)
        raw_segs = _extract_rqa_segments(mat, is_cross, w_idx, direction, theiler)
        bin_segs = [_to_binary_vec(s, seqs) for s in raw_segs if !isempty(s)]
        segments_by_win[idx] = bin_segs
        append!(all_active_segs, bin_segs)
    end

    mkv = nothing
    if null_model == :markov
        mkv = _resolve_markov_params(markov_params, all_active_segs, seqs)
    end

    obs_vec = Float64[]
    exp_vec = Float64[]
    var_vec = Float64[]
    std_vec = Float64[]
    z_vec = Float64[]
    pval_vec = Float64[]

    total_active_points = 0
    total_expected_active = 0.0
    p_active_null = if seqs == "double"
        1.0
    elseif null_model == :markov
        denom = mkv.p01 + mkv.p10
        denom > 0 ? mkv.p01 / denom : p_eff
    else
        p_eff
    end

    for (idx, w_idx) in enumerate(win_range_eff)
        segs = segments_by_win[idx]
        obs_w = 0.0
        exp_w = 0.0
        var_w = 0.0

        for bseg in segs
            seg_len = length(bseg)
            if seqs == "double"
                total_active_points += seg_len
            else
                total_active_points += count(==(1), bseg)
            end
            total_expected_active += seg_len * p_active_null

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
            else
                AnalyticComb.markov_bin_runs_moments(mkv.p00, mkv.p01, mkv.p10, mkv.p11, lmin, seg_len; mode=bgf_mode)
            end

            obs_w += obs_seg
            exp_w += mom.mean
            var_w += mom.var
        end

        std_w = sqrt(max(0.0, var_w))
        z_i = std_w > 0 ? (obs_w - exp_w) / std_w : 0.0
        p_i = Distributions.ccdf(Distributions.Normal(0.0, 1.0), z_i)

        push!(obs_vec, obs_w)
        push!(exp_vec, exp_w)
        push!(var_vec, var_w)
        push!(std_vec, std_w)
        push!(z_vec, z_i)
        push!(pval_vec, p_i)
    end

    tot_obs = sum(obs_vec)
    tot_exp = sum(exp_vec)
    tot_var = sum(var_vec)
    tot_std = sqrt(max(0.0, tot_var))
    tot_z = tot_std > 0 ? (tot_obs - tot_exp) / tot_std : 0.0
    tot_pval = Distributions.ccdf(Distributions.Normal(0.0, 1.0), tot_z)
    tot_pval_2s = 2.0 * Distributions.ccdf(Distributions.Normal(0.0, 1.0), abs(tot_z))
    cheb_bound = tot_z > 0 ? 1.0 / (1.0 + tot_z^2) : 1.0

    det_obs = total_active_points > 0 ? tot_obs / total_active_points : NaN
    det_exp = total_expected_active > 0 ? tot_exp / total_expected_active : NaN

    global_summary = (
        observed = tot_obs,
        expected = tot_exp,
        var = tot_var,
        std = tot_std,
        z_score = tot_z,
        p_value = tot_pval,
        p_value_twosided = tot_pval_2s,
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
        "Global" => global_summary,
        "NullModel" => String(null_model),
        "Direction" => String(direction),
        "MarkovParams" => mkv
    )
end
