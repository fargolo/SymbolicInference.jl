using Random

"""
    rqa_resonance_beating_test(x::AbstractVector{<:Real}, fs::Real,
                               f_primary::Real, f_secondary::Real;
                               epsilon::Real=0.5, lmin::Int=3,
                               use_hilbert::Bool=true, pad::Int=64,
                               null_model::Symbol=:iid)

Test for multimode oscillation, frequency resonance, and amplitude/phase-velocity
beating between a primary frequency `f_primary` and a secondary frequency
`f_secondary` in a sampled 1D signal `x` (sampling rate `fs`).

When `use_hilbert=true`, `x` is first embedded onto the damping-invariant 4D
Hilbert unit cylinder via [`hilbert_unit_cylinder`](@ref) at quarter-period lag
`d = compute_quarter_period_delay(fs, f_primary)`. Otherwise, a standardized 2D
delay embedding at the same lag is used.

Recurrence quantification moments (`rqa_moments_test`) are evaluated across lags
spanning `T_1 = fs / f_primary`, `T_2 = fs / f_secondary`, the beat period
`T_beat = fs / |f_secondary - f_primary|`, and `T_beat / 2`, alongside both
Poincaré gap analysis (`seqs="poincare"`) and normalized spectral projection of the
instantaneous phase-advance series `Δφ_d(t)` onto the beat frequency `Δf = |f_secondary - f_primary|`.

Returns a named tuple `(rqa_rec, rqa_poinc, rmat, lag_T1, lag_T2, lag_beat, z_global, p_global, z_primary, z_secondary_shelf, z_beat_peak, z_poincare_global, z_poincare_max, beat_power, beat_score)`.
"""
function rqa_resonance_beating_test(x::AbstractVector{<:Real}, fs::Real,
                                    f_primary::Real, f_secondary::Real;
                                    epsilon::Real=0.5, lmin::Int=3,
                                    use_hilbert::Bool=true, pad::Int=64,
                                    null_model::Symbol=:iid)
    @assert fs > 0 "Sampling frequency fs must be positive"
    @assert f_primary > 0 && f_secondary > 0 "Mode frequencies must be positive"
    @assert lmin >= 1 "lmin must be >= 1"

    d = compute_quarter_period_delay(fs, f_primary)
    hil = hilbert_unit_cylinder(x; delay_samples=d, pad=pad)
    N_cyl = size(hil.cylinder_4d, 1)
    @assert N_cyl > lmin + 4 "Signal too short after embedding for lmin=$lmin"

    pts_mat = if use_hilbert
        hil.cylinder_4d
    else
        xf = Float64.(x)
        x_norm = (xf .- mean(xf)) ./ max(std(xf), 1e-12)
        hcat(x_norm[1:N_cyl], x_norm[(1 + d):(N_cyl + d)])
    end

    rmat = RecurrenceMatrix(StateSpaceSet(pts_mat), Float64(epsilon))

    max_valid_lag = N_cyl - lmin - 1
    lag_T1 = clamp(round(Int, fs / f_primary), 2, max_valid_lag)
    lag_T2 = clamp(round(Int, fs / f_secondary), 2, max_valid_lag)
    df_beat = abs(Float64(f_secondary) - Float64(f_primary))
    lag_beat = df_beat > 0 ? clamp(round(Int, fs / df_beat), 4, max_valid_lag) : lag_T1
    lag_half = df_beat > 0 ? clamp(round(Int, fs / (2.0 * df_beat)), 2, max_valid_lag) : max(2, div(lag_T1, 2))

    min_lag = max(2, div(min(lag_T1, lag_T2, lag_half), 2))
    max_lag = min(max_valid_lag, max(lag_T1, lag_T2, lag_beat) + max(4, div(lag_T1, 2)))
    step_lag = max(1, div(max_lag - min_lag, 40))

    win_candidates = vcat(collect(min_lag:step_lag:max_lag), [lag_T1, lag_T2, lag_beat, lag_half])
    win_range = sort!(unique(filter(w -> 2 <= w <= max_valid_lag, win_candidates)))
    isempty(win_range) && (win_range = [min(max_valid_lag, max(2, lag_T1))])

    rqa_rec = rqa_moments_test(rmat; lmin=lmin, window_range=win_range,
                               seqs="recurrences", metric="determinism", null_model=null_model)
    rqa_poinc = rqa_moments_test(rmat; lmin=lmin, window_range=win_range,
                                 seqs="poincare", metric="determinism", null_model=null_model)

    # Instantaneous phase-velocity modulation at Δf = |f_secondary - f_primary|
    runs = extract_phase_runs(hil.u, hil.v, d)
    dphi_c = runs.dphi_lag .- mean(runs.dphi_lag)
    N_dp = length(dphi_c)
    beat_power = 0.0
    if df_beat > 0 && N_dp >= 4
        t_dp = collect(0:(N_dp - 1)) ./ Float64(fs)
        c_proj = dot(dphi_c, cos.(2π .* df_beat .* t_dp)) / sqrt(N_dp / 2.0)
        s_proj = dot(dphi_c, sin.(2π .* df_beat .* t_dp)) / sqrt(N_dp / 2.0)
        var_dp = max(var(dphi_c), 1e-12)
        beat_power = (c_proj^2 + s_proj^2) / var_dp
    end

    w_vec = rqa_rec["Window"]
    z_vec = rqa_rec["ZScores"]

    band_z = function (target_lag)
        lo = round(Int, 0.85 * target_lag)
        hi = round(Int, 1.15 * target_lag)
        idxs = findall(w -> lo <= w <= hi, w_vec)
        if isempty(idxs)
            return z_vec[argmin(abs.(w_vec .- target_lag))]
        end
        return maximum(z_vec[idxs])
    end

    z_primary = band_z(lag_T1)
    z_secondary_shelf = band_z(lag_T2)
    z_beat_peak = z_vec[argmin(abs.(w_vec .- lag_beat))]
    z_poincare_max = isempty(rqa_poinc["ZScores"]) ? 0.0 : maximum(rqa_poinc["ZScores"])
    z_poincare_global = rqa_poinc["Global"].z_score

    beat_score = 0.5 * beat_power + max(0.0, z_secondary_shelf) + max(0.0, z_beat_peak)

    return (
        rqa_rec = rqa_rec,
        rqa_poinc = rqa_poinc,
        rmat = rmat,
        lag_T1 = lag_T1,
        lag_T2 = lag_T2,
        lag_beat = lag_beat,
        z_global = rqa_rec["Global"].z_score,
        p_global = rqa_rec["Global"].p_value,
        z_primary = z_primary,
        z_secondary_shelf = z_secondary_shelf,
        z_beat_peak = z_beat_peak,
        z_poincare_global = z_poincare_global,
        z_poincare_max = z_poincare_max,
        beat_power = beat_power,
        beat_score = beat_score
    )
end

# Fast count of 1-runs of length >= lmin (total length contributing to DET) for circularly shifted binary sequences
function _det_total_and_count(seq::AbstractVector{Bool}, lmin::Int)
    tot_len = 0
    ones_tot = 0
    cur = 0
    @inbounds for i in eachindex(seq)
        if seq[i]
            ones_tot += 1
            cur += 1
        else
            if cur >= lmin
                tot_len += cur
            end
            cur = 0
        end
    end
    if cur >= lmin
        tot_len += cur
    end
    return tot_len, ones_tot
end

"""
    cross_coincidence_test(x::AbstractVector{<:Real}, y::AbstractVector{<:Real};
                           delay_samples::Int=8, epsilon::Real=0.5, lmin::Int=3,
                           n_slides::Int=100, use_hilbert::Bool=true,
                           tol_rad::Real=0.58, pad::Int=64,
                           null_model::Symbol=:markov,
                           rng=Random.default_rng())

Evaluate zero-lag dynamical coupling and temporal coincidence between two aligned
signals `x` and `y` using:
1. Joint Recurrence Matrix (`JointRecurrenceMatrix`) and Cross Recurrence Matrix
   (`CrossRecurrenceMatrix`) analytical determinism moments via [`rqa_moments_test`](@ref)
   (defaulting to `null_model=:markov` so autocorrelated marginals do not inflate Z-scores).
2. Zero-lag Cross-Recurrence synchronization rate and instantaneous Hilbert phase-step
   coherence `mean(cos(Δφ_x(t) - Δφ_y(t)))`.
3. Empirical calibration against `n_slides` circular time-slide surrogates of `y`.

Returns a named tuple `(jrm_test, crm_test, jrm, crm, det_jrm, det_crm, sync_crm, z_jrm_analytical, z_crm_analytical, phase_coherence, det_jrm_slide_null, z_slide_jrm, p_slide_jrm, sync_crm_slide_null, z_slide_crm, p_slide_crm, phase_slide_null, z_slide_phase, p_slide_phase, composite_z)`.
"""
function cross_coincidence_test(x::AbstractVector{<:Real}, y::AbstractVector{<:Real};
                                delay_samples::Int=8, epsilon::Real=0.5, lmin::Int=3,
                                n_slides::Int=100, use_hilbert::Bool=true,
                                tol_rad::Real=0.58, pad::Int=64,
                                null_model::Symbol=:markov,
                                rng::AbstractRNG=Random.default_rng())
    N_raw = min(length(x), length(y))
    @assert N_raw > delay_samples + lmin + 4 "Signals too short for delay=$delay_samples and lmin=$lmin"
    xv = @view x[1:N_raw]
    yv = @view y[1:N_raw]

    hx = hilbert_unit_cylinder(xv; delay_samples=delay_samples, pad=pad)
    hy = hilbert_unit_cylinder(yv; delay_samples=delay_samples, pad=pad)
    N_cyl = min(size(hx.cylinder_4d, 1), size(hy.cylinder_4d, 1))

    mat_x, mat_y = if use_hilbert
        hx.cylinder_4d[1:N_cyl, :], hy.cylinder_4d[1:N_cyl, :]
    else
        x_f = Float64.(xv)
        y_f = Float64.(yv)
        xn = (x_f .- mean(x_f)) ./ max(std(x_f), 1e-12)
        yn = (y_f .- mean(y_f)) ./ max(std(y_f), 1e-12)
        hcat(xn[1:N_cyl], xn[(1 + delay_samples):(N_cyl + delay_samples)]),
        hcat(yn[1:N_cyl], yn[(1 + delay_samples):(N_cyl + delay_samples)])
    end

    sx = StateSpaceSet(mat_x)
    sy = StateSpaceSet(mat_y)

    rx = RecurrenceMatrix(sx, Float64(epsilon))
    ry = RecurrenceMatrix(sy, Float64(epsilon))
    jrm = JointRecurrenceMatrix(sx, sy, Float64(epsilon))
    crm = CrossRecurrenceMatrix(sx, sy, Float64(epsilon))

    max_win = min(60, N_cyl - lmin - 1)
    step_w = max(1, div(max_win - 2, 24))
    win_range = collect(2:step_w:max_win)

    jrm_test = rqa_moments_test(jrm; lmin=lmin, window_range=win_range,
                                seqs="recurrences", metric="determinism", null_model=null_model)
    crm_test = rqa_moments_test(crm; lmin=lmin, window_range=win_range,
                                seqs="recurrences", metric="determinism", null_model=null_model)

    det_jrm = jrm_test["Global"].det_observed
    det_crm = crm_test["Global"].det_observed

    dphi_x = hx.dphi[1:N_cyl]
    dphi_y = hy.dphi[1:N_cyl]
    phase_coherence = mean(cos.(dphi_x .- dphi_y))

    # Circular time-slide surrogates on recurrence matrices & phase differences
    rx_dense = Matrix{Bool}(rx)
    ry_dense = Matrix{Bool}(ry)
    crm_dense = Matrix{Bool}(crm)

    sync_crm = mean(crm_dense[k, k] for k in 1:N_cyl)

    min_shift = clamp(delay_samples + 1, 1, max(1, div(N_cyl, 3)))
    max_shift = max(min_shift, N_cyl - min_shift)
    valid_shifts = min_shift <= max_shift ? collect(min_shift:max_shift) : collect(1:max(1, N_cyl - 1))

    det_jrm_null = Vector{Float64}(undef, n_slides)
    sync_crm_null = Vector{Float64}(undef, n_slides)
    phase_null = Vector{Float64}(undef, n_slides)
    diag_buf = Vector{Bool}(undef, N_cyl)

    for s in 1:n_slides
        shift = valid_shifts[rand(rng, 1:length(valid_shifts))]
        # Circularly shifted JRM determinism across win_range
        tot_det_len = 0
        tot_ones = 0
        for w in win_range
            len_diag = N_cyl - w
            len_diag < lmin && continue
            @inbounds for k in 1:len_diag
                i1 = k
                j1 = k + w
                i2 = mod1(i1 + shift, N_cyl)
                j2 = mod1(j1 + shift, N_cyl)
                diag_buf[k] = rx_dense[i1, j1] & ry_dense[i2, j2]
            end
            dl, ot = _det_total_and_count(view(diag_buf, 1:len_diag), lmin)
            tot_det_len += dl
            tot_ones += ot
        end
        det_jrm_null[s] = tot_ones > 0 ? tot_det_len / tot_ones : 0.0

        # Circularly shifted zero-lag cross recurrence synchronization & phase coherence
        sync_cnt = 0
        c_sum = 0.0
        @inbounds for k in 1:N_cyl
            k_sh = mod1(k + shift, N_cyl)
            sync_cnt += Int(crm_dense[k, k_sh])
            c_sum += cos(dphi_x[k] - dphi_y[k_sh])
        end
        sync_crm_null[s] = sync_cnt / N_cyl
        phase_null[s] = c_sum / N_cyl
    end

    μ_j = mean(det_jrm_null)
    σ_j = std(det_jrm_null)
    z_slide_jrm = σ_j > 1e-12 ? (det_jrm - μ_j) / σ_j : (det_jrm > μ_j + 1e-12 ? 10.0 : 0.0)
    p_slide_jrm = (1.0 + count(>=(det_jrm), det_jrm_null)) / (n_slides + 1.0)

    μ_c = mean(sync_crm_null)
    σ_c = std(sync_crm_null)
    z_slide_crm = σ_c > 1e-12 ? (sync_crm - μ_c) / σ_c : (sync_crm > μ_c + 1e-12 ? 10.0 : 0.0)
    p_slide_crm = (1.0 + count(>=(sync_crm), sync_crm_null)) / (n_slides + 1.0)

    μ_p = mean(phase_null)
    σ_p = std(phase_null)
    z_slide_phase = σ_p > 1e-12 ? (phase_coherence - μ_p) / σ_p : (phase_coherence > μ_p + 1e-12 ? 10.0 : 0.0)
    p_slide_phase = (1.0 + count(>=(phase_coherence), phase_null)) / (n_slides + 1.0)

    composite_z = (z_slide_jrm + z_slide_crm + z_slide_phase) / sqrt(3.0)

    return (
        jrm_test = jrm_test,
        crm_test = crm_test,
        jrm = jrm,
        crm = crm,
        det_jrm = det_jrm,
        det_crm = det_crm,
        sync_crm = sync_crm,
        z_jrm_analytical = jrm_test["Global"].z_score,
        z_crm_analytical = crm_test["Global"].z_score,
        phase_coherence = phase_coherence,
        det_jrm_slide_null = det_jrm_null,
        z_slide_jrm = z_slide_jrm,
        p_slide_jrm = p_slide_jrm,
        sync_crm_slide_null = sync_crm_null,
        z_slide_crm = z_slide_crm,
        p_slide_crm = p_slide_crm,
        phase_slide_null = phase_null,
        z_slide_phase = z_slide_phase,
        p_slide_phase = p_slide_phase,
        composite_z = composite_z
    )
end

"""
    sliding_pole_scan(x::AbstractVector{<:Real}, window_size::Int, step_size::Int;
                      delay_samples::Int=8, lmin::Int=3, tol_rad::Real=0.58,
                      pad::Int=64, method::Symbol=:phase, epsilon::Real=0.5,
                      laplace::Real=0.5, baseline_markov=nothing)

Slide a window of length `window_size` (advancing by `step_size`) across `x`,
tracking phase-lock persistence (`method=:phase`, via [`extract_phase_runs`](@ref))
or local recurrence persistence (`method=:recurrence`) in each window.

For each window, estimates 1st-order Markov transition parameters `(p00, p01, p10, p11)`
and computes:
- `z0`, `gap`: dominant pole and gap `z0 - 1` of the Markov run-avoidance GF via
  `AnalyticComb.markov_dominant_pole`.
- `persistence_pole`, `persistence_gap`: `1 / p11` and `1 / p11 - 1` (vanishing toward `0`
  as coherent locking stabilizes).
- `z_scores`: exact Markov BGF Z-score of observed run persistence against `baseline_markov`
  (or pooled signal Markov parameters when `baseline_markov=nothing`).
- `z_local`: clustering Z-score against the window's own Markov parameters.

Returns a named tuple `(starts, ends, centers, z0, gap, persistence_pole, persistence_gap, p11, p_stat, prograde_rate, max_run, z_scores, z_local, baseline_markov)`.
"""
function sliding_pole_scan(x::AbstractVector{<:Real}, window_size::Int, step_size::Int;
                           delay_samples::Int=8, lmin::Int=3, tol_rad::Real=0.58,
                           pad::Int=64, method::Symbol=:phase, epsilon::Real=0.5,
                           laplace::Real=0.5, baseline_markov=nothing)
    N = length(x)
    @assert 1 <= window_size <= N "window_size=$window_size must satisfy 1 <= window_size <= length(x)=$N"
    @assert step_size >= 1 "step_size must be >= 1"
    @assert method in (:phase, :recurrence) "method must be :phase or :recurrence"
    @assert lmin >= 1 "lmin must be >= 1"

    starts = collect(1:step_size:(N - window_size + 1))
    M = length(starts)
    ends = starts .+ (window_size - 1)
    centers = 0.5 .* (starts .+ ends)

    bin_seqs = Vector{Vector{Int}}(undef, M)
    local_params = Vector{NamedTuple}(undef, M)
    rates = Vector{Float64}(undef, M)
    max_runs = Vector{Int}(undef, M)
    obs_det_lens = Vector{Int}(undef, M)

    for (idx, s) in enumerate(starts)
        xw = @view x[s:(s + window_size - 1)]
        if method == :phase
            hil = hilbert_unit_cylinder(xw; delay_samples=delay_samples, pad=pad)
            runs = extract_phase_runs(hil.u, hil.v, delay_samples; tol_rad=tol_rad)
            bseq = runs.binary_seq
            rates[idx] = runs.prograde_rate
            max_runs[idx] = runs.max_run
            obs_det_lens[idx] = isempty(runs.one_runs) ? 0 : sum(len for len in runs.one_runs if len >= lmin; init=0)
        else
            hil = hilbert_unit_cylinder(xw; delay_samples=delay_samples, pad=pad)
            rm = Matrix{Int}(RecurrenceMatrix(StateSpaceSet(hil.cylinder_4d), Float64(epsilon)))
            lag = min(delay_samples, max(1, size(rm, 1) - lmin - 1))
            bseq = Int.(LinearAlgebra.diag(rm, lag))
            vals, lens = StatsBase.rle(bseq)
            one_runs = [lens[k] for k in eachindex(vals) if vals[k] == 1]
            rates[idx] = mean(bseq)
            max_runs[idx] = isempty(one_runs) ? 0 : maximum(one_runs)
            obs_det_lens[idx] = sum(len for len in one_runs if len >= lmin; init=0)
        end
        bin_seqs[idx] = bseq
        local_params[idx] = AnalyticComb.estimate_markov_params(bseq; laplace=laplace)
    end

    base_mp = isnothing(baseline_markov) ?
              AnalyticComb.estimate_markov_params(bin_seqs; laplace=laplace) :
              baseline_markov

    z0_vec = Vector{Float64}(undef, M)
    gap_vec = Vector{Float64}(undef, M)
    ppole_vec = Vector{Float64}(undef, M)
    pgap_vec = Vector{Float64}(undef, M)
    p11_vec = Vector{Float64}(undef, M)
    pstat_vec = Vector{Float64}(undef, M)
    z_vec = Vector{Float64}(undef, M)
    z_loc_vec = Vector{Float64}(undef, M)

    for idx in 1:M
        mp = local_params[idx]
        n_win = length(bin_seqs[idx])
        p11_vec[idx] = mp.p11
        pstat_vec[idx] = mp.p_stat

        pole = AnalyticComb.markov_dominant_pole(mp.p00, mp.p01, mp.p10, mp.p11, lmin)
        z0_vec[idx] = pole.z0
        gap_vec[idx] = pole.gap
        ppole_vec[idx] = pole.persistence_pole
        pgap_vec[idx] = pole.persistence_gap

        obs = obs_det_lens[idx]

        # Baseline Markov BGF Z-score
        mom_base = AnalyticComb.markov_bin_runs_moments(
            base_mp.p00, base_mp.p01, base_mp.p10, base_mp.p11, lmin, n_win;
            mode="length_ge", init_probs=(base_mp.q_stat, base_mp.p_stat)
        )
        z_vec[idx] = mom_base.std > 1e-12 ? (obs - mom_base.mean) / mom_base.std : 0.0

        # Local Markov clustering Z-score
        mom_loc = AnalyticComb.markov_bin_runs_moments(
            mp.p00, mp.p01, mp.p10, mp.p11, lmin, n_win;
            mode="length_ge", init_probs=(mp.q_stat, mp.p_stat)
        )
        z_loc_vec[idx] = mom_loc.std > 1e-12 ? (obs - mom_loc.mean) / mom_loc.std : 0.0
    end

    return (
        starts = starts,
        ends = ends,
        centers = centers,
        z0 = z0_vec,
        gap = gap_vec,
        persistence_pole = ppole_vec,
        persistence_gap = pgap_vec,
        p11 = p11_vec,
        p_stat = pstat_vec,
        prograde_rate = rates,
        max_run = max_runs,
        z_scores = z_vec,
        z_local = z_loc_vec,
        baseline_markov = base_mp
    )
end
