# ---------------------------------------------------------------------------
# Phase 2.2: Hilbert Phase-Cylinder Embedding & Symbolic Discretization
# ---------------------------------------------------------------------------

function _fft_pow2!(a::Vector{ComplexF64}, invert::Bool)
    n = length(a)
    j = 1
    for i in 2:n
        bit = n >> 1
        while j > bit
            j -= bit
            bit >>= 1
        end
        j += bit
        if i < j
            a[i], a[j] = a[j], a[i]
        end
    end

    len = 2
    while len <= n
        ang = (invert ? 2.0 * π : -2.0 * π) / len
        wlen = cis(ang)
        half = len >> 1
        for i in 1:len:n
            w = 1.0 + 0.0im
            for k in 0:(half - 1)
                u = a[i + k]
                v = a[i + k + half] * w
                a[i + k] = u + v
                a[i + k + half] = u - v
                w *= wlen
            end
        end
        len <<= 1
    end

    if invert
        a ./= n
    end
    return a
end

function _fft_complex(x::AbstractVector{<:Complex})
    n = length(x)
    n <= 1 && return ComplexF64.(x)
    if (n & (n - 1)) == 0
        a = ComplexF64.(x)
        return _fft_pow2!(a, false)
    end
    # Bluestein's chirp-z algorithm for arbitrary length n
    m = nextpow(2, 2 * n - 1)
    w_chirp = Vector{ComplexF64}(undef, n)
    for k in 0:(n - 1)
        phase_mod = mod(k * k, 2 * n)
        w_chirp[k + 1] = cis(-π * phase_mod / n)
    end
    a_buf = zeros(ComplexF64, m)
    b_buf = zeros(ComplexF64, m)
    @inbounds for k in 1:n
        a_buf[k] = ComplexF64(x[k]) * w_chirp[k]
    end
    b_buf[1] = 1.0 + 0.0im
    @inbounds for k in 1:(n - 1)
        val = conj(w_chirp[k + 1])
        b_buf[k + 1] = val
        b_buf[m - k + 1] = val
    end
    _fft_pow2!(a_buf, false)
    _fft_pow2!(b_buf, false)
    a_buf .*= b_buf
    _fft_pow2!(a_buf, true)
    out = Vector{ComplexF64}(undef, n)
    @inbounds for k in 1:n
        out[k] = a_buf[k] * w_chirp[k]
    end
    return out
end

function _ifft_complex(X::AbstractVector{<:Complex})
    n = length(X)
    n == 0 && return ComplexF64[]
    return conj.(_fft_complex(conj.(X))) ./ n
end

function _hilbert_analytic(x::AbstractVector{<:Real})
    n = length(x)
    X = _fft_complex(ComplexF64.(x))
    h_mult = zeros(Float64, n)
    h_mult[1] = 1.0
    if iseven(n)
        half = div(n, 2)
        if half >= 2
            h_mult[2:half] .= 2.0
        end
        h_mult[half + 1] = 1.0
    else
        half = div(n + 1, 2)
        if half >= 2
            h_mult[2:half] .= 2.0
        end
    end
    return _ifft_complex(X .* h_mult)
end

function _unwrap_phase(phase::AbstractVector{<:Real})
    n = length(phase)
    out = Vector{Float64}(undef, n)
    n == 0 && return out
    out[1] = Float64(phase[1])
    for i in 2:n
        dp = Float64(phase[i] - phase[i - 1])
        out[i] = out[i - 1] + atan(sin(dp), cos(dp))
    end
    return out
end


"""
    compute_quarter_period_delay(fs::Real, f_mode_hz::Real) -> Int

Compute the quarter-period embedding delay lag ``d = \\max(1, \\text{round}(f_s / (4 f_{\\text{mode}})))``
in samples to avoid oversampling persistence traps (Caveat 3 of `symbolic-blackholes`).
"""
function compute_quarter_period_delay(fs::Real, f_mode_hz::Real)
    f_mode_hz > 0 || throw(ArgumentError("Mode frequency f_mode_hz must be positive"))
    fs > 0 || throw(ArgumentError("Sampling rate fs must be positive"))
    return max(1, round(Int, Float64(fs) / (4.0 * Float64(f_mode_hz))))
end


"""
    hilbert_unit_cylinder(h::AbstractVector{<:Real}; delay_samples::Int=8, pad::Int=64)

Normalize out instantaneous amplitude decay or modulation (Caveat 2 of `symbolic-blackholes`)
by computing the reflection-padded complex analytic signal ``z(t) = h(t) + i \\mathcal{H}[h(t)]``
and projecting onto the unit phase circle:
``u(t) = \\text{Re}(z(t))/|z(t)|, \\; v(t) = \\text{Im}(z(t))/|z(t)|``.

Returns a `NamedTuple`:
- `z`: Complex analytic signal
- `env`: Instantaneous amplitude envelope ``|z(t)|``
- `u`, `v`: Unit-circle quadrature coordinates
- `phase`: Instantaneous phase in ``[-\\pi, \\pi]``
- `unwrapped_phase`: Continuous unwrapped phase
- `dphi`: Step-wise wrapped phase increment ``\\Delta \\phi(t)``
- `cylinder_4d`: ``N_{\\text{eff}} \\times 4`` matrix ``[u(t), v(t), u(t+d), v(t+d)]`` on the unit phase cylinder
"""
function hilbert_unit_cylinder(h::AbstractVector{<:Real}; delay_samples::Int=8, pad::Int=64)
    N = length(h)
    N >= 3 || throw(ArgumentError("Input signal must have length >= 3, got $N"))
    pad_eff = min(max(0, pad), N - 1)
    h_f = Float64.(h)
    h_padded = if pad_eff > 0
        vcat(reverse(h_f[2:(pad_eff + 1)]), h_f, reverse(h_f[(N - pad_eff):(N - 1)]))
    else
        h_f
    end
    z_padded = _hilbert_analytic(h_padded)
    z = z_padded[(pad_eff + 1):(pad_eff + N)]

    env = abs.(z)
    env_safe = max.(env, 1e-30)
    u = real.(z) ./ env_safe
    v = imag.(z) ./ env_safe
    phase = angle.(z)
    unwrapped = _unwrap_phase(phase)

    dphi = zeros(Float64, N)
    for i in 2:N
        dp = phase[i] - phase[i - 1]
        dphi[i] = atan(sin(dp), cos(dp))
    end
    dphi[1] = dphi[2]

    d = max(1, min(delay_samples, N - 2))
    N_eff = N - d
    cyl = zeros(Float64, N_eff, 4)
    @inbounds for i in 1:N_eff
        cyl[i, 1] = u[i]
        cyl[i, 2] = v[i]
        cyl[i, 3] = u[i + d]
        cyl[i, 4] = v[i + d]
    end

    return (
        z = z,
        env = env,
        u = u,
        v = v,
        phase = phase,
        unwrapped_phase = unwrapped,
        dphi = dphi,
        cylinder_4d = cyl
    )
end


"""
    encode_quadrant_symbols(u::AbstractVector{<:Real}, v::AbstractVector{<:Real}) -> Vector{Int}
    encode_quadrant_symbols(h::AbstractVector{<:Real}; pad::Int=64) -> Vector{Int}

Discretize a phase trajectory `(u(t), v(t))` (or raw scalar signal `h(t)` via Hilbert transform)
into the 4-letter quadrant alphabet `Σ = {1, 2, 3, 4}`:
- `1`: `u >= 0, v >= 0` (phase in `[0, π/2)`)
- `2`: `u < 0,  v >= 0` (phase in `[π/2, π)`)
- `3`: `u < 0,  v < 0`  (phase in `[-π, -π/2)`)
- `4`: `u >= 0, v < 0`  (phase in `[-π/2, 0)`)
"""
function encode_quadrant_symbols(u::AbstractVector{<:Real}, v::AbstractVector{<:Real})
    N = length(u)
    length(v) == N || throw(ArgumentError("u and v must have equal length"))
    syms = Vector{Int}(undef, N)
    @inbounds for i in 1:N
        ui, vi = u[i], v[i]
        if ui >= 0.0 && vi >= 0.0
            syms[i] = 1
        elseif ui < 0.0 && vi >= 0.0
            syms[i] = 2
        elseif ui < 0.0 && vi < 0.0
            syms[i] = 3
        else
            syms[i] = 4
        end
    end
    return syms
end

function encode_quadrant_symbols(h::AbstractVector{<:Real}; pad::Int=64)
    cyl = hilbert_unit_cylinder(h; delay_samples=1, pad=pad)
    return encode_quadrant_symbols(cyl.u, cyl.v)
end


"""
    encode_ordinal_symbols(x::AbstractVector{<:Real}; m::Int=3, d::Int=1) -> Vector{Int}

Encode scalar time series `x` into Bandt–Pompe ordinal permutation symbols of embedding dimension
`m >= 2` and delay `d >= 1`, mapping each ``m``-tuple onto its lexicographical Lehmer rank in `1:factorial(m)`.
"""
function encode_ordinal_symbols(x::AbstractVector{<:Real}; m::Int=3, d::Int=1)
    m >= 2 || throw(ArgumentError("Embedding order m must be >= 2, got $m"))
    d >= 1 || throw(ArgumentError("Delay lag d must be >= 1, got $d"))
    N = length(x) - (m - 1) * d
    N >= 1 || throw(ArgumentError("Time series too short for ordinal pattern (m=$m, d=$d)"))

    syms = Vector{Int}(undef, N)
    win = Vector{Float64}(undef, m)
    perm = Vector{Int}(undef, m)

    for i in 1:N
        @inbounds for j in 1:m
            win[j] = Float64(x[i + (j - 1) * d])
        end
        sortperm!(perm, win; alg=InsertionSort)
        code = 0
        @inbounds for j in 1:(m - 1)
            smaller = 0
            pj = perm[j]
            for r in (j + 1):m
                perm[r] < pj && (smaller += 1)
            end
            code = code * (m - j + 1) + smaller
        end
        syms[i] = code + 1
    end
    return syms
end


"""
    extract_phase_runs(u::AbstractVector{<:Real}, v::AbstractVector{<:Real}, d::Int; tol_rad::Real=0.58)

Evaluate instantaneous phase progression at lag `d`. A step `i -> i + d` is classified as a
locked prograde step (`b_i = 1`) when the phase advance ``\\Delta \\phi_d(i)`` lies within
``[\\pi/2 - \\text{tol\\_rad}, \\pi/2 + \\text{tol\\_rad}]`` or advances by one quadrant counterclockwise.
"""
function extract_phase_runs(u::AbstractVector{<:Real}, v::AbstractVector{<:Real}, d::Int; tol_rad::Real=0.58)
    N = length(u) - d
    N >= 2 || throw(ArgumentError("Window too short for delay d=$d"))
    b_prograde = zeros(Int, N)
    dphi_lag = zeros(Float64, N)
    quad_syms = encode_quadrant_symbols(u, v)
    quad_step = zeros(Int, N)

    @inbounds for i in 1:N
        re_prod = u[i + d] * u[i] + v[i + d] * v[i]
        im_prod = v[i + d] * u[i] - u[i + d] * v[i]
        dp = atan(im_prod, re_prod)
        dphi_lag[i] = dp
        q_diff = mod(quad_syms[i + d] - quad_syms[i], 4)
        quad_step[i] = q_diff
        if abs(dp - (π / 2)) <= tol_rad || q_diff == 1
            b_prograde[i] = 1
        end
    end

    vals, lens = StatsBase.rle(b_prograde)
    one_runs = [lens[k] for k in eachindex(vals) if vals[k] == 1]
    max_run = isempty(one_runs) ? 0 : maximum(one_runs)

    return (
        binary_seq = b_prograde,
        dphi_lag = dphi_lag,
        quad_syms = quad_syms,
        quad_step = quad_step,
        one_runs = one_runs,
        max_run = max_run,
        prograde_rate = mean(b_prograde)
    )
end


function _count_pattern_occurrences(syms::AbstractVector{<:Integer}, pattern::AbstractVector{<:Integer}; overlapping::Bool=true)
    n = length(syms)
    k = length(pattern)
    n < k && return 0
    cnt = 0
    i = 1
    while i <= n - k + 1
        matched = true
        @inbounds for j in 1:k
            if syms[i + j - 1] != pattern[j]
                matched = false
                break
            end
        end
        if matched
            cnt += 1
            i += overlapping ? 1 : k
        else
            i += 1
        end
    end
    return cnt
end

function _kmp_lps(pattern::AbstractVector{<:Integer})
    k = length(pattern)
    lps = zeros(Int, k)
    len = 0
    i = 2
    while i <= k
        if pattern[i] == pattern[len + 1]
            len += 1
            lps[i] = len
            i += 1
        elseif len != 0
            len = lps[len]
        else
            lps[i] = 0
            i += 1
        end
    end
    return lps
end

function _kmp_next_len(pattern::AbstractVector{<:Integer}, lps::Vector{Int}, cur_len::Int, sym::Integer)
    len = cur_len
    k = length(pattern)
    while len > 0 && (len == k || sym != pattern[len + 1])
        len = lps[len]
    end
    if sym == pattern[len + 1]
        len += 1
    end
    return len
end

function _markov_pattern_moments(
    P::AbstractMatrix{<:Real},
    pattern::AbstractVector{<:Integer},
    n::Int;
    overlapping::Bool=true,
    init_dist=nothing
)
    m = size(P, 1)
    k = length(pattern)
    p0 = init_dist === nothing ? _stationary_dist_local(P) : Float64.(init_dist)

    if k == 1
        p_sym = pattern[1]
        T_k = Float64.(P)
        M_k = zeros(Float64, m, m)
        M_k[:, p_sym] .= 1.0
        # Add step-1 indicator
        mom = AnalyticComb.transfer_matrix_moments(T_k, M_k, n - 1; init_dist=p0)
        # Step 1 contribution is exact Bernoulli(p0[p_sym]) weakly coupled; better: add dummy start state 0!
        m_aug = m + 1
        T_aug = zeros(Float64, m_aug, m_aug)
        M_aug = zeros(Float64, m_aug, m_aug)
        T_aug[1, 2:end] .= p0
        M_aug[1, 1 + p_sym] = 1.0
        T_aug[2:end, 2:end] .= T_k
        M_aug[2:end, 2:end] .= M_k
        e1 = zeros(Float64, m_aug); e1[1] = 1.0
        return AnalyticComb.transfer_matrix_moments(T_aug, M_aug, n; init_dist=e1)
    end

    # Exact KMP-Markov automaton with (m + k - 1) states + 1 dummy start state:
    # State 1: start (before X_1)
    # States 2..(m+1): matched_len == 0, last symbol = 1..m
    # States (m+2)..(m+k): matched_len == 1..(k-1), last symbol = pattern[matched_len]
    lps = _kmp_lps(pattern)
    n_states = 1 + m + (k - 1)
    T_aug = zeros(Float64, n_states, n_states)
    M_aug = zeros(Float64, n_states, n_states)

    # Initial transitions from start state 1 to X_1
    for s in 1:m
        next_len = (s == pattern[1]) ? 1 : 0
        next_state = next_len == 0 ? (1 + s) : (1 + m + next_len)
        T_aug[1, next_state] += p0[s]
    end

    # Transitions from matched_len == 0 states (states 2..m+1)
    for last_s in 1:m
        st = 1 + last_s
        for next_s in 1:m
            p_tr = Float64(P[last_s, next_s])
            p_tr == 0.0 && continue
            nl = _kmp_next_len(pattern, lps, 0, next_s)
            nxt_st = nl == 0 ? (1 + next_s) : (1 + m + nl)
            T_aug[st, nxt_st] += p_tr
        end
    end

    # Transitions from matched_len = r in 1..(k-1) (states m+2 .. m+k)
    for r in 1:(k - 1)
        st = 1 + m + r
        last_s = pattern[r]
        for next_s in 1:m
            p_tr = Float64(P[last_s, next_s])
            p_tr == 0.0 && continue
            nl = _kmp_next_len(pattern, lps, r, next_s)
            if nl == k
                nl_after = overlapping ? lps[k] : 0
                nxt_st = nl_after == 0 ? (1 + next_s) : (1 + m + nl_after)
                T_aug[st, nxt_st] += p_tr
                M_aug[st, nxt_st] = 1.0
            else
                nxt_st = nl == 0 ? (1 + next_s) : (1 + m + nl)
                T_aug[st, nxt_st] += p_tr
            end
        end
    end

    e1 = zeros(Float64, n_states)
    e1[1] = 1.0
    return AnalyticComb.transfer_matrix_moments(T_aug, M_aug, n; init_dist=e1)
end

function _stationary_dist_local(T::AbstractMatrix{<:Real})
    m = size(T, 1)
    M = Matrix{Float64}(I - T')
    M[end, :] .= 1.0
    rhs = zeros(Float64, m)
    rhs[end] = 1.0
    if abs(det(M)) > 1e-11
        pi_vec = M \ rhs
        if all(x -> x >= -1e-9, pi_vec)
            pi_vec = max.(pi_vec, 0.0)
            s = sum(pi_vec)
            s > 0 && return pi_vec ./ s
        end
    end
    v = fill(1.0 / m, m)
    acc = copy(v)
    Tt = Matrix{Float64}(T')
    for _ in 1:250
        v = Tt * v
        acc .+= v
    end
    acc ./= sum(acc)
    return acc
end


"""
    symbolic_word_test(syms::AbstractVector{<:Integer}, pattern::AbstractVector{<:Integer};
                       alphabet_size::Int=maximum(syms), null_model::Symbol=:iid,
                       overlapping::Bool=true, probs=nothing, trans_matrix=nothing,
                       tail_method::Symbol=:auto)

Test the statistical significance of an arbitrary symbolic word/motif `pattern` inside a
1D symbolic sequence `syms` over alphabet `1:alphabet_size`:

- `null_model=:iid`: Uses Guibas–Odlyzko autocorrelation polynomials (`AnalyticComb.pattern_occurrences_moments`
  and exact finite-sample `AnalyticComb.pattern_pval`, or ``O((m+k)^3 \\log n)`` `AnalyticComb.pattern_saddlepoint_pval`
  for large sequences / `tail_method=:saddlepoint`).
- `null_model=:markov`: Constructs an exact KMP–Markov transfer matrix (`AnalyticComb.pattern_markov_automaton`)
  calibrated to the empirical (or supplied `trans_matrix`) 1st-order transition probabilities,
  with exact saddle-point / Lugannani–Rice tails (`tail_method=:auto` or `:saddlepoint`) or Gaussian tails (`:gaussian`).

Returns a `NamedTuple`:
`(observed, expected, var, std, z_score, p_value, log_p_value, p_value_analytic, chernoff_bound, rate_function, null_model, tail_method)`.
"""
function symbolic_word_test(
    syms::AbstractVector{<:Integer},
    pattern::AbstractVector{<:Integer};
    alphabet_size::Int=max(maximum(syms), maximum(pattern)),
    null_model::Symbol=:iid,
    overlapping::Bool=true,
    probs=nothing,
    trans_matrix=nothing,
    tail_method::Symbol=:auto
)
    null_model in (:iid, :markov) || error("'null_model' must be :iid or :markov")
    tail_method in (:auto, :exact, :saddlepoint, :gaussian) ||
        error("'tail_method' must be :auto, :exact, :saddlepoint, or :gaussian")
    n = length(syms)
    obs = _count_pattern_occurrences(syms, pattern; overlapping=overlapping)

    if null_model == :iid
        p_vec = if probs === nothing
            [count(==(a), syms) / n for a in 1:alphabet_size]
        else
            Float64.(probs)
        end
        # Fast transfer-matrix/saddlepoint path for large n or explicit :saddlepoint
        use_sp = tail_method == :saddlepoint || (tail_method == :auto && (n > 400 || obs > 50))
        if use_sp
            sp = AnalyticComb.pattern_saddlepoint_pval(pattern, p_vec, obs, n; overlapping=overlapping, tail=:upper)
            return (
                observed = Float64(obs),
                expected = sp.mean,
                var = sp.var,
                std = sp.std,
                z_score = sp.z_score,
                p_value = sp.p_value,
                log_p_value = sp.log_p_value,
                p_value_analytic = sp.p_gaussian,
                chernoff_bound = sp.chernoff_bound,
                rate_function = sp.rate_function,
                null_model = :iid,
                tail_method = :saddlepoint
            )
        end

        mom = AnalyticComb.pattern_occurrences_moments(pattern, p_vec, n; overlapping=overlapping)
        z = mom.std > 0 ? (obs - mom.mean) / mom.std : 0.0
        p_norm = Distributions.ccdf(Distributions.Normal(0.0, 1.0), z)
        lp_norm = AnalyticComb._norm_log_ccdf(z)
        if tail_method == :gaussian
            return (
                observed = Float64(obs),
                expected = mom.mean,
                var = mom.var,
                std = mom.std,
                z_score = z,
                p_value = p_norm,
                log_p_value = lp_norm,
                p_value_analytic = p_norm,
                chernoff_bound = z > 0 ? exp(-0.5 * z * z) : 1.0,
                rate_function = z > 0 ? 0.5 * z * z : 0.0,
                null_model = :iid,
                tail_method = :gaussian
            )
        end
        p_exact = AnalyticComb.pattern_pval(pattern, p_vec, obs, n; overlapping=overlapping)
        sp_bound = AnalyticComb.pattern_saddlepoint_pval(pattern, p_vec, obs, n; overlapping=overlapping, tail=:upper)
        return (
            observed = Float64(obs),
            expected = mom.mean,
            var = mom.var,
            std = mom.std,
            z_score = z,
            p_value = p_exact,
            log_p_value = p_exact > 0.0 ? log(p_exact) : sp_bound.log_p_value,
            p_value_analytic = p_norm,
            chernoff_bound = sp_bound.chernoff_bound,
            rate_function = sp_bound.rate_function,
            null_model = :iid,
            tail_method = :exact
        )
    else
        P = if trans_matrix === nothing
            C = ones(Float64, alphabet_size, alphabet_size) * 1e-6 # tiny Laplace guard
            for i in 1:(n - 1)
                C[syms[i], syms[i + 1]] += 1.0
            end
            C ./ sum(C; dims=2)
        else
            Float64.(trans_matrix)
        end
        if tail_method == :gaussian
            mom = _markov_pattern_moments(P, pattern, n; overlapping=overlapping)
            z = mom.std > 0 ? (obs - mom.mean) / mom.std : 0.0
            p_norm = Distributions.ccdf(Distributions.Normal(0.0, 1.0), z)
            lp_norm = AnalyticComb._norm_log_ccdf(z)
            return (
                observed = Float64(obs),
                expected = mom.mean,
                var = mom.var,
                std = mom.std,
                z_score = z,
                p_value = p_norm,
                log_p_value = lp_norm,
                p_value_analytic = p_norm,
                chernoff_bound = z > 0 ? exp(-0.5 * z * z) : 1.0,
                rate_function = z > 0 ? 0.5 * z * z : 0.0,
                null_model = :markov,
                tail_method = :gaussian
            )
        else
            sp = AnalyticComb.pattern_saddlepoint_pval(pattern, P, obs, n; overlapping=overlapping, tail=:upper)
            return (
                observed = Float64(obs),
                expected = sp.mean,
                var = sp.var,
                std = sp.std,
                z_score = sp.z_score,
                p_value = sp.p_value,
                log_p_value = sp.log_p_value,
                p_value_analytic = sp.p_gaussian,
                chernoff_bound = sp.chernoff_bound,
                rate_function = sp.rate_function,
                null_model = :markov,
                tail_method = :saddlepoint
            )
        end
    end
end
