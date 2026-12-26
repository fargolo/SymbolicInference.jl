"""
    symbolic_transition_network(syms::AbstractVector{<:Integer};
                                m::Int=maximum(syms), lag::Int=1)

Construct the Symbolic Transition Network (STN) of a discrete symbolic trajectory
`syms` taking values in `1:m` at transition lag `lag`.

Computes:
- `counts`: `m × m` integer transition count matrix ``\\mathbf{C}``
- `P`: `m × m` row-stochastic empirical transition probability matrix ``\\mathbf{P}``
- `stationary`: stationary distribution ``\\boldsymbol{\\pi}`` satisfying ``\\boldsymbol{\\pi}^T \\mathbf{P} = \\boldsymbol{\\pi}^T``
- `entropy_rate`: Markov entropy rate ``h = -\\sum_{i,j} \\pi_i P_{ij} \\log P_{ij}`` (nats/step)
- `closed_walks`: closed walk traces on ``\\mathbf{P}``
- `zeta_inv_coeffs`: reciprocal dynamical zeta polynomial coefficients ``\\det(\\mathbf{I} - z \\mathbf{P})``
  from `AnalyticComb.graph_closed_walks_gf`
- `topological_entropy`: ``h_{\\text{top}} = \\log \\rho(\\mathbf{A})`` of the binary transition support graph ``\\mathbf{A} = \\mathbb{I}(\\mathbf{C} > 0)``
"""
function symbolic_transition_network(syms::AbstractVector{<:Integer};
                                     m::Int=maximum(syms), lag::Int=1)
    n = length(syms)
    m >= 1 || throw(ArgumentError("Alphabet size m must be >= 1, got $m"))
    lag >= 1 || throw(ArgumentError("lag must be >= 1, got $lag"))
    n > lag || throw(ArgumentError("Sequence length $n must exceed lag=$lag"))

    C = zeros(Int, m, m)
    @inbounds for t in 1:(n - lag)
        s_from = Int(syms[t])
        s_to = Int(syms[t + lag])
        (1 <= s_from <= m && 1 <= s_to <= m) || throw(ArgumentError("Symbol out of 1:$m range"))
        C[s_from, s_to] += 1
    end

    P = zeros(Float64, m, m)
    row_sums = vec(sum(C, dims=2))
    @inbounds for i in 1:m
        if row_sums[i] > 0
            inv_rs = 1.0 / row_sums[i]
            for j in 1:m
                P[i, j] = C[i, j] * inv_rs
            end
        else
            P[i, i] = 1.0
        end
    end

    # Stationary distribution over active states (avoiding spurious isolated self-loops)
    active = [row_sums[i] > 0 || sum(@view C[:, i]) > 0 for i in 1:m]
    n_active = count(active)
    pi_vec = zeros(Float64, m)
    if n_active == m
        pi_vec = _stationary_dist_local(P)
    elseif n_active > 0
        idx_act = findall(active)
        P_act = P[idx_act, idx_act]
        for r in 1:n_active
            rs = sum(@view P_act[r, :])
            if rs > 0
                P_act[r, :] ./= rs
            else
                P_act[r, r] = 1.0
            end
        end
        pi_act = _stationary_dist_local(P_act)
        pi_vec[idx_act] .= pi_act
    else
        pi_vec .= 1.0 / m
    end

    # Markov entropy rate h = -sum_i pi_i sum_j P_ij log(P_ij)
    h_rate = 0.0
    @inbounds for i in 1:m
        pi_i = pi_vec[i]
        pi_i <= 0.0 && continue
        for j in 1:m
            pij = P[i, j]
            if pij > 0.0
                h_rate -= pi_i * pij * log(pij)
            end
        end
    end

    max_walk = max(2, min(m, 6))
    zeta_res = AnalyticComb.graph_closed_walks_gf(P, max_walk)

    A_support = Float64.(C .> 0)
    topo_res = AnalyticComb.graph_closed_walks_gf(A_support, max_walk)

    return (
        counts = C,
        P = P,
        stationary = pi_vec,
        entropy_rate = h_rate,
        closed_walks = zeta_res.closed_walks,
        zeta_inv_coeffs = zeta_res.zeta_inv_coeffs,
        spectral_radius_P = zeta_res.spectral_radius,
        adjacency = Int.(C .> 0),
        spectral_radius = topo_res.spectral_radius,
        topological_entropy = topo_res.topological_entropy
    )
end


"""
    cycle_asymmetry_test(syms::AbstractVector{<:Integer},
                         cycle::AbstractVector{<:Integer};
                         lag::Int=1, m::Int=maximum(syms),
                         tail_method::Symbol=:auto)

Test **time-reversal asymmetry** (non-equilibrium irreversibility / directed
circulation) on a Symbolic Transition Network for a cycle `cycle`
(either open `[i_1, ..., i_k]` denoting `i_1 -> ... -> i_k -> i_1`, or closed
`[i_1, ..., i_k, i_1]`).

Constructs the exact detailed-balance reversible Markov null
``\\mathbf{P}_{\\text{rev}}`` by row-normalizing the symmetrized flux matrix
``\\mathbf{W}_{\\text{sym}} = \\frac{1}{2}(\\mathbf{C} + \\mathbf{C}^T)``,
then uses `AnalyticComb.transfer_matrix_moments` and `AnalyticComb.saddlepoint_pval_from_cgf`
to compute:
1. The exact analytical null mean (`0.0`), finite-sample variance, and saddle-point / large-deviation
   two-sided ``p``-value (when `tail_method=:auto` or `:saddlepoint`, or Gaussian when `:gaussian`)
   of the net signed transition flux ``\\Delta J_c = N_{\\text{edges}}(c) - N_{\\text{edges}}(c_{\\text{rev}})``.
2. Exact analytical moments and Z-scores for full-cycle closed word occurrences
   ``c`` and ``c_{\\text{rev}}`` under ``\\mathbf{P}_{\\text{rev}}``.

Returns a named tuple `(cycle_word, reverse_word, obs_edge_fwd, obs_edge_rev, net_edge_flux, expected_flux, std_flux, z_flux, p_flux, log_p_flux, p_flux_gaussian, chernoff_bound, rate_function, obs_word_fwd, obs_word_rev, expected_word, std_word, z_word_fwd, z_word_rev, P, P_rev, tail_method)`.
"""
function cycle_asymmetry_test(syms::AbstractVector{<:Integer},
                              cycle::AbstractVector{<:Integer};
                              lag::Int=1, m::Int=maximum(syms),
                              tail_method::Symbol=:auto)
    length(cycle) >= 2 || throw(ArgumentError("Cycle must have at least 2 states"))
    tail_method in (:auto, :saddlepoint, :gaussian) ||
        throw(ArgumentError("tail_method must be :auto, :saddlepoint, or :gaussian"))
    closed_word = (length(cycle) >= 2 && cycle[1] == cycle[end]) ?
                  Int.(collect(cycle)) :
                  vcat(Int.(collect(cycle)), [Int(cycle[1])])
    rev_word = vcat([closed_word[1]], reverse(closed_word[1:(end - 1)]))

    stn = symbolic_transition_network(syms; m=m, lag=lag)
    C = stn.counts

    # Detailed-balance symmetrized Markov chain P_rev from W_sym = 0.5 * (C + C')
    W_sym = 0.5 .* (Float64.(C) .+ Float64.(C'))
    P_rev = zeros(Float64, m, m)
    d_sym = vec(sum(W_sym, dims=2))
    @inbounds for i in 1:m
        if d_sym[i] > 0.0
            P_rev[i, :] .= W_sym[i, :] ./ d_sym[i]
        else
            P_rev[i, i] = 1.0
        end
    end
    tot_sym = sum(d_sym)
    pi_rev = tot_sym > 0.0 ? (d_sym ./ tot_sym) : fill(1.0 / m, m)

    # Signed edge flux matrix M_flux (+1 on cycle edges, -1 on reversed edges)
    edges = [(closed_word[r], closed_word[r + 1]) for r in 1:(length(closed_word) - 1)]
    M_flux = zeros(Float64, m, m)
    obs_edge_fwd = 0
    obs_edge_rev = 0
    for (a, b) in edges
        (1 <= a <= m && 1 <= b <= m) || throw(ArgumentError("Cycle vertex outside 1:$m"))
        M_flux[a, b] += 1.0
        M_flux[b, a] -= 1.0
        obs_edge_fwd += C[a, b]
        obs_edge_rev += C[b, a]
    end
    net_edge_flux = obs_edge_fwd - obs_edge_rev

    # Compute exact finite-n flux moments across the `lag` interleaved subchains
    subchains = [Int.(collect(syms[o:lag:end])) for o in 1:lag if length(syms) - o + 1 >= 2]
    exp_flux = 0.0
    var_flux = 0.0
    for sc in subchains
        n_tr = length(sc) - 1
        mom = AnalyticComb.transfer_matrix_moments(P_rev, M_flux, n_tr; init_dist=pi_rev)
        exp_flux += mom.mean
        var_flux += mom.var
    end
    std_flux = sqrt(max(var_flux, 0.0))
    z_flux = std_flux > 1e-12 ? (net_edge_flux - exp_flux) / std_flux : 0.0
    p_flux_gauss = 2.0 * ccdf(Normal(0.0, 1.0), abs(z_flux))
    log_p_gauss = min(0.0, log(2.0) + AnalyticComb._norm_log_ccdf(abs(z_flux)))

    use_sp = (tail_method == :auto || tail_method == :saddlepoint) && std_flux > 1e-12 && !isempty(subchains)
    p_flux = p_flux_gauss
    log_p_flux = log_p_gauss
    chernoff_bound = exp(-0.5 * z_flux * z_flux)
    rate_function = 0.5 * z_flux * z_flux
    eff_tail = :gaussian

    if use_sp
        f_ones = ones(Float64, m)
        len_counts = Dict{Int, Int}()
        for sc in subchains
            nt = length(sc) - 1
            len_counts[nt] = get(len_counts, nt, 0) + 1
        end
        unique_lens = collect(len_counts)
        log_zns = Vector{Float64}(undef, length(unique_lens))
        for (idx, (nt, _)) in enumerate(unique_lens)
            v0, ls0 = AnalyticComb._eval_homogeneous_log_M(P_rev, M_flux, pi_rev, f_ones, nt, 0.0, 2)
            c0z = Float64(AnalyticComb.TaylorSeries.getcoeff(v0, 0))
            log_zns[idx] = (isfinite(ls0) && c0z > 0.0) ? (ls0 + log(c0z)) : -Inf
        end

        cgf_flux = function (th::Float64)
            ord = th == 0.0 ? 3 : 2
            K0 = 0.0; K1 = 0.0; K2 = 0.0; K3 = 0.0
            for (idx, (nt, mult)) in enumerate(unique_lens)
                vt, lst = AnalyticComb._eval_homogeneous_log_M(P_rev, M_flux, pi_rev, f_ones, nt, th, ord)
                c = AnalyticComb._extract_cgf_from_taylor(vt, lst, log_zns[idx])
                mf = Float64(mult)
                K0 += mf * c.K; K1 += mf * c.K1; K2 += mf * c.K2; K3 += mf * c.K3
            end
            return (K = K0, K1 = K1, K2 = K2, K3 = K3)
        end
        sp = AnalyticComb.saddlepoint_pval_from_cgf(cgf_flux, net_edge_flux; tail=:twosided, discrete=true)
        p_flux = sp.p_value
        log_p_flux = sp.log_p_value
        chernoff_bound = sp.chernoff_bound
        rate_function = sp.rate_function
        eff_tail = :saddlepoint
    end

    # Full closed-word occurrence counts and exact reversible Markov moments
    obs_word_fwd = 0
    obs_word_rev = 0
    exp_word = 0.0
    var_word = 0.0
    k_word = length(closed_word)
    for sc in subchains
        length(sc) < k_word && continue
        obs_word_fwd += _count_pattern_occurrences(sc, closed_word; overlapping=true)
        obs_word_rev += _count_pattern_occurrences(sc, rev_word; overlapping=true)
        mom_w = _markov_pattern_moments(P_rev, closed_word, length(sc); overlapping=true, init_dist=pi_rev)
        exp_word += mom_w.mean
        var_word += mom_w.var
    end
    std_word = sqrt(max(var_word, 0.0))
    z_word_fwd = std_word > 1e-12 ? (obs_word_fwd - exp_word) / std_word : 0.0
    z_word_rev = std_word > 1e-12 ? (obs_word_rev - exp_word) / std_word : 0.0

    return (
        cycle_word = closed_word,
        reverse_word = rev_word,
        obs_edge_fwd = obs_edge_fwd,
        obs_edge_rev = obs_edge_rev,
        net_edge_flux = net_edge_flux,
        expected_flux = exp_flux,
        std_flux = std_flux,
        z_flux = z_flux,
        p_flux = p_flux,
        log_p_flux = log_p_flux,
        p_flux_gaussian = p_flux_gauss,
        chernoff_bound = chernoff_bound,
        rate_function = rate_function,
        obs_word_fwd = obs_word_fwd,
        obs_word_rev = obs_word_rev,
        expected_word = exp_word,
        std_word = std_word,
        z_word_fwd = z_word_fwd,
        z_word_rev = z_word_rev,
        P = stn.P,
        P_rev = P_rev,
        tail_method = eff_tail
    )
end


"""
    recurrence_network_motifs(rec_matrix::Union{RecurrenceMatrix,JointRecurrenceMatrix,AbstractMatrix};
                              theiler::Int=1)

Treat a recurrence matrix `rec_matrix` (with main-diagonal Theiler band `|i - j| < theiler`
zeroed out) as an undirected simple adjacency matrix ``\\mathbf{A}``, computing:

- Degree distribution statistics (`degrees`, `mean_degree`, `std_degree`, `edge_count`, `edge_density`)
- Exact closed-walk invariants (`closed_2`, `closed_3 = Tr(A^3)`, `closed_4 = Tr(A^4)`)
- Motif statistics: `n_triangles = Tr(A^3)/6`, `connected_triples`, global `transitivity`,
  and `mean_clustering`
- Spectral radius ``\\rho(\\mathbf{A})`` and topological entropy ``h_{\\text{top}} = \\log \\rho(\\mathbf{A})``
- Null graph baselines: Erdős–Rényi ``G(N, p)`` triangle/transitivity expectations (respecting
  the Theiler band) and exact `AnalyticComb.random_mapping_moments(N)` attractor statistics.
"""
function recurrence_network_motifs(rec_matrix::Union{RecurrenceMatrix,JointRecurrenceMatrix,AbstractMatrix};
                                   theiler::Int=1)
    M = Matrix{Int}(rec_matrix)
    N, N2 = size(M)
    N == N2 || throw(ArgumentError("Recurrence matrix must be square, got $(size(M))"))
    theiler >= 0 || throw(ArgumentError("theiler window must be >= 0, got $theiler"))

    A = zeros(Int, N, N)
    n_valid_pairs = 0
    @inbounds for j in 1:N, i in 1:(j - 1)
        if j - i >= theiler
            n_valid_pairs += 1
            if M[i, j] != 0 || M[j, i] != 0
                A[i, j] = 1
                A[j, i] = 1
            end
        end
    end

    degrees = vec(sum(A, dims=2))
    deg_f = Float64.(degrees)
    mean_deg = mean(deg_f)
    std_deg = std(deg_f)
    edge_count = div(sum(degrees), 2)
    edge_density = n_valid_pairs > 0 ? edge_count / n_valid_pairs : 0.0

    Af = Float64.(A)
    A2 = Af * Af
    closed_2 = Float64(sum(degrees))
    closed_3 = dot(Af, A2)
    closed_4 = sum(abs2, A2)

    n_triangles = closed_3 / 6.0
    connected_triples = sum(d -> d * (d - 1) / 2.0, deg_f)
    transitivity = connected_triples > 0.0 ? (3.0 * n_triangles) / connected_triples : 0.0

    local_clustering = Vector{Float64}(undef, N)
    @inbounds for i in 1:N
        ki = degrees[i]
        if ki < 2
            local_clustering[i] = 0.0
        else
            two_tri_i = 0.0
            for j in 1:N
                if A[i, j] != 0
                    two_tri_i += A2[i, j]
                end
            end
            local_clustering[i] = two_tri_i / (ki * (ki - 1))
        end
    end
    mean_clustering = mean(local_clustering)

    rho = N >= 1 ? maximum(abs.(eigvals(Symmetric(Af)))) : 0.0
    h_top = rho > 0.0 ? log(rho) : -Inf

    # Erdős–Rényi G(N, p) expected triangles on valid off-Theiler index triples
    n_eff = max(N - 2 * max(theiler - 1, 0), 0)
    n_valid_triples = n_eff >= 3 ? (Float64(n_eff) * (n_eff - 1) * (n_eff - 2)) / 6.0 : 0.0
    er_expected_triangles = n_valid_triples * (edge_density^3)
    er_transitivity = edge_density
    # Standard Poisson/binomial approximation for triangle count excess
    er_tri_std = sqrt(max(er_expected_triangles * (1.0 - edge_density^3), 1e-12))
    triangle_excess_z = n_valid_triples > 0 ? (n_triangles - er_expected_triangles) / er_tri_std : 0.0

    rm_baseline = AnalyticComb.random_mapping_moments(max(N, 1))

    return (
        adjacency = A,
        degrees = degrees,
        mean_degree = mean_deg,
        std_degree = std_deg,
        edge_count = edge_count,
        edge_density = edge_density,
        closed_walks = [closed_2, closed_3, closed_4],
        closed_2 = closed_2,
        closed_3 = closed_3,
        closed_4 = closed_4,
        n_triangles = n_triangles,
        connected_triples = connected_triples,
        transitivity = transitivity,
        local_clustering = local_clustering,
        mean_clustering = mean_clustering,
        spectral_radius = rho,
        topological_entropy = h_top,
        er_expected_triangles = er_expected_triangles,
        er_transitivity = er_transitivity,
        triangle_excess_z = triangle_excess_z,
        random_mapping_baseline = rm_baseline
    )
end
