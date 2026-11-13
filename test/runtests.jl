using SymbolicInference
using RecurrenceAnalysis
using Random
using LinearAlgebra
using StatsBase
using Test

@testset "SymbolicInference.jl" begin
    rng = Random.MersenneTwister(42)
    t = collect(0:0.4:(2*pi*15))
    sin_ts = sin.(t)
    noise_ts = randn(rng, length(t))

    rm_sin = RecurrenceMatrix(sin_ts, 0.3; fixedrate=true)
    rm_noise = RecurrenceMatrix(noise_ts, 0.3; fixedrate=true)

    # Test rec_matrix_motifs
    motifs_sin = rec_matrix_motifs(rm_sin; window_range=collect(1:6), n_motifs=2)
    @test haskey(motifs_sin, "Window")
    @test haskey(motifs_sin, "Probs")
    @test haskey(motifs_sin, "Motifs starts and duration")
    @test length(motifs_sin["Probs"]) == 6

    # Test rqa_moments_test: Determinism (length_ge), Motif count (count_ge), Exact length (count_eq)
    det_sin = rqa_moments_test(rm_sin; lmin=3, window_range=collect(1:10), metric="determinism")
    det_noise = rqa_moments_test(rm_noise; lmin=3, window_range=collect(1:10), metric="determinism")

    # Periodic sine wave must exhibit significantly higher determinism than analytical null and white noise
    @test det_sin["Global"].z_score > 3.0
    @test det_sin["Global"].p_value < 0.005
    @test det_sin["Global"].det_observed > det_sin["Global"].det_expected
    @test det_sin["Global"].z_score > det_noise["Global"].z_score

    # Test motif_count and exact_length modes
    cnt_sin = rqa_moments_test(rm_sin; lmin=3, window_range=collect(1:6), metric="motif_count")
    @test length(cnt_sin["Observed"]) == 6
    @test isfinite(cnt_sin["Global"].z_score)

    eq_noise = rqa_moments_test(rm_noise; lmin=2, window_range=collect(1:6), metric="exact_length")
    @test length(eq_noise["Expected"]) == 6
    @test all(>(0.0), eq_noise["Std"])

    # Test poincare and double sequence modes
    poinc_sin = rqa_moments_test(rm_sin; lmin=3, window_range=collect(1:6), seqs="poincare", metric="determinism")
    @test poinc_sin["Global"].z_score > 3.0

    dbl_sin = rqa_moments_test(rm_sin; lmin=3, window_range=collect(1:6), seqs="double", metric="motif_count")
    @test isfinite(dbl_sin["Global"].expected)
end

@testset "Phase 2.1: Markov Null & Vertical Laminarity" begin
    rng = MersenneTwister(42)

    # Generate AR(1) colored noise: x_t = 0.88 x_{t-1} + eps_t (serial persistence -> i.i.d. over-rejects!)
    n_ar = 260
    x_ar = zeros(Float64, n_ar)
    for t in 2:n_ar
        x_ar[t] = 0.88 * x_ar[t - 1] + 0.45 * randn(rng)
    end
    emb_ar = hcat(x_ar[1:(n_ar - 4)], x_ar[5:n_ar])
    rm_ar = RecurrenceMatrix(StateSpaceSet(emb_ar), 0.75)

    res_iid = rqa_moments_test(rm_ar; lmin=3, window_range=collect(2:12), null_model=:iid)
    res_mkv = rqa_moments_test(rm_ar; lmin=3, window_range=collect(2:12), null_model=:markov)
    @test res_mkv["NullModel"] == "markov"
    @test res_mkv["MarkovParams"] !== nothing
    # Markov null properly accounts for transition persistence p11, so Z_markov < Z_iid on AR(1) noise
    @test abs(res_mkv["Global"].z_score) < res_iid["Global"].z_score

    # Vertical Laminarity (LAM) test on intermittent binary laminar state matrix
    n_lam = 80
    M_lam = zeros(Int, n_lam, n_lam)
    for j in 1:n_lam
        if j <= 40
            M_lam[10:22, j] .= 1  # vertical laminar trapping block
        end
    end
    lam_res = rqa_moments_test(M_lam; lmin=3, window_range=collect(1:60), direction=:vertical, metric="determinism")
    @test lam_res["Direction"] == "vertical"
    @test lam_res["Global"].det_observed > 0.9
    @test lam_res["Global"].z_score > 2.0

    # rec_matrix_motifs with :markov null
    mot_mkv = rec_matrix_motifs(rm_ar; window_range=collect(2:10), n_motifs=2, null_model=:markov)
    @test haskey(mot_mkv, "Probs")
    valid_probs = collect(Iterators.flatten(skipmissing(mot_mkv["Probs"])))
    @test !isempty(valid_probs) && all(x -> 0.0 <= x <= 1.0, valid_probs)
end

@testset "Phase 2.2: Hilbert Unit Cylinder & Symbolic Encoding" begin
    fs = 512.0
    f0 = 16.0
    t = collect(0:255) ./ fs

    d = compute_quarter_period_delay(fs, f0)
    @test d == 8  # 512 / (4 * 16) = 8

    # Test non-power-of-2 length Bluestein FFT & damping invariance
    t_odd = collect(0:236) ./ fs
    x_undamped = cos.(2π .* f0 .* t_odd)
    x_damped = exp.(-3.5 .* t_odd) .* cos.(2π .* f0 .* t_odd)

    hil_u = hilbert_unit_cylinder(x_undamped; delay_samples=d, pad=48)
    hil_d = hilbert_unit_cylinder(x_damped; delay_samples=d, pad=48)

    # Core interior (away from tiny edge transient) should have normalized phase-radius ~ 1 and matching quadrants
    interior = 20:(length(hil_u.u) - 20)
    @test mean(abs.(hil_u.u[interior] .- hil_d.u[interior])) < 0.05

    rm_u = RecurrenceMatrix(StateSpaceSet(hil_u.cylinder_4d), 0.35)
    rm_d = RecurrenceMatrix(StateSpaceSet(hil_d.cylinder_4d), 0.35)
    rr_u = RecurrenceAnalysis.recurrencerate(rm_u)
    rr_d = RecurrenceAnalysis.recurrencerate(rm_d)
    @test abs(rr_u - rr_d) < 0.025  # Damping invariance on the 4D unit cylinder

    # Quadrant encoding: counterclockwise rotation -> 1 -> 2 -> 3 -> 4 -> 1 every d samples
    q_syms = encode_quadrant_symbols(hil_u.u, hil_u.v)
    runs = extract_phase_runs(hil_u.u, hil_u.v, d)
    @test runs.prograde_rate > 0.95
    @test runs.max_run > 150

    # Ordinal pattern encoding for m = 3 (6 symbols) and m = 4 (24 symbols)
    @test encode_ordinal_symbols([1.0, 2.0, 3.0, 2.0, 1.0]; m=3, d=1) == [1, 2, 6]
    ords4 = encode_ordinal_symbols(sin.(0.3 .* (1:40)); m=4, d=1)
    @test length(ords4) == 37
    @test all(s -> 1 <= s <= 24, ords4)

    # Exact symbolic_word_test under both :iid and :markov nulls
    seq_cyc = repeat([1, 2, 3, 4], 40)
    wt_iid = symbolic_word_test(seq_cyc, [1, 2, 3, 4]; alphabet_size=4, null_model=:iid)
    @test wt_iid.observed == 40
    @test wt_iid.z_score > 10.0

    # Compare _markov_pattern_moments against brute-force enumeration over 4-symbol Markov chain of n=5
    P_test = [0.5 0.5 0.0; 0.2 0.3 0.5; 0.1 0.4 0.5]
    wt_mkv = symbolic_word_test([1, 2, 3, 1, 2, 3, 2, 3, 1, 2], [1, 2, 3];
                                alphabet_size=3, null_model=:markov, trans_matrix=P_test)
    @test isfinite(wt_mkv.expected) && wt_mkv.std > 0 && isfinite(wt_mkv.z_score)

    # Exact brute-force check on internal _markov_pattern_moments for n = 5
    pat = [1, 2, 1]
    n_bf = 5
    m_bf = 3
    pi_bf = SymbolicInference._stationary_dist_local(P_test)
    mom_exact = SymbolicInference._markov_pattern_moments(P_test, pat, n_bf; overlapping=true, init_dist=pi_bf)
    ex_bf = 0.0
    ex2_bf = 0.0
    for s1 in 1:m_bf, s2 in 1:m_bf, s3 in 1:m_bf, s4 in 1:m_bf, s5 in 1:m_bf
        pr = pi_bf[s1] * P_test[s1, s2] * P_test[s2, s3] * P_test[s3, s4] * P_test[s4, s5]
        cnt = SymbolicInference._count_pattern_occurrences([s1, s2, s3, s4, s5], pat; overlapping=true)
        ex_bf += pr * cnt
        ex2_bf += pr * cnt * cnt
    end
    @test isapprox(mom_exact.mean, ex_bf; atol=1e-10)
    @test isapprox(mom_exact.var, ex2_bf - ex_bf^2; atol=1e-10)
end

@testset "Phase 2.3: Resonance Beating, Cross Coincidence & Pole Scans" begin
    rng = MersenneTwister(123)
    fs = 512.0
    t = collect(0:399) ./ fs
    f1 = 32.0
    f2 = 44.0

    sig_single = exp.(-1.5 .* t) .* cos.(2π .* f1 .* t) .+ 0.02 .* randn(rng, length(t))
    sig_beat = exp.(-1.2 .* t) .* (cos.(2π .* f1 .* t) .+ 0.65 .* cos.(2π .* f2 .* t)) .+ 0.02 .* randn(rng, length(t))

    b_single = rqa_resonance_beating_test(sig_single, fs, f1, f2; epsilon=0.45, lmin=3)
    b_beat = rqa_resonance_beating_test(sig_beat, fs, f1, f2; epsilon=0.45, lmin=3)
    @test b_beat.beat_power > b_single.beat_power
    @test b_beat.beat_score > b_single.beat_score
    @test isfinite(b_beat.z_global)

    # Cross coincidence test: coupled aperiodic chirped oscillators vs independent colored noise
    t_c = collect(0:219) ./ fs
    phase_c = 2π .* (18.0 .* t_c .+ 45.0 .* (t_c .^ 2))
    x_c = cos.(phase_c) .+ 0.05 .* randn(rng, length(t_c))
    y_c = cos.(phase_c .+ 0.25) .+ 0.05 .* randn(rng, length(t_c))
    y_indep = cumsum(0.2 .* randn(rng, length(t_c)))

    cc_coupled = cross_coincidence_test(x_c, y_c; delay_samples=4, epsilon=0.45, lmin=3, n_slides=50, rng=rng)
    cc_indep = cross_coincidence_test(x_c, y_indep; delay_samples=4, epsilon=0.45, lmin=3, n_slides=50, rng=rng)
    @test cc_coupled.det_jrm > cc_indep.det_jrm
    @test cc_coupled.z_slide_crm > 2.0
    @test cc_coupled.z_slide_phase > 2.0
    @test cc_coupled.composite_z > cc_indep.composite_z

    # Sliding pole scan across noise -> coherent lock-in -> noise transition
    x_regime = vcat(
        0.8 .* randn(rng, 180),
        cos.(2π .* 16.0 .* (0:219) ./ 512.0) .+ 0.05 .* randn(rng, 220),
        0.8 .* randn(rng, 180)
    )
    scan = sliding_pole_scan(x_regime, 100, 30; delay_samples=8, lmin=3)
    mid_idx = findall(c -> 230 <= c <= 350, scan.centers)
    edge_idx = findall(c -> c <= 110 || c >= 480, scan.centers)
    @test mean(scan.p11[mid_idx]) > mean(scan.p11[edge_idx])
    @test mean(scan.persistence_gap[mid_idx]) < mean(scan.persistence_gap[edge_idx])
    @test mean(scan.z_scores[mid_idx]) > mean(scan.z_scores[edge_idx])
end

@testset "Phase 2.4: Symbolic Transition Networks & Recurrence Graphs" begin
    rng = MersenneTwister(99)

    # Driven irreversible prograde cycle 1 -> 2 -> 3 -> 4 -> 1
    syms_driven = Int[]
    st = 1
    for _ in 1:300
        push!(syms_driven, st)
        r = rand(rng)
        if r < 0.85
            st = mod1(st + 1, 4)
        elseif r < 0.95
            st = st
        else
            st = mod1(st - 1, 4)
        end
    end

    stn = symbolic_transition_network(syms_driven; m=4, lag=1)
    @test size(stn.P) == (4, 4)
    @test all(r -> isapprox(sum(stn.P[r, :]), 1.0; atol=1e-10), 1:4)
    @test isapprox(sum(stn.stationary), 1.0; atol=1e-10)
    @test stn.entropy_rate > 0.0 && stn.topological_entropy > 0.0
    @test length(stn.zeta_inv_coeffs) == 5

    # Irreversibility test: strongly positive net flux & high |z_flux|
    asym_driven = cycle_asymmetry_test(syms_driven, [1, 2, 3, 4])
    @test isapprox(asym_driven.expected_flux, 0.0; atol=1e-10)
    @test asym_driven.net_edge_flux > 150
    @test asym_driven.z_flux > 8.0
    @test asym_driven.p_flux < 1e-10

    # Symmetric equilibrium random walk on 4-cycle: |z_flux| small
    syms_eq = Int[]
    st_eq = 1
    for _ in 1:400
        push!(syms_eq, st_eq)
        st_eq = rand(rng) < 0.5 ? mod1(st_eq + 1, 4) : mod1(st_eq - 1, 4)
    end
    asym_eq = cycle_asymmetry_test(syms_eq, [1, 2, 3, 4])
    @test isapprox(asym_eq.expected_flux, 0.0; atol=1e-10)
    @test abs(asym_eq.z_flux) < 3.0

    # Recurrence network motifs on periodic orbit vs random noise
    t_rn = collect(0:99) .* 0.25
    pts_per = hcat(sin.(t_rn), cos.(t_rn))
    rm_per = RecurrenceMatrix(StateSpaceSet(pts_per), 0.55)
    rn_per = recurrence_network_motifs(rm_per; theiler=1)
    @test rn_per.edge_count > 0
    @test rn_per.n_triangles > rn_per.er_expected_triangles
    @test rn_per.transitivity > rn_per.er_transitivity
    @test isfinite(rn_per.topological_entropy)
    @test rn_per.random_mapping_baseline.expected_cyclic_nodes > 0
end
