using Random
using Statistics
using Distributions
using CairoMakie
using RecurrenceAnalysis
using AnalyticComb
using SymbolicInference

const OUT_PNG = joinpath(@__DIR__, "src", "assets", "vignette_v2_features.png")

function main()
    rng = MersenneTwister(2026)

    # -----------------------------------------------------------------------
    # 1. Saddle-Point Large-Deviation Tails vs. Gaussian Approximation
    # -----------------------------------------------------------------------
    p00, p01, p10, p11 = 0.85, 0.15, 0.45, 0.55
    lmin_sp = 3
    n_sp = 200
    mom_sp = AnalyticComb.markov_bin_runs_moments(p00, p01, p10, p11, lmin_sp, n_sp; mode="length_ge")
    xs_sp = collect(round(Int, mom_sp.mean + 0.5 * mom_sp.std):2:round(Int, mom_sp.mean + 6.5 * mom_sp.std))
    zs_sp = [(x - mom_sp.mean) / mom_sp.std for x in xs_sp]
    log10_p_sp = Float64[]
    log10_p_cb = Float64[]
    log10_p_gauss = Float64[]

    for (x, z) in zip(xs_sp, zs_sp)
        sp = AnalyticComb.markov_bin_runs_saddlepoint_pval(p00, p01, p10, p11, lmin_sp, x, n_sp; mode="length_ge")
        push!(log10_p_sp, sp.log_p_value / log(10))
        push!(log10_p_cb, -sp.rate_function / log(10))
        push!(log10_p_gauss, Distributions.logccdf(Distributions.Normal(0.0, 1.0), z) / log(10))
    end

    # Also test deep-tail underflow-free scaling at n = 100_000
    sp_huge = AnalyticComb.markov_bin_runs_saddlepoint_pval(p00, p01, p10, p11, lmin_sp, 18_000, 100_000; mode="length_ge")
    println("=== 1. Saddle-Point Large Deviations ===")
    println("n=200 mean=$(round(mom_sp.mean, digits=2)), std=$(round(mom_sp.std, digits=2))")
    println("At Z=$(round(zs_sp[end], digits=2)) (x=$(xs_sp[end])): log10(p_SP)=$(round(log10_p_sp[end], digits=2)), log10(p_Gauss)=$(round(log10_p_gauss[end], digits=2)), log10(Chernoff)=$(round(log10_p_cb[end], digits=2))")
    println("At n=100_000, x=18_000: converged=$(sp_huge.converged), log_p_value=$(round(sp_huge.log_p_value, digits=2)), rate_function=$(round(sp_huge.rate_function, digits=2))")

    # -----------------------------------------------------------------------
    # 2. Cyclostationary (:periodic_markov) vs :markov & :iid Calibration
    # -----------------------------------------------------------------------
    # Simulate a 600-month (50-year) cyclostationary AR(1) with seasonal persistence (P=12):
    # strong winter persistence (phi=0.92), weak summer persistence (phi=0.15)
    n_seas = 600
    P_seas = 12
    x_seas = zeros(Float64, n_seas)
    for t in 2:n_seas
        phase = mod1(t, P_seas)
        phi_t = 0.55 + 0.37 * cos(2π * (phase - 1) / P_seas)
        sig_t = sqrt(max(1.0 - phi_t^2, 0.05))
        x_seas[t] = phi_t * x_seas[t - 1] + sig_t * randn(rng)
    end
    rm_seas = RecurrenceMatrix(x_seas, GlobalRecurrenceRate(0.20))
    wins_seas = collect(1:24)
    res_seas_iid = rqa_moments_test(rm_seas; lmin=3, window_range=wins_seas, null_model=:iid, tail_method=:saddlepoint)
    res_seas_mkv = rqa_moments_test(rm_seas; lmin=3, window_range=wins_seas, null_model=:markov, tail_method=:saddlepoint)
    res_seas_per = rqa_moments_test(rm_seas; lmin=3, window_range=wins_seas, null_model=:periodic_markov, period=P_seas, tail_method=:saddlepoint)

    println("\n=== 2. Cyclostationary (:periodic_markov) Calibration ===")
    println("IID:      Z=$(round(res_seas_iid["Global"].z_score, digits=2)), det_obs=$(round(res_seas_iid["Global"].det_observed, digits=3)), det_exp=$(round(res_seas_iid["Global"].det_expected, digits=3))")
    println("Markov:   Z=$(round(res_seas_mkv["Global"].z_score, digits=2)), det_obs=$(round(res_seas_mkv["Global"].det_observed, digits=3)), det_exp=$(round(res_seas_mkv["Global"].det_expected, digits=3))")
    println("Periodic: Z=$(round(res_seas_per["Global"].z_score, digits=2)), det_obs=$(round(res_seas_per["Global"].det_observed, digits=3)), det_exp=$(round(res_seas_per["Global"].det_expected, digits=3))")

    # -----------------------------------------------------------------------
    # 3. Streaming Large-N RQA & Bartlett Cross-Window Covariance Calibration
    # -----------------------------------------------------------------------
    # Benchmark N = 25_000 streaming RQA on AR(1) red noise (phi = 0.90)
    n_big = 25_000
    x_big = zeros(Float64, n_big)
    for t in 2:n_big
        x_big[t] = 0.90 * x_big[t - 1] + sqrt(1.0 - 0.90^2) * randn(rng)
    end
    # Warm-up then time
    _ = streaming_rqa_moments_test(x_big[1:200]; fixed_rate=0.10, lmin=3, window_range=1:5, null_model=:markov)
    t_stream = @elapsed res_stream_none = streaming_rqa_moments_test(
        x_big; fixed_rate=0.10, lmin=3, window_range=1:20,
        null_model=:markov, cov_correction=:none, tail_method=:saddlepoint
    )
    res_stream_bart = streaming_rqa_moments_test(
        x_big; fixed_rate=0.10, lmin=3, window_range=1:20,
        null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint
    )

    # Monte Carlo calibration check: 60 realizations of AR(1) (n=800) comparing naive vs Bartlett global Z
    # against a fixed reference Markov null estimated from an independent training realization
    n_cal = 800
    x_ref = zeros(Float64, n_cal)
    for t in 2:n_cal
        x_ref[t] = 0.92 * x_ref[t - 1] + sqrt(1.0 - 0.92^2) * randn(rng)
    end
    ref_res = streaming_rqa_moments_test(x_ref, 0.35; lmin=3, window_range=2:25, null_model=:markov)
    ref_mp = ref_res["MarkovParams"]

    z_naive = Float64[]
    z_bart = Float64[]
    for _ in 1:60
        x_sim = zeros(Float64, n_cal)
        for t in 2:n_cal
            x_sim[t] = 0.92 * x_sim[t - 1] + sqrt(1.0 - 0.92^2) * randn(rng)
        end
        r_n = streaming_rqa_moments_test(x_sim, 0.35; lmin=3, window_range=2:25, null_model=:markov, markov_params=ref_mp, cov_correction=:none)
        r_b = streaming_rqa_moments_test(x_sim, 0.35; lmin=3, window_range=2:25, null_model=:markov, markov_params=ref_mp, cov_correction=:bartlett)
        push!(z_naive, r_n["Global"].z_score)
        push!(z_bart, r_b["Global"].z_score)
    end

    println("\n=== 3. Streaming RQA (N=25_000) & Bartlett Covariance Calibration ===")
    println("Streaming N=25_000 (20 lags) runtime: $(round(t_stream, digits=3)) s")
    println("Streaming N=25_000: Z_none=$(round(res_stream_none["Global"].z_score, digits=2)), Z_bartlett=$(round(res_stream_bart["Global"].z_score, digits=2)), cov_inflation=$(round(res_stream_bart["Global"].cov_inflation_factor, digits=2))")
    println("AR(1) calibration (60 trials, external Markov null): std(Z_naive)=$(round(std(z_naive), digits=2)) (|Z|>2 rate=$(round(mean(abs.(z_naive) .> 2.0), digits=2))), std(Z_bartlett)=$(round(std(z_bart), digits=2)) (|Z|>2 rate=$(round(mean(abs.(z_bart) .> 2.0), digits=2)))")

    # -----------------------------------------------------------------------
    # 4. Markov-Calibrated Recurrence Persistence Landscape
    # -----------------------------------------------------------------------
    n_tda = 240
    t_tda = collect(1:n_tda)
    x_osc = sin.(2π .* t_tda ./ 12.0) .+ 0.35 .* randn(rng, n_tda)
    x_red = zeros(Float64, n_tda)
    for t in 2:n_tda
        x_red[t] = 0.88 * x_red[t - 1] + sqrt(1.0 - 0.88^2) * randn(rng)
    end
    rrs_tda = collect(0.05:0.05:0.45)
    wins_tda = collect(1:20)
    scan_osc = recurrence_persistence_scan(x_osc; rr_range=rrs_tda, window_range=wins_tda, lmin=3, null_model=:markov, tail_method=:saddlepoint)
    scan_red = recurrence_persistence_scan(x_red; rr_range=rrs_tda, window_range=wins_tda, lmin=3, null_model=:markov, tail_method=:saddlepoint)

    println("\n=== 4. Markov-Calibrated Persistence Landscape ===")
    println("Oscillator: max global Z = $(round(maximum(scan_osc.global_z), digits=2)), max lifespan = $(round(maximum(scan_osc.lifespans), digits=2)) at window $(wins_tda[argmax(scan_osc.lifespans)])")
    println("AR(1) red:  max global Z = $(round(maximum(scan_red.global_z), digits=2)), max lifespan = $(round(maximum(scan_red.lifespans), digits=2))")

    # -----------------------------------------------------------------------
    # Assemble 2×2 Publication Figure
    # -----------------------------------------------------------------------
    fig = Figure(size=(1350, 920), fontsize=13)
    Label(fig[0, 1:2], "SymbolicInference.jl v2.0 — Saddle-Point Tails, Cyclostationary Nulls, Streaming RQA & Persistence", fontsize=17, font=:bold)

    # Panel A: Saddle-Point vs Gaussian
    axA = Axis(fig[1, 1],
        title="A. Saddle-Point vs. Gaussian Tail Accuracy (Markov Runs, n=200)",
        xlabel="Standardized Deviation Z = (x − μ) / σ",
        ylabel="log₁₀(Right-Tail Probability)")
    lines!(axA, zs_sp, log10_p_sp, color=:crimson, linewidth=2.8, label="Exact Saddle-Point (Lugannani–Rice)")
    lines!(axA, zs_sp, log10_p_cb, color=:darkorange, linestyle=:dot, linewidth=2.2, label="Cramér–Chernoff Bound exp(−I(x))")
    lines!(axA, zs_sp, log10_p_gauss, color=:steelblue, linestyle=:dash, linewidth=2.2, label="Gaussian Normal Approximation")
    axislegend(axA, position=:lb)

    # Panel B: Cyclostationary vs Homogeneous Markov & IID
    axB = Axis(fig[1, 2],
        title="B. Cyclostationary AR(1) (P=12): :periodic_markov Calibration",
        xlabel="Off-Diagonal Lag (Months)",
        ylabel="Window Z-Score")
    hlines!(axB, [0.0], color=:gray65, linewidth=1)
    hlines!(axB, [1.96, -1.96], color=:gray45, linestyle=:dash, linewidth=1.2)
    lines!(axB, wins_seas, res_seas_iid["ZScores"], color=:firebrick, linewidth=2.0, linestyle=:dot, label=":iid (Global Z=$(round(res_seas_iid["Global"].z_score, digits=1)))")
    lines!(axB, wins_seas, res_seas_mkv["ZScores"], color=:darkorange, linewidth=2.2, label=":markov (Global Z=$(round(res_seas_mkv["Global"].z_score, digits=1)))")
    lines!(axB, wins_seas, res_seas_per["ZScores"], color=:teal, linewidth=2.6, label=":periodic_markov P=12 (Z=$(round(res_seas_per["Global"].z_score, digits=1)))")
    axislegend(axB, position=:rt)

    # Panel C: Bartlett Covariance Calibration Distribution
    axC = Axis(fig[2, 1],
        title="C. Cross-Diagonal Covariance Calibration (60 AR(1) Trials)",
        xlabel="Global Z-Score (External Markov Null)",
        ylabel="Density")
    hist!(axC, z_naive, bins=14, normalization=:pdf, color=(:crimson, 0.35), strokecolor=:crimson, strokewidth=1.2,
          label="Naive :none (SD=$(round(std(z_naive), digits=2)))")
    hist!(axC, z_bart, bins=14, normalization=:pdf, color=(:teal, 0.40), strokecolor=:teal, strokewidth=1.2,
          label="Bartlett :bartlett (SD=$(round(std(z_bart), digits=2)))")
    z_grid = collect(-5.0:0.1:5.0)
    lines!(axC, z_grid, pdf.(Normal(0.0, 1.0), z_grid), color=:black, linestyle=:dash, linewidth=2.0, label="N(0, 1) Reference")
    axislegend(axC, position=:rt)

    # Panel D: Markov-Calibrated Recurrence Persistence Landscape
    axD = Axis(fig[2, 2],
        title="D. Markov-Calibrated Persistence Landscape (Noisy Oscillator, T=12)",
        xlabel="Recurrence Rate (RR)",
        ylabel="Off-Diagonal Lag (Window)")
    hm = heatmap!(axD, rrs_tda, Float64.(wins_tda), scan_osc.z_matrix, colormap=:RdBu, colorrange=(-6.0, 6.0))
    Colorbar(fig[2, 3], hm, label="Markov Z-Score")

    mkpath(dirname(OUT_PNG))
    save(OUT_PNG, fig)
    println("\nSaved figure to $OUT_PNG")
end

main()
