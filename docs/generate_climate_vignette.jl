using Statistics
using LinearAlgebra
using CairoMakie
using RecurrenceAnalysis
using AnalyticComb
using SymbolicInference

const DATA_DIR = joinpath(@__DIR__, "src", "assets", "data")
const ASSETS_DIR = joinpath(@__DIR__, "src", "assets")

# ---------------------------------------------------------------------------
# Parsers for NOAA NGRIP (GICC05 20-yr) & NOAA CPC ERSSTv5 Niño Indices
# ---------------------------------------------------------------------------
function load_ngrip(path::AbstractString)
    ages_b2k = Float64[]
    ngrip_d18o = Float64[]
    grip_d18o = Float64[]
    in_data = false
    for line in eachline(path)
        s = strip(line)
        if startswith(s, "DATA:")
            in_data = true
            continue
        end
        !in_data && continue
        isempty(s) && continue
        parts = split(s)
        length(parts) >= 5 || continue
        age = tryparse(Float64, parts[1])
        age === nothing && continue
        v_ng = tryparse(Float64, parts[3])
        v_gr = tryparse(Float64, parts[5])
        (v_ng === nothing || isnan(v_ng)) && continue
        push!(ages_b2k, age)
        push!(ngrip_d18o, v_ng)
        push!(grip_d18o, (v_gr === nothing) ? NaN : v_gr)
    end
    # Reverse to chronological order (oldest -> youngest: 41.76 ka b2k -> 0.02 ka b2k)
    reverse!(ages_b2k)
    reverse!(ngrip_d18o)
    reverse!(grip_d18o)
    return (ages_ka = ages_b2k ./ 1000.0, ngrip = ngrip_d18o, grip = grip_d18o)
end

function load_nino(path::AbstractString)
    years = Float64[]
    months = Int[]
    nino12_anom = Float64[]
    nino3_anom = Float64[]
    nino4_anom = Float64[]
    nino34_anom = Float64[]
    for (idx, line) in enumerate(eachline(path))
        idx == 1 && continue
        parts = split(strip(line))
        length(parts) >= 10 || continue
        yr = tryparse(Int, parts[1])
        mo = tryparse(Int, parts[2])
        yr === nothing && continue
        push!(years, yr + (mo - 0.5) / 12.0)
        push!(months, mo)
        push!(nino12_anom, parse(Float64, parts[4]))
        push!(nino3_anom, parse(Float64, parts[6]))
        push!(nino4_anom, parse(Float64, parts[8]))
        push!(nino34_anom, parse(Float64, parts[10]))
    end
    return (
        t = years, months = months,
        nino12 = nino12_anom, nino3 = nino3_anom,
        nino4 = nino4_anom, nino34 = nino34_anom
    )
end

# Helper: discretize a continuous series into K empirical quantile regimes (1..K)
function quantile_regimes(x::AbstractVector{<:Real}, K::Int)
    edges = [quantile(x, q) for q in range(0.0, 1.0; length=K + 1)]
    syms = Vector{Int}(undef, length(x))
    for i in eachindex(x)
        v = x[i]
        k = 1
        while k < K && v > edges[k + 1]
            k += 1
        end
        syms[i] = k
    end
    return syms
end

function run_paleoclimate_ngrip()
    ng = load_ngrip(joinpath(DATA_DIR, "ngrip_gicc05_20yr.txt"))
    n = length(ng.ngrip)
    println("============================================================")
    println("PART 1: NGRIP GREENLAND ICE CORE d18O (GICC05, 20-yr bins)")
    println("============================================================")
    println("Loaded N = $n samples spanning $(round(ng.ages_ka[1], digits=2)) ka to $(round(ng.ages_ka[end], digits=2)) ka b2k")

    # Split Glacial (MIS 3 + LGM + Termination: >= 11.7 ka b2k) vs Holocene (< 11.7 ka b2k)
    idx_glac = findall(>=(11.7), ng.ages_ka)
    idx_holo = findall(<(11.7), ng.ages_ka)
    x_glac = ng.ngrip[idx_glac]
    x_holo = ng.ngrip[idx_holo]
    println("Glacial (41.76-11.7 ka): N=$(length(x_glac)), mean=$(round(mean(x_glac), digits=2))‰, sd=$(round(std(x_glac), digits=2))‰")
    println("Holocene (11.7-0.02 ka): N=$(length(x_holo)), mean=$(round(mean(x_holo), digits=2))‰, sd=$(round(std(x_holo), digits=2))‰")

    # 1A. Glacial vs Holocene Diagonal DET & Vertical LAM (IID vs Markov + Saddle-Point + Bartlett)
    rm_glac = RecurrenceMatrix(x_glac, GlobalRecurrenceRate(0.15))
    rm_holo = RecurrenceMatrix(x_holo, GlobalRecurrenceRate(0.15))

    glac_det_iid = rqa_moments_test(rm_glac; lmin=3, window_range=5:100, null_model=:iid, tail_method=:saddlepoint)
    glac_det_mkv = rqa_moments_test(rm_glac; lmin=3, window_range=5:100, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)
    glac_lam_mkv = rqa_moments_test(rm_glac; lmin=3, window_range=1:length(x_glac), direction=:vertical, theiler=5, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)

    holo_det_iid = rqa_moments_test(rm_holo; lmin=3, window_range=5:100, null_model=:iid, tail_method=:saddlepoint)
    holo_det_mkv = rqa_moments_test(rm_holo; lmin=3, window_range=5:100, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)
    holo_lam_mkv = rqa_moments_test(rm_holo; lmin=3, window_range=1:length(x_holo), direction=:vertical, theiler=5, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)

    println("\n--- 1A. Diagonal DET (lags 100-2000 yr) & Vertical LAM (trapping) ---")
    println("Glacial DET | IID: Z=$(round(glac_det_iid["Global"].z_score, digits=2)) (det_obs=$(round(glac_det_iid["Global"].det_observed, digits=3)) vs exp=$(round(glac_det_iid["Global"].det_expected, digits=3)))")
    println("Glacial DET | MKV+Bartlett: Z=$(round(glac_det_mkv["Global"].z_score, digits=2)) (det_exp=$(round(glac_det_mkv["Global"].det_expected, digits=3)), p11=$(round(glac_det_mkv["MarkovParams"].p11, digits=3)), cov_infl=$(round(glac_det_mkv["Global"].cov_inflation_factor, digits=2)))")
    println("Glacial LAM | MKV+Bartlett: Z=$(round(glac_lam_mkv["Global"].z_score, digits=2)) (lam_obs=$(round(glac_lam_mkv["Global"].det_observed, digits=3)) vs exp=$(round(glac_lam_mkv["Global"].det_expected, digits=3)), p11=$(round(glac_lam_mkv["MarkovParams"].p11, digits=3)))")
    println("Holocene DET | IID: Z=$(round(holo_det_iid["Global"].z_score, digits=2)) (det_obs=$(round(holo_det_iid["Global"].det_observed, digits=3)) vs exp=$(round(holo_det_iid["Global"].det_expected, digits=3)))")
    println("Holocene DET | MKV+Bartlett: Z=$(round(holo_det_mkv["Global"].z_score, digits=2)) (det_exp=$(round(holo_det_mkv["Global"].det_expected, digits=3)), p11=$(round(holo_det_mkv["MarkovParams"].p11, digits=3)), cov_infl=$(round(holo_det_mkv["Global"].cov_inflation_factor, digits=2)))")
    println("Holocene LAM | MKV+Bartlett: Z=$(round(holo_lam_mkv["Global"].z_score, digits=2)) (lam_obs=$(round(holo_lam_mkv["Global"].det_observed, digits=3)) vs exp=$(round(holo_lam_mkv["Global"].det_expected, digits=3)), p11=$(round(holo_lam_mkv["MarkovParams"].p11, digits=3)))")

    # Identify top Markov-calibrated diagonal lag peaks in Glacial (lags 5..100 => 100..2000 yr)
    glac_wins = collect(5:100)
    glac_zs = glac_det_mkv["ZScores"]
    top_idx = sortperm(glac_zs; rev=true)[1:5]
    println("Top Glacial Markov-calibrated lag peaks:")
    for ti in top_idx
        lag = glac_wins[ti]
        println("  lag=$lag ($(lag*20) yr): Z=$(round(glac_zs[ti], digits=2)), p_SP=$(round(glac_det_mkv["PValues"][ti], sigdigits=3))")
    end

    # 1B. Time-Reversal Irreversibility of Dansgaard-Oeschger Sawtooth Cycles
    # Test on 4-state quantile regimes (1=Stadial cold, 2=Cool, 3=Mild, 4=Interstadial warm)
    # and on Bandt-Pompe ordinal patterns (order=3, lag=2 => 40-yr steps to capture D-O ramp vs jump)
    q_glac = quantile_regimes(x_glac, 4)
    q_holo = quantile_regimes(x_holo, 4)
    # Forward jump: Stadial(1) -> Mild/Warm(3,4) vs Backward: Warm(4) -> Cold(1,2)
    # Use 3-regime cycle (1=Stadial, 2=Transitional, 3=Interstadial):
    # Sawtooth D-O: rapid 1->3 warming, slow 3->2->1 cooling => net clockwise cycle (1->3->2->1) vs (1->2->3->1)!
    q3_glac = quantile_regimes(x_glac, 3)
    q3_holo = quantile_regimes(x_holo, 3)
    # Directed 3-cycle: forward = 1->3->2->1 (abrupt jump 1->3, gradual cooling 3->2->1)
    #                   reverse = 1->2->3->1 (gradual warming 1->2->3, abrupt drop 3->1)
    asym_glac_q3 = cycle_asymmetry_test(q3_glac, [1, 3, 2]; m=3, tail_method=:saddlepoint)
    asym_holo_q3 = cycle_asymmetry_test(q3_holo, [1, 3, 2]; m=3, tail_method=:saddlepoint)

    stn_q3_glac = symbolic_transition_network(q3_glac; m=3)
    stn_q3_holo = symbolic_transition_network(q3_holo; m=3)

    # Also test 100-yr scale (lag=5) to filter 20-yr snow-accumulation noise and isolate D-O sawtooth jumps
    asym_glac_q3_100 = cycle_asymmetry_test(q3_glac, [1, 3, 2]; lag=5, m=3, tail_method=:saddlepoint)
    asym_holo_q3_100 = cycle_asymmetry_test(q3_holo, [1, 3, 2]; lag=5, m=3, tail_method=:saddlepoint)
    stn_q3_glac_100 = symbolic_transition_network(q3_glac; m=3, lag=5)

    println("\n--- 1B. Time-Reversal Irreversibility (D-O Sawtooth 3-State Cycle: 1->3->2->1) ---")
    println("Glacial 3-state (lag=1, 20 yr): net_edge_flux=$(round(asym_glac_q3.net_edge_flux, digits=1)), Z=$(round(asym_glac_q3.z_flux, digits=2)), p_SP=$(round(asym_glac_q3.p_flux, sigdigits=3)), entropy_rate=$(round(stn_q3_glac.entropy_rate, digits=3))")
    println("Glacial 3-state (lag=5, 100 yr): C(1->3)=$(stn_q3_glac_100.counts[1,3]) vs C(3->1)=$(stn_q3_glac_100.counts[3,1]), C(3->2)=$(stn_q3_glac_100.counts[3,2]) vs C(2->3)=$(stn_q3_glac_100.counts[2,3]), C(2->1)=$(stn_q3_glac_100.counts[2,1]) vs C(1->2)=$(stn_q3_glac_100.counts[1,2])")
    println("  Glacial (100 yr) net_edge_flux=$(round(asym_glac_q3_100.net_edge_flux, digits=1)), Z=$(round(asym_glac_q3_100.z_flux, digits=2)), p_SP=$(round(asym_glac_q3_100.p_flux, sigdigits=3)), log_p=$(round(asym_glac_q3_100.log_p_flux, digits=2))")
    println("  Holocene (100 yr) net_edge_flux=$(round(asym_holo_q3_100.net_edge_flux, digits=1)), Z=$(round(asym_holo_q3_100.z_flux, digits=2)), p_SP=$(round(asym_holo_q3_100.p_flux, sigdigits=3))")

    # 1C. Sliding Pole Scan across the full 41.76 kyr record (critical slowing down / regime stability)
    # Use method=:recurrence directly on standardized NGRIP d18O with 100-step (2,000-yr) window, step 10 (200-yr)
    ng_std = (ng.ngrip .- mean(ng.ngrip)) ./ std(ng.ngrip)
    pscan = sliding_pole_scan(ng_std, 100, 10; delay_samples=1, lmin=3, method=:recurrence, epsilon=0.35)
    scan_ages_ka = [ng.ages_ka[round(Int, c)] for c in pscan.centers]

    println("\n--- 1C. Sliding Pole Scan (2,000-yr window, laminar stability) ---")
    min_gap_idx = argmin(pscan.persistence_gap)
    max_gap_idx = argmax(pscan.persistence_gap)
    println("Minimum persistence gap (strongest lock-in): gap=$(round(pscan.persistence_gap[min_gap_idx], digits=3)), p11=$(round(pscan.p11[min_gap_idx], digits=3)) at $(round(scan_ages_ka[min_gap_idx], digits=2)) ka b2k")
    println("Maximum persistence gap (highest volatility): gap=$(round(pscan.persistence_gap[max_gap_idx], digits=3)), p11=$(round(pscan.p11[max_gap_idx], digits=3)) at $(round(scan_ages_ka[max_gap_idx], digits=2)) ka b2k")

    # 1D. Markov-Calibrated Recurrence Persistence Landscape on Glacial NGRIP (lags 10..100 => 200..2000 yr)
    rrs_ng = collect(0.05:0.05:0.40)
    wins_ng = collect(10:5:100) # 200 to 2000 yr in 100-yr steps
    scan_ng = recurrence_persistence_scan(
        x_glac; rr_range=rrs_ng, window_range=wins_ng, lmin=3,
        null_model=:markov, tail_method=:saddlepoint
    )
    top_life_idx = sortperm(scan_ng.lifespans; rev=true)[1:5]
    println("\n--- 1D. Glacial NGRIP Markov Persistence Landscape (200-2000 yr) ---")
    for li in top_life_idx
        w = wins_ng[li]
        println("  Lag $(w*20) yr (w=$w): lifespan=$(round(scan_ng.lifespans[li], digits=2)), max_Z=$(round(scan_ng.max_z_by_window[li], digits=2)), min_p=$(round(scan_ng.min_p_by_window[li], sigdigits=3))")
    end

    # 1E. Cross-coincidence between NGRIP and GRIP (0-32.4 ka overlap)
    valid_both = findall(i -> !isnan(ng.grip[i]), 1:n)
    ng_v = ng.ngrip[valid_both]
    gr_v = ng.grip[valid_both]
    cc_ice = cross_coincidence_test(ng_v, gr_v; delay_samples=2, epsilon=0.5, lmin=3, n_slides=150, use_hilbert=false, null_model=:markov)
    println("\n--- 1E. NGRIP vs GRIP Synchronized Cross-Coincidence (0-32.4 ka) ---")
    println("det_jrm=$(round(cc_ice.det_jrm, digits=3)) (z_slide_jrm=$(round(cc_ice.z_slide_jrm, digits=2)), p=$(round(cc_ice.p_slide_jrm, sigdigits=3))), sync_crm=$(round(cc_ice.sync_crm, digits=3)) (z_slide_crm=$(round(cc_ice.z_slide_crm, digits=2))), composite_z=$(round(cc_ice.composite_z, digits=2))")

    # -----------------------------------------------------------------------
    # Figure 1: Paleoclimate NGRIP (2×2 Publication Panel)
    # -----------------------------------------------------------------------
    fig1 = Figure(size=(1400, 960), fontsize=13)
    Label(fig1[0, 1:2], "Paleoclimate Inference on Greenland NGRIP δ¹⁸O (GICC05, 41.76–0.02 ka b2k)", fontsize=17, font=:bold)

    # Panel A: NGRIP d18O + Sliding Pole Persistence Gap
    axA = Axis(fig1[1, 1],
        title="A. NGRIP δ¹⁸O Record & Sliding Stability Pole Gap (2 kyr Window)",
        xlabel="Age (ka b2k, past → present)",
        ylabel="δ¹⁸O (‰)",
        xreversed=true,
        limits=(nothing, nothing, -47.5, -31.8))
    vspan!(axA, 11.7, 41.76, color=(:steelblue, 0.08))
    vspan!(axA, 0.0, 11.7, color=(:goldenrod, 0.10))
    lines!(axA, ng.ages_ka, ng.ngrip, color=:navy, linewidth=1.1, label="NGRIP δ¹⁸O (20-yr)")
    vlines!(axA, [11.7], color=:firebrick, linestyle=:dash, linewidth=1.6, label="Holocene Onset (11.7 ka)")
    text!(axA, 33.5, -33.1, text="Glacial (MIS 3 / LGM / D–O)", fontsize=11, color=:steelblue4, font=:bold)
    text!(axA, 8.8, -33.1, text="Holocene", fontsize=11, color=:darkgoldenrod, font=:bold)

    axA2 = Axis(fig1[1, 1],
        yaxisposition=:right,
        ylabel="Persistence Gap (1/p₁₁ − 1)",
        ylabelcolor=:crimson,
        yticklabelcolor=:crimson,
        xreversed=true)
    hidespines!(axA2)
    hidexdecorations!(axA2)
    lines!(axA2, scan_ages_ka, pscan.persistence_gap, color=(:crimson, 0.85), linewidth=2.0, label="Pole Gap (1/p₁₁ − 1)")
    axislegend(axA, position=:lb, framealpha=0.85)

    # Panel B: Glacial vs Holocene RQA Z-scores (IID vs Markov+Bartlett)
    axB = Axis(fig1[1, 2],
        title="B. Glacial vs. Holocene RQA: :iid Failure vs. :markov Calibration",
        xlabel="Lag (Years, 20-yr bins)",
        ylabel="Diagonal DET Z-Score")
    hlines!(axB, [0.0], color=:gray65, linewidth=1)
    hlines!(axB, [1.96, -1.96], color=:gray45, linestyle=:dash, linewidth=1.2)
    yrs_lag = glac_wins .* 20
    lines!(axB, yrs_lag, glac_det_iid["ZScores"], color=(:firebrick, 0.65), linestyle=:dot, linewidth=1.8,
           label="Glacial :iid (Global Z=$(round(glac_det_iid["Global"].z_score, digits=1)))")
    lines!(axB, yrs_lag, glac_det_mkv["ZScores"], color=:navy, linewidth=2.2,
           label="Glacial :markov+Bartlett (Z=$(round(glac_det_mkv["Global"].z_score, digits=2)))")
    lines!(axB, yrs_lag, holo_det_mkv["ZScores"], color=:darkgoldenrod, linewidth=2.0,
           label="Holocene :markov+Bartlett (Z=$(round(holo_det_mkv["Global"].z_score, digits=2)))")
    axislegend(axB, position=:rt, framealpha=0.88)

    # Panel C: Time-Reversal Irreversibility (Sawtooth D-O Transition Asymmetry at 100-yr scale)
    axC = Axis(fig1[2, 1],
        title="C. Dansgaard–Oeschger Sawtooth Irreversibility (100-yr Scale STN)",
        xlabel="Directed Transition Pair (Forward Sawtooth vs. Reverse)",
        ylabel="Transition Count (Glacial NGRIP, lag=100 yr)",
        xticks=(1:3, ["Abrupt Jump\n(1→3 vs 3→1)", "Upper Cooling\n(3→2 vs 2→3)", "Lower Cooling\n(2→1 vs 1→2)"]),
        limits=(0.4, 3.6, 0, 185))
    fwd_counts = [stn_q3_glac_100.counts[1,3], stn_q3_glac_100.counts[3,2], stn_q3_glac_100.counts[2,1]]
    rev_counts = [stn_q3_glac_100.counts[3,1], stn_q3_glac_100.counts[2,3], stn_q3_glac_100.counts[1,2]]
    barplot!(axC, (1:3) .- 0.18, fwd_counts, width=0.34, color=:crimson, label="Sawtooth Forward (1→3→2→1)")
    barplot!(axC, (1:3) .+ 0.18, rev_counts, width=0.34, color=:steelblue, label="Time-Reversed (1→2→3→1)")
    text!(axC, 0.52, 84,
          text="Glacial Net Flux = +$(round(Int, asym_glac_q3_100.net_edge_flux))\nZ = $(round(asym_glac_q3_100.z_flux, digits=2)), p_SP = $(round(asym_glac_q3_100.p_flux, sigdigits=3))\nHolocene Z = $(round(asym_holo_q3_100.z_flux, digits=2)) (cooling drift)",
          fontsize=10.8, font=:bold, color=:gray15)
    axislegend(axC, position=:lt, framealpha=0.88)

    # Panel D: Markov-Calibrated Recurrence Persistence Landscape (Glacial NGRIP)
    axD = Axis(fig1[2, 2],
        title="D. Glacial NGRIP Markov Persistence Landscape (200–2000 yr)",
        xlabel="Recurrence Rate (RR)",
        ylabel="Lag (Years)")
    hm1 = heatmap!(axD, rrs_ng, Float64.(wins_ng .* 20), scan_ng.z_matrix, colormap=:RdBu, colorrange=(-5.0, 5.0))
    Colorbar(fig1[2, 3], hm1, label="Markov Z-Score")

    out1 = joinpath(ASSETS_DIR, "vignette_paleoclimate_ngrip.png")
    save(out1, fig1)
    println("Saved Figure 1 to $out1")
end

function run_modern_climate_enso()
    en = load_nino(joinpath(DATA_DIR, "noaa_ersst5_nino34.txt"))
    n = length(en.nino34)
    println("\n============================================================")
    println("PART 2: NOAA ERSSTv5 NIÑO 3.4 MONTHLY SST ANOMALY (1950–2026)")
    println("============================================================")
    println("Loaded N = $n months ($(round(en.t[1], digits=1)) to $(round(en.t[end], digits=1))), mean=$(round(mean(en.nino34), digits=3))°C, sd=$(round(std(en.nino34), digits=3))°C")

    # 2A. Seasonal Persistence (Spring Predictability Barrier) via Periodic-Markov (P=12)
    # Binary active ENSO state: |Niño 3.4 anomaly| >= 0.5°C (official NOAA ONI threshold)
    bin_enso = Int.(abs.(en.nino34) .>= 0.5)
    pm_enso = AnalyticComb.estimate_periodic_markov_params([bin_enso], 12; laplace=0.5)
    p11_by_month = pm_enso.p11
    p01_by_month = pm_enso.p01
    println("\n--- 2A. Monthly Active-ENSO (|N3.4| >= 0.5°C) Persistence p11(month) ---")
    mnames = ["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"]
    for m in 1:12
        println("  $(mnames[m]): p11=$(round(p11_by_month[m], digits=3)), p01=$(round(p01_by_month[m], digits=3))")
    end
    min_m = argmin(p11_by_month)
    max_m = argmax(p11_by_month)
    println("Lowest persistence (Spring Barrier): $(mnames[min_m]) (p11=$(round(p11_by_month[min_m], digits=3)))")
    println("Highest persistence (Winter Lock-In): $(mnames[max_m]) (p11=$(round(p11_by_month[max_m], digits=3)))")

    # 2B. RQA across lags 1..60 months (1–5 years): :iid vs :markov vs :periodic_markov (P=12)
    rm_enso = RecurrenceMatrix(en.nino34, GlobalRecurrenceRate(0.20))
    wins_en = collect(6:60) # 6 months to 5 years
    en_iid = rqa_moments_test(rm_enso; lmin=4, window_range=wins_en, null_model=:iid, tail_method=:saddlepoint)
    en_mkv = rqa_moments_test(rm_enso; lmin=4, window_range=wins_en, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)
    en_per = rqa_moments_test(rm_enso; lmin=4, window_range=wins_en, null_model=:periodic_markov, period=12, cov_correction=:bartlett, tail_method=:saddlepoint)

    println("\n--- 2B. ENSO Recurrence Structure (lags 6–60 months, lmin=4) ---")
    println("IID:             Global Z=$(round(en_iid["Global"].z_score, digits=2)), det_obs=$(round(en_iid["Global"].det_observed, digits=3)), det_exp=$(round(en_iid["Global"].det_expected, digits=3))")
    println("Markov+Bartlett: Global Z=$(round(en_mkv["Global"].z_score, digits=2)), det_exp=$(round(en_mkv["Global"].det_expected, digits=3)), cov_infl=$(round(en_mkv["Global"].cov_inflation_factor, digits=2))")
    println("Periodic(P=12):  Global Z=$(round(en_per["Global"].z_score, digits=2)), det_exp=$(round(en_per["Global"].det_expected, digits=3)), cov_infl=$(round(en_per["Global"].cov_inflation_factor, digits=2))")

    top_en_idx = sortperm(en_per["ZScores"]; rev=true)[1:5]
    println("Top Periodic-Markov calibrated ENSO recurrence lag peaks:")
    for ti in top_en_idx
        lag = wins_en[ti]
        println("  lag=$lag months ($(round(lag/12, digits=2)) yr): Z=$(round(en_per["ZScores"][ti], digits=2)), p_SP=$(round(en_per["PValues"][ti], sigdigits=3))")
    end

    # 2C. Markov-Calibrated Recurrence Persistence Landscape on Niño 3.4 (lags 6..60 months)
    rrs_en = collect(0.05:0.05:0.45)
    wins_en_scan = collect(6:2:60)
    scan_en = recurrence_persistence_scan(
        en.nino34; rr_range=rrs_en, window_range=wins_en_scan, lmin=4,
        null_model=:markov, tail_method=:saddlepoint
    )
    top_en_life = sortperm(scan_en.lifespans; rev=true)[1:5]
    println("\n--- 2C. ENSO Markov Persistence Landscape (6–60 months) ---")
    for li in top_en_life
        w = wins_en_scan[li]
        println("  Lag $w months ($(round(w/12, digits=2)) yr): lifespan=$(round(scan_en.lifespans[li], digits=2)), max_Z=$(round(scan_en.max_z_by_window[li], digits=2)), min_p=$(round(scan_en.min_p_by_window[li], sigdigits=3))")
    end

    # 2D. Time-Reversal Asymmetry of El Niño / La Niña Phase Cycle (3 states: La Niña <= -0.5, Neutral, El Niño >= +0.5)
    syms_en3 = [v <= -0.5 ? 1 : (v >= 0.5 ? 3 : 2) for v in en.nino34]
    asym_en3 = cycle_asymmetry_test(syms_en3, [1, 2, 3]; m=3, tail_method=:saddlepoint)
    stn_en3 = symbolic_transition_network(syms_en3; m=3)
    println("\n--- 2D. ENSO 3-State Cycle Asymmetry (1=La Niña, 2=Neutral, 3=El Niño) ---")
    println("Counts: 3->1 (El Niño->La Niña direct)=$(stn_en3.counts[3,1]), 1->3=$(stn_en3.counts[1,3]), 3->2=$(stn_en3.counts[3,2]), 2->3=$(stn_en3.counts[2,3])")
    println("Net edge flux=$(round(asym_en3.net_edge_flux, digits=1)), Z=$(round(asym_en3.z_flux, digits=2)), p_SP=$(round(asym_en3.p_flux, sigdigits=3))")

    # 2E. Cross-Recurrence & Time-Slide Coupling: Eastern Pacific (Niño 1+2) vs Central Pacific (Niño 4)
    n12_std = (en.nino12 .- mean(en.nino12)) ./ std(en.nino12)
    n4_std  = (en.nino4 .- mean(en.nino4)) ./ std(en.nino4)
    lags_pac = collect(-12:12)
    crqa_pac = streaming_rqa_moments_test(
        n12_std; data2=n4_std, fixed_rate=0.20, lmin=4,
        window_range=lags_pac, null_model=:markov, tail_method=:saddlepoint
    )
    best_pac_i = argmax(crqa_pac["ZScores"])
    best_pac_lag = lags_pac[best_pac_i]
    best_pac_z = crqa_pac["ZScores"][best_pac_i]
    cc_pac = cross_coincidence_test(n12_std, n4_std; delay_samples=6, epsilon=0.55, lmin=4, n_slides=150, use_hilbert=true, null_model=:markov)
    println("\n--- 2E. Equatorial Pacific Coupling (Niño 1+2 vs Niño 4) ---")
    println("Streaming Cross-RQA peak lag = $best_pac_lag months (+ = Niño 1+2 leads Niño 4), Z=$(round(best_pac_z, digits=2)), p_SP=$(round(crqa_pac["PValues"][best_pac_i], sigdigits=3))")
    println("Time-slide cross_coincidence_test: z_slide_jrm=$(round(cc_pac.z_slide_jrm, digits=2)), z_slide_crm=$(round(cc_pac.z_slide_crm, digits=2)), z_slide_phase=$(round(cc_pac.z_slide_phase, digits=2)), composite_z=$(round(cc_pac.composite_z, digits=2))")

    # -----------------------------------------------------------------------
    # Figure 2: Modern Climate ENSO (2×2 Publication Panel)
    # -----------------------------------------------------------------------
    fig2_clean = Figure(size=(1400, 960), fontsize=13)
    Label(fig2_clean[0, 1:2], "Modern Climate Inference on NOAA ERSSTv5 Niño 3.4 (1950–2026, N = $n Months)", fontsize=17, font=:bold)

    axA = Axis(fig2_clean[1, 1],
        title="A. Seasonal ENSO Persistence p₁₁(Month): Spring Predictability Barrier",
        xlabel="Calendar Month",
        ylabel="Active-ENSO Retention Probability p₁₁",
        xticks=(1:12, mnames),
        limits=(0.5, 12.5, 0.56, 1.02))
    vspan!(axA, 3.5, 6.5, color=(:darkorange, 0.14))
    lines!(axA, 1:12, p11_by_month, color=:teal, linewidth=2.8)
    scatter!(axA, 1:12, p11_by_month, color=:teal, markersize=10)
    scatter!(axA, [min_m, 5], [p11_by_month[min_m], p11_by_month[5]], color=:crimson, markersize=14,
             label="Persistence Min (Jan: $(round(p11_by_month[1], digits=2)), May: $(round(p11_by_month[5], digits=2)))")
    scatter!(axA, [max_m], [p11_by_month[max_m]], color=:navy, markersize=14,
             label="Winter Lock-In Max ($(mnames[max_m]): $(round(p11_by_month[max_m], digits=2)))")
    text!(axA, 3.85, 0.62, text="Spring Barrier\n(Apr–Jun)", fontsize=11, color=:darkorange3, font=:bold)
    axislegend(axA, position=:rb, framealpha=0.88)

    axB = Axis(fig2_clean[1, 2],
        title="B. Niño 3.4 Recurrence Lag Profile (6–60 Months): Null Model Comparison",
        xlabel="Lag (Months)",
        ylabel="Diagonal DET Z-Score")
    hlines!(axB, [0.0], color=:gray65, linewidth=1)
    hlines!(axB, [1.96, -1.96], color=:gray45, linestyle=:dash, linewidth=1.2)
    lines!(axB, wins_en, en_iid["ZScores"], color=(:firebrick, 0.65), linestyle=:dot, linewidth=1.8,
           label=":iid (Global Z=$(round(en_iid["Global"].z_score, digits=1)))")
    lines!(axB, wins_en, en_mkv["ZScores"], color=:darkorange, linewidth=2.0,
           label=":markov+Bartlett (Z=$(round(en_mkv["Global"].z_score, digits=2)))")
    lines!(axB, wins_en, en_per["ZScores"], color=:teal, linewidth=2.4,
           label=":periodic_markov P=12 (Z=$(round(en_per["Global"].z_score, digits=2)))")
    axislegend(axB, position=:rt, framealpha=0.88)

    glC = fig2_clean[2, 1] = GridLayout()
    axC = Axis(glC[1, 1],
        title="C. Niño 3.4 Markov Persistence Landscape (Multi-Year ENSO Modes)",
        xlabel="Recurrence Rate (RR)",
        ylabel="Lag (Months)")
    hm2 = heatmap!(axC, rrs_en, Float64.(wins_en_scan), scan_en.z_matrix, colormap=:RdBu, colorrange=(-5.0, 5.0))
    Colorbar(glC[1, 2], hm2, label="Markov Z-Score")

    axD = Axis(fig2_clean[2, 2],
        title="D. East–Central Pacific Cross-RQA (Niño 1+2 vs. Niño 4)",
        xlabel="Lag (Months, + = Niño 1+2 leads Niño 4)",
        ylabel="Markov-Calibrated Cross-RQA Z-Score",
        limits=(-13, 13, -3.5, 2.7))
    hlines!(axD, [0.0], color=:gray65, linewidth=1)
    hlines!(axD, [1.96], color=:darkorange, linestyle=:dash, linewidth=1.4, label="Z = 1.96")
    lines!(axD, lags_pac, crqa_pac["ZScores"], color=:navy, linewidth=2.4, label="Streaming Cross-RQA (:markov)")
    scatter!(axD, [best_pac_lag], [best_pac_z], color=:crimson, markersize=12,
             label="Peak lag = $(best_pac_lag) mo (Z=$(round(best_pac_z, digits=2)))")
    axislegend(axD, position=:lt, framealpha=0.88)

    out2 = joinpath(ASSETS_DIR, "vignette_climate_enso.png")
    save(out2, fig2_clean)
    println("Saved Figure 2 to $out2")
end

run_paleoclimate_ngrip()
run_modern_climate_enso()
