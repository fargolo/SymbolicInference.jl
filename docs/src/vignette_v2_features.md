```@meta
CurrentModule = SymbolicInference
```

# Vignette: v2.0 — Saddle-Point Tails, Cyclostationary Nulls, Streaming RQA & Persistence Landscapes

> **Plain-Language Overview — What's New in `v2.0` and Why It Matters**
>
> When analyzing real-world recordings—like decades of daily weather, heartbeats, or DNA—scientists want to know whether a striking pattern is a **genuine discovery** or just **coincidence**. Standard tools stumble on four everyday realities: (1) **rare extremes** break the bell-curve approximation, (2) **seasons** make winter behave differently from summer, (3) **long recordings** (tens of thousands of points) blow up computer memory, and (4) choosing a single "closeness" cutoff can hide true cycles.
>
> `SymbolicInference.jl v2.0` solves all four mathematically—computing exact rare-event probabilities in milliseconds, accounting for repeating seasonal cycles, streaming through 25,000+ data points in a fraction of a second, and scanning across all thresholds at once to spotlight real rhythms above background noise.

Building on Chapters **V.6**, **VIII.9**, and **IX.5–IX.10** of Flajolet & Sedgewick (*Analytic Combinatorics*, 2009), `SymbolicInference.jl v2.0` (powered by `AnalyticComb.jl v2.1`) eliminates four major bottlenecks of classical nonlinear time-series inference:

| Challenge | Classical Limitation | `SymbolicInference.jl v2.0` Solution |
| :--- | :--- | :--- |
| **Extreme-event tails ($Z > 4$, $n \ge 10^4$)** | Gaussian approximations fail exponentially in the tail; exact `Taylor1` expansion costs $O(n^2)$ | `tail_method=:saddlepoint` (Lugannani–Rice $O(m^3 \log n)$ CGF, underflow-free `log_p_value`, Chernoff bound) |
| **Seasonal / periodic persistence** | Homogeneous `:markov` averages over winter/summer or codon-frame regimes | `rqa_moments_test(...; null_model=:periodic_markov, period=P)` |
| **Long records ($N \ge 25{,}000$) & cross-diagonal correlation** | Dense $N \times N$ recurrence matrices exhaust RAM; naive variance ignores adjacent-lag covariance | Sparse extraction, matrix-free `streaming_rqa_moments_test`, and `cov_correction=:bartlett` |
| **Multi-scale threshold selection** | Single-$\varepsilon$ RQA depends on recurrence-rate choice; i.i.d. TDA barcodes misclassify red noise | `recurrence_persistence_scan(...; null_model=:markov)` & `plot_persistence_landscape` |

All results and figures below are reproducible via [`docs/generate_v2_vignette.jl`](https://github.com/fargolo/SymbolicInference.jl/blob/main/docs/generate_v2_vignette.jl).

![SymbolicInference.jl v2.0 Overview](assets/vignette_v2_features.png)

---

## 1. Exact Saddle-Point Large-Deviation Tails (`tail_method=:saddlepoint`)

In rare-event regimes (genome-wide FDR, extreme heatwaves, or deep-tail recurrence anomalies), the Central Limit Theorem breaks down. `AnalyticComb.jl v2.1` evaluates the exact finite-$n$ cumulant generating function $K_n(\theta) = \log \mathbb{E}[e^{\theta X_n}]$ via overflow-safe log-scaled binary matrix exponentiation in $O(m^3 \log n)$ time, yielding Lugannani–Rice tail probabilities, finite `log_p_value`s without `Float64` underflow, and exact Cramér–Legendre Chernoff bounds $\exp(-I_n(x_{\text{obs}}))$:

```julia
using AnalyticComb, Distributions

p00, p01, p10, p11 = 0.85, 0.15, 0.45, 0.55
mom = AnalyticComb.markov_bin_runs_moments(p00, p01, p10, p11, 3, 200; mode="length_ge")
# mean = 28.53, std = 9.96

# Compare deep-tail probability at x = 92 (Z = 6.37)
sp = AnalyticComb.markov_bin_runs_saddlepoint_pval(p00, p01, p10, p11, 3, 92, 200; mode="length_ge")
# log10(p_SP) = -7.27, log10(Chernoff) = -6.20
# Gaussian normal approximation: log10(p_Gauss) = -10.03 (underestimates tail by ~580x!)

# Overflow-free scaling to n = 100_000 in milliseconds
sp_huge = AnalyticComb.markov_bin_runs_saddlepoint_pval(p00, p01, p10, p11, 3, 18_000, 100_000; mode="length_ge")
# converged = true, log_p_value = -126.93, rate_function = 123.26
```

**Interpretation (Panel A):** Because binary run-length sums are right-skewed, the Gaussian normal approximation underestimates the tail probability at $Z = 6.37$ by nearly **three orders of magnitude** ($\log_{10} p_{\text{Gauss}} = -10.03$ vs. $\log_{10} p_{\text{SP}} = -7.27$). `tail_method=:saddlepoint` (used automatically under `tail_method=:auto`) is available directly in `rqa_moments_test`, `streaming_rqa_moments_test`, `symbolic_word_test`, and `cycle_asymmetry_test`.

---

## 2. Cyclostationary (`:periodic_markov`) Calibration for Seasonal Dynamics

Climate indices, physiological rhythms, and protein-coding DNA exhibit periodically modulated transition persistence $\mathbf{P}^{(1)}, \dots, \mathbf{P}^{(P)}$. Consider a 50-year (600-month) cyclostationary AR(1) process with strong winter persistence ($\phi = 0.92$) and weak summer persistence ($\phi = 0.15$):

```julia
using Random, RecurrenceAnalysis, SymbolicInference

rng = MersenneTwister(2026)
n_seas, P_seas = 600, 12
x_seas = zeros(Float64, n_seas)
for t in 2:n_seas
    phase = mod1(t, P_seas)
    phi_t = 0.55 + 0.37 * cos(2π * (phase - 1) / P_seas)
    x_seas[t] = phi_t * x_seas[t - 1] + sqrt(max(1.0 - phi_t^2, 0.05)) * randn(rng)
end

rm_seas = RecurrenceMatrix(x_seas, GlobalRecurrenceRate(0.20))
res_iid = rqa_moments_test(rm_seas; lmin=3, window_range=1:24, null_model=:iid, tail_method=:saddlepoint)
res_mkv = rqa_moments_test(rm_seas; lmin=3, window_range=1:24, null_model=:markov, tail_method=:saddlepoint)
res_per = rqa_moments_test(rm_seas; lmin=3, window_range=1:24, null_model=:periodic_markov, period=P_seas, tail_method=:saddlepoint)
```

| Null Model | `det_observed` | `det_expected` | Global $Z$ | Interpretation |
| :--- | :---: | :---: | :---: | :--- |
| `:iid` | `0.174` | `0.102` | `+7.80` | Severe false positive from ignoring serial memory |
| `:markov` | `0.174` | `0.163` | `+0.85` | Captures mean persistence, misses seasonal modulation |
| `:periodic_markov` ($P=12$) | `0.174` | `0.167` | `+0.47` | Exact phase-specific monodromy calibration |

---

## 3. Matrix-Free `streaming_rqa_moments_test` & Bartlett Covariance Calibration

For long daily climate, EEG, or genomic records ($N \ge 25{,}000$), allocating an $N \times N$ recurrence matrix requires hundreds of millions of entries. `streaming_rqa_moments_test` computes off-diagonal recurrence runs directly in $O(N \cdot |\text{window\_range}|)$ time and $O(N)$ memory, while `cov_correction=:bartlett` adjusts the aggregated global variance for cross-diagonal correlation:

```julia
# N = 25,000 AR(1) red noise (phi = 0.90) — no N×N matrix allocated!
n_big = 25_000
x_big = zeros(Float64, n_big)
for t in 2:n_big
    x_big[t] = 0.90 * x_big[t - 1] + sqrt(1.0 - 0.90^2) * randn(rng)
end

res_stream = streaming_rqa_moments_test(
    x_big; fixed_rate=0.10, lmin=3, window_range=1:20,
    null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint
)
# Runtime: ~0.15 s | Global Z_bartlett = 1.07 (cov_inflation_factor = 1.30)
```

**Interpretation (Panel C):** Across 60 independent $\text{AR}(1)$ ($\phi = 0.92$) realizations tested against an external reference Markov null, naive variance summation (`cov_correction=:none`) exhibits substantial cross-diagonal overdispersion ($\text{SD}(Z) = 2.71$, $|Z| > 2$ in $48\%$ of trials). Enabling `cov_correction=:bartlett` reduces dispersion to $\text{SD}(Z) = 1.78$ ($32\%$ vs. $48\%$) without generating a single surrogate.

---

## 4. Markov-Calibrated Recurrence Persistence Landscapes (`recurrence_persistence_scan`)

Rather than fixing a single recurrence threshold $\varepsilon$, `recurrence_persistence_scan` sweeps a recurrence-rate filtration `rr_range`, computes exact Markov-calibrated $Z$-scores and saddle-point $p$-values at every `(RR, window)` pair, and extracts birth–death persistence intervals and lifespans:

```julia
n_tda = 240
x_osc = sin.(2π .* (1:n_tda) ./ 12.0) .+ 0.35 .* randn(rng, n_tda)

scan = recurrence_persistence_scan(
    x_osc;
    rr_range=collect(0.05:0.05:0.45),
    window_range=collect(1:20),
    lmin=3,
    null_model=:markov,
    tail_method=:saddlepoint
)

fig = plot_persistence_landscape(scan; title="Noisy Oscillator (T=12)")
```

**Interpretation (Panel D):** Across the recurrence-rate filtration $RR \in [0.05, 0.45]$, the Markov-calibrated persistence heatmap cleanly locks onto the true oscillation period at **window 12** (longest lifespan = `0.40`), while non-resonant lags remain near $Z \approx 0$ once local serial persistence is factored out.
