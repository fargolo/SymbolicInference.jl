```@meta
CurrentModule = SymbolicInference
```

# Vignette: Paleoclimate & Modern Climate Inference (Greenland NGRIP $\delta^{18}\text{O}$ & NOAA Niño 3.4)

> **Plain-Language Overview — What These Climate Records Measure & What We Found**
>
> Climate scientists often ask a deceptively simple question: *when a climate record wobbles up and down, is it following a real physical rhythm (like an ocean cycle or tipping point), or is it just random weather slowly fading out over time?* Traditional statistical tests often get fooled by "climate memory"—because oceans and ice sheets warm and cool slowly, even pure randomness looks deceptively organized.
>
> In this vignette, we apply exact mathematical tests from `SymbolicInference.jl` to two famous real-world climate records—**41,800 years of ancient Greenland ice** and **76 years of tropical Pacific Ocean temperatures**—to separate true climate dynamics from background thermal inertia:
>
> - **Ancient Greenland Ice (NGRIP, 41,760 years ago to today):** Tiny chemical differences in oxygen trapped inside ancient snowfall act as a natural thermometer. Our analysis shows that during the last Ice Age, Greenland's climate did **not** tick like a simple clockwork pendulum. Instead, it got **trapped for centuries** in either freezing or mild states before snapping abruptly, with genuine climate echoes repeating every **100–400 years** and weakly around **1,000–1,200 years**. Climate instability peaked **17,800 years ago** as the great ice sheets began breaking down, while the calmest, most locked-in climate occurred **7,600 years ago** during the warm Mid-Holocene.
> - **Modern Tropical Pacific (El Niño / La Niña, 1950–2026):** Monthly ocean surface temperatures in the central Pacific reveal why weather forecasters dread springtime: once an El Niño or La Niña takes hold in autumn/winter, it has a **92–96% chance** of persisting month to month, but that persistence plunges in **January and May** (the famous *Spring Predictability Barrier*). Even after filtering out both seasonal cycles and ocean memory, a clear **~4.3-year El Niño rhythm** stands out, and warming off the coast of Peru/Ecuador tends to ripple westward into the central Pacific roughly **6 months later**.

Climate and paleoclimate time series pose one of the hardest statistical inference problems in Earth-system science: they combine **strong red-noise memory** (oceanic and cryospheric thermal inertia), **seasonal phase-locking** (the annual insolation cycle), **abrupt regime shifts** (Dansgaard–Oeschger warming events), and **non-stationary trends**. Classical surrogate-free i.i.d. tests mistake thermal inertia for deterministic chaos, while Monte Carlo surrogate ensembles (IAAFT / phase randomization) are slow and hit hard $p$-value floors.

This vignette demonstrates how `SymbolicInference.jl v2.0` (powered by `AnalyticComb.jl v2.1`) performs **exact, surrogate-free analytical inference** on two canonical public NOAA datasets cached in `docs/src/assets/data/`:

1. **Paleoclimate (41.8 kyr):** Greenland **NGRIP & GRIP ice-core $\delta^{18}\text{O}$** on the GICC05 20-year chronology ($N = 2{,}088$ bins spanning $41.76\text{–}0.02\text{ ka b2k}$; NGRIP Dating Group, NOAA NCEI Study 2493).
2. **Modern Climate (76 years):** **NOAA CPC ERSSTv5 monthly Niño 3.4, Niño 1+2, and Niño 4 SST anomalies** ($N = 918$ months, Jan 1950 – Jun 2026).

All computations and figures are fully reproducible via [`docs/generate_climate_vignette.jl`](https://github.com/fargolo/SymbolicInference.jl/blob/main/docs/generate_climate_vignette.jl).

---

## Part 1: Greenland Paleoclimate — NGRIP $\delta^{18}\text{O}$ (41.76 – 0.02 ka b2k)

> **For General Readers:** When snow falls over Greenland and compresses into glacial ice, it locks away a chemical fingerprint called **$\delta^{18}\text{O}$** (the ratio of heavier to lighter oxygen atoms). Warmer air carries more heavy oxygen, so drilling kilometers down into the Greenland ice sheet gives scientists a direct, 20-year-by-20-year thermometer stretching back over **41,760 years**.
>
> **The Gist of Our Findings:** Comparing the **Last Ice Age** (41,760–11,700 years ago) with our modern **Holocene** warm era (the last 11,700 years) shows that naive statistics mistake slow Ice Age temperature memory for rigid predictability. Once we filter out that memory, two genuine physical signals survive: (1) Ice Age climate got **stuck in bistable cold/warm states** far longer than random drift allows, and (2) real climate recurrences emerge at **100–400 year** and **~1,000–1,220 year** intervals. Meanwhile, our stability scan automatically pinpoints the **most chaotic moment** of the entire record at **17,800 years ago** (right as the Ice Age began collapsing) and the **most stable era** at **7,600 years ago** (the warm Mid-Holocene).

Oxygen isotope ratios ($\delta^{18}\text{O}$, in ‰) in Greenland ice cores serve as a direct paleothermometer of North Atlantic surface temperatures. The 41.76 kyr NGRIP record spans two radically different climate regimes:
- **Last Glacial Period ($41.76\text{–}11.70\text{ ka b2k}$, $N = 1{,}504$):** Cold baseline ($\mu = -42.08\text{‰}$, $\sigma = 1.89\text{‰}$) punctuated by abrupt Dansgaard–Oeschger (D–O) warming jumps of $5\text{–}10^\circ\text{C}$ within decades, followed by gradual millennial cooling.
- **Holocene Interglacial ($11.70\text{–}0.02\text{ ka b2k}$, $N = 584$):** Warm, low-variance plateau ($\mu = -35.15\text{‰}$, $\sigma = 0.75\text{‰}$).

![Paleoclimate Inference on Greenland NGRIP δ¹⁸O](assets/vignette_paleoclimate_ngrip.png)

### 1.1 Separating Red-Noise Thermal Memory from Bistable Glacial Trapping (`DET` vs. `LAM`)

```julia
using RecurrenceAnalysis, SymbolicInference

# x_glac (41.76-11.7 ka) and x_holo (11.7-0.02 ka) in chronological order (past -> present)
rm_glac = RecurrenceMatrix(x_glac, GlobalRecurrenceRate(0.15))
rm_holo = RecurrenceMatrix(x_holo, GlobalRecurrenceRate(0.15))

# Diagonal determinism (lags 100-2,000 yr) under :iid vs :markov + Bartlett covariance
glac_det_iid = rqa_moments_test(rm_glac; lmin=3, window_range=5:100, null_model=:iid, tail_method=:saddlepoint)
glac_det_mkv = rqa_moments_test(rm_glac; lmin=3, window_range=5:100, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)

# Vertical laminarity (state trapping, direction=:vertical)
glac_lam_mkv = rqa_moments_test(rm_glac; lmin=3, window_range=1:length(x_glac), direction=:vertical, theiler=5, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)
holo_lam_mkv = rqa_moments_test(rm_holo; lmin=3, window_range=1:length(x_holo), direction=:vertical, theiler=5, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)
```

| Climate Epoch | Metric | Null Model | Observed | Expected | Global $Z$ | $p_{11}$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| **Glacial (41.8–11.7 ka)** | Diagonal `DET` (100–2,000 yr) | `:iid` | `0.180` | `0.060` | `+58.51` | — |
| **Glacial (41.8–11.7 ka)** | Diagonal `DET` (100–2,000 yr) | `:markov` + Bartlett | `0.180` | `0.173` | `+1.16` | `0.265` |
| **Glacial (41.8–11.7 ka)** | Vertical `LAM` (trapping) | `:markov` + Bartlett | `0.253` | `0.241` | **`+2.79`** | `0.320` |
| **Holocene (11.7–0.02 ka)** | Diagonal `DET` (100–2,000 yr) | `:iid` | `0.149` | `0.065` | `+26.29` | — |
| **Holocene (11.7–0.02 ka)** | Diagonal `DET` (100–2,000 yr) | `:markov` + Bartlett | `0.149` | `0.145` | `+0.53` | `0.240` |
| **Holocene (11.7–0.02 ka)** | Vertical `LAM` (trapping) | `:markov` + Bartlett | `0.189` | `0.173` | `+1.85` | `0.265` |

**Paleoclimatological Inference (Panel B):**
- **Why `:iid` fails:** An i.i.d. recurrence test reports $Z = +58.51$ for the Glacial period and $Z = +26.29$ for the Holocene, falsely claiming overwhelming global determinism in both epochs simply because ice-core $\delta^{18}\text{O}$ has multi-decadal red-noise memory.
- **What `:markov` + Bartlett reveals:** Once 1st-order diagonal persistence ($p_{11} \approx 0.24\text{–}0.27$) and cross-diagonal correlation (`cov_inflation_factor = 1.71` in Glacial, `1.31` in Holocene) are accounted for, **aggregate diagonal determinism disappears ($Z = +1.16$ Glacial, $Z = +0.53$ Holocene)**. That is, Greenland climate does *not* evolve on a simple low-dimensional deterministic limit cycle across all lags.
- **Genuine bistable trapping in the Glacial period:** In sharp contrast, **vertical laminarity (`LAM`, state trapping)** remains statistically significant during the Last Glacial Period (**$Z = +2.79$**, `lam_obs = 0.253`), whereas Holocene trapping is weaker ($Z = +1.85$, `lam_obs = 0.189`). Physically, this reflects **metastable stadial/interstadial bistability**: during the glacial period, the Atlantic Meridional Overturning Circulation (AMOC) became trapped for centuries in either a cold stadial or warm interstadial state before tipping abruptly.

### 1.2 Which Paleoclimate Recurrence Periods Survive Markov Calibration? (`recurrence_persistence_scan`)

Scanning across recurrence rates $RR \in [0.05, 0.40]$ and lags $200\text{–}2{,}000\text{ yr}$ (Panel D) isolates the specific timescales that exceed red-noise persistence:

- **Centennial recurrence band ($100\text{–}400\text{ yr}$):** Both the lag scan (`lag = 100 yr`: $Z = +4.87, p_{\text{SP}} = 1.3 \times 10^{-5}$; `lag = 160 yr`: $Z = +4.80, p_{\text{SP}} = 1.7 \times 10^{-5}$) and the persistence landscape (`200–400 yr`: `lifespan = 0.30`, $\max Z = +4.51$, $\min p_{\text{SP}} = 5.9 \times 10^{-6}$) show **highly persistent multi-scale coherence across the entire recurrence-rate filtration**. This suggests that glacial North Atlantic climate exhibits genuine **centennial-scale recurrence (100–400 yr)**—consistent with Gleissberg/Suess–de Vries solar forcing and centennial AMOC/sea-ice feedbacks—well above 1st-order AR(1) red noise.
- **Millennial D–O spacing ($1{,}000\text{–}1{,}220\text{ yr}$):** A localized millennial peak emerges at **`lag = 1,220 yr` ($Z = +2.74, p_{\text{SP}} = 0.0063$)** and **`lag = 1,000 yr` ($\max Z = +2.99, p_{\text{SP}} = 0.017$)** in the persistence landscape, while lags between $500\text{–}900\text{ yr}$ and $1{,}400\text{–}2{,}000\text{ yr}$ remain indistinguishable from Markov noise. This indicates that Dansgaard–Oeschger events exhibit a **weakly preferred ~1.0–1.2 kyr recurrence timescale** rather than a strictly periodic clock (consistent with noise-induced / stochastic resonance pacing of millennial AMOC flips).

### 1.3 Stability Lock-In vs. Tipping-Point Volatility (`sliding_pole_scan`)

Applying `sliding_pole_scan` (2,000-year moving window, 200-year step, `method=:recurrence`) tracks the analytical Markov persistence pole gap $1/p_{11} - 1$ continuously from $41.76\text{ ka}$ to present (Panel A, crimson curve):

- **Strongest climate lock-in (`gap = 0.005`, $p_{11} = 0.995$) at `7.58 ka b2k`:** The persistence pole collapses almost to unity ($z_{\text{coh}} \to 1^+$) right in the **Mid-Holocene Thermal Optimum**, quantifying the extraordinary stability of the interglacial state after Northern Hemisphere ice-sheet decay completed.
- **Peak climatic volatility (`gap = 9.0`, $p_{11} = 0.10$) at `17.78 ka b2k`:** The persistence gap spikes by more than three orders of magnitude right at the **Last Glacial Maximum $\to$ Termination I / Heinrich Stadial 1 onset**, pinpointing the exact interval of maximum North Atlantic instability before the Bølling–Allerød abrupt warming ($14.7\text{ ka}$).

### 1.4 Time-Reversal Irreversibility & Greenland Synchronization (`cycle_asymmetry_test`, `cross_coincidence_test`)

Discretizing $\delta^{18}\text{O}$ into 3 quantile regimes (`1 = Stadial`, `2 = Transitional`, `3 = Interstadial`) and testing the sawtooth cycle `1 → 3 → 2 → 1` (abrupt warming `1→3` followed by two-step gradual cooling `3→2→1`) at a 100-year step (`lag = 5`) yields a nuanced, statistically honest result (Panel C):
- **Glacial NGRIP (`41.8–11.7 ka`):** The net edge flux has the expected positive sawtooth sign (`+14.0`: `33` abrupt `1→3` warmings vs. `26` abrupt `3→1` coolings), **but does not reach significance on its own ($Z = +0.73, p_{\text{SP}} = 0.483$)** because only ~10 major D–O transitions occur within the 30 kyr window, limiting statistical power under a coarse 3-state partition.
- **Holocene NGRIP (`11.7–0.02 ka`):** Shows a mild directional asymmetry (**$Z = +2.16, p_{\text{SP}} = 0.034$**) driven by the **non-stationary Neoglacial cooling trend** from the warm Early/Mid-Holocene toward the cooler Late Holocene. This highlights an essential methodological lesson: non-zero cycle flux can arise from *either* stationary non-equilibrium sawtooth oscillations *or* secular drift, and should always be interpreted alongside the trajectory itself.
- **Regional Synchronization (NGRIP vs. GRIP, `0–32.4 ka`):** `cross_coincidence_test` confirms highly significant synchronous variability across the two Greenland ice cores (`sync_crm = 0.71`, $Z_{\text{slide,CRM}} = +2.60$, `composite_z = +6.16`), ruling out local depositional noise.

---

## Part 2: Modern Climate — NOAA ERSSTv5 Niño 3.4 (1950 – 2026)

> **For General Readers:** Every few years, a vast stretch of the equatorial Pacific Ocean warms up (**El Niño**) or cools down (**La Niña**), reshaping rainfall, droughts, and heatwaves across the globe. Scientists track this heartbeat using the **Niño 3.4 index**—the monthly temperature difference (in °C) from normal in the central equatorial Pacific—alongside eastern coastal waters (**Niño 1+2**, off Peru/Ecuador) and western-central waters (**Niño 4**).
>
> **The Gist of Our Findings:** Over 76 years of monthly ocean measurements (1950–2026), our methods recover three core behaviors of the Pacific without running a single Monte Carlo simulation: (1) **Winter lock-in vs. spring breakdown**—active El Niño/La Niña events have a **92–96% chance** of persisting from month to month in autumn/winter, but drop sharply to **~71%** in January and May; (2) **A real ~4.3-year cycle**—after stripping away both seasonal swings and slow ocean memory, a sharp recurrence peak at **51–52 months (4.25–4.33 years)** still stands out cleanly; and (3) **Westward ripple**—warm anomalies in the eastern Pacific (`Niño 1+2`) tend to lead the central Pacific (`Niño 4`) by about **6 months**.

The El Niño–Southern Oscillation (ENSO) is the dominant mode of interannual global climate variability. Using 918 consecutive monthly observations of NOAA ERSSTv5 Niño 3.4, Niño 1+2, and Niño 4 SST anomalies (Jan 1950 – Jun 2026), we test four core dynamical hypotheses.

![Modern Climate Inference on NOAA ERSSTv5 Niño 3.4](assets/vignette_climate_enso.png)

### 2.1 Quantifying the Boreal Spring Predictability Barrier (`estimate_periodic_markov_params`)

Defining an active ENSO state by the official NOAA Oceanic Niño Index threshold ($|\text{Niño 3.4 anomaly}| \ge 0.5^\circ\text{C}$) and fitting a 12-month cyclostationary Markov chain (`period = 12`) directly extracts the month-by-month retention probability $p_{11}(m)$ (Panel A):

```julia
bin_enso = Int.(abs.(nino34) .>= 0.5)
pm_enso = AnalyticComb.estimate_periodic_markov_params([bin_enso], 12; laplace=0.5)
```

- **Winter Phase-Locking (Oct–Dec):** Active ENSO retention peaks in boreal autumn and early winter (**`Dec`: $p_{11} = 0.956$**, **`Oct`: $0.931$**, **`Nov`: $0.918$**). Once an El Niño or La Niña event establishes by October, it has a **92–96% month-to-month survival probability** through December.
- **Spring Predictability Barrier (Jan–May):** Retention plunges in **`Jan` ($p_{11} = 0.708$)** and again sharply in **`May` ($p_{11} = 0.716$)**, while new-event initiation hits its annual minimum in **`Feb` ($p_{01} = 0.045$)**.
- **Domain Inference:** This directly reproduces the celebrated **ENSO Boreal Spring Predictability Barrier** purely from analytical periodic-Markov transition parameters: equatorial Pacific thermocline–wind coupling weakens in boreal spring, allowing active events to terminate and making cross-spring forecasts fundamentally harder than autumn-to-winter persistence forecasts.

### 2.2 Isolating the ~4.3-Year ENSO Cycle Above Red Noise (`:periodic_markov` & Persistence Landscape)

```julia
rm_enso = RecurrenceMatrix(nino34, GlobalRecurrenceRate(0.20))
en_iid = rqa_moments_test(rm_enso; lmin=4, window_range=6:60, null_model=:iid, tail_method=:saddlepoint)
en_mkv = rqa_moments_test(rm_enso; lmin=4, window_range=6:60, null_model=:markov, cov_correction=:bartlett, tail_method=:saddlepoint)
en_per = rqa_moments_test(rm_enso; lmin=4, window_range=6:60, null_model=:periodic_markov, period=12, cov_correction=:bartlett, tail_method=:saddlepoint)

scan_en = recurrence_persistence_scan(nino34; rr_range=0.05:0.05:0.45, window_range=6:2:60, lmin=4, null_model=:markov, tail_method=:saddlepoint)
```

| Null Model (Niño 3.4, lags 6–60 mo) | `det_observed` | `det_expected` | `cov_inflation` | Global $Z$ |
| :--- | :---: | :---: | :---: | :---: |
| `:iid` | `0.406` | `0.028` | `1.00` | `+105.4` |
| `:markov` + Bartlett | `0.406` | `0.396` | `3.53` | `+0.35` |
| `:periodic_markov` ($P = 12$) + Bartlett | `0.406` | `0.396` | `3.53` | `+0.36` |

**Climatological Inference (Panels B & C):**
- **Broadband ENSO is red-noise dominated:** An i.i.d. test flags Niño 3.4 at $Z = +105.4$, whereas accounting for serial persistence and strong cross-lag covariance (`cov_inflation_factor = 3.53`) brings the global aggregate $Z$ to `+0.35–0.36`. Thus, across arbitrary lags, most ENSO recurrence is explained by oceanic mixed-layer memory.
- **Two physically distinct modes survive Markov & Periodic-Markov calibration:**
  1. **Intra-event persistence ($6\text{–}10\text{ months}$):** Significant across the persistence filtration (`lag = 6–10 mo`, `lifespan = 0.35–0.40`, $\max Z = +3.77$, $\min p_{\text{SP}} = 1.0 \times 10^{-4}$), reflecting the typical ~9-month lifetime of individual El Niño/La Niña episodes.
  2. **The canonical ~4.3-year ENSO recurrence period (`51–56 months`):** In the `:periodic_markov` lag scan, **`lag = 51 months` (`4.25 yr`)** breaks cleanly above the seasonal null (**$Z = +2.70, p_{\text{SP}} = 0.0069$**), and in the Markov persistence landscape, **`lag = 52 months` (`4.33 yr`)** stands out as a razor-sharp dark-blue ridge (**$\max Z = +4.70, \min p_{\text{SP}} = 2.8 \times 10^{-4}$, `lifespan = 0.20`**), flanked by `56 months` ($Z = +2.80$). **This provides surrogate-free analytical evidence for a quasi-periodic ~4.25–4.7 year ENSO oscillation**—matching the delayed-oscillator / recharge-discharge equatorial Kelvin–Rossby wave adjustment timescale—that cannot be dismissed as seasonal red noise.

### 2.3 East–Central Pacific Coupling (`streaming_rqa_moments_test` & `cross_coincidence_test`)

Comparing eastern Pacific coastal SST anomalies (`Niño 1+2`, off Peru/Ecuador) against central Pacific anomalies (`Niño 4`, near the Date Line) via matrix-free cross-RQA (`streaming_rqa_moments_test(..., data2=n4_std)`) and circular time-slide coincidence (`cross_coincidence_test`) reveals (Panel D):
- **Strong Basin-Wide Synchronization:** `cross_coincidence_test` confirms highly significant zero-lag equatorial Pacific coupling ($Z_{\text{slide,CRM}} = +5.03$, `composite_z = +3.39`).
- **Westward Anomaly Propagation (`lag = +6 months`):** The Markov-calibrated cross-RQA profile is strongly asymmetric toward positive lags, peaking at **`lag = +6 months` ($Z = +1.92, p_{\text{SP}} = 0.034$)** where `Niño 1+2` leads `Niño 4` (while negative lags where `Niño 4` leads `Niño 1+2` drop below $Z = -2$). Physically, this captures the classic **westward propagation of eastern-Pacific warming anomalies** (via anomalous zonal advection and trade-wind relaxation) during canonical Eastern Pacific El Niño events.

---

### Summary of Domain-Specific Findings

| System | Key Analytical Result | Physical / Climate Interpretation |
| :--- | :--- | :--- |
| **Greenland NGRIP (Glacial)** | `DET` Markov $Z=+1.16$, but **`LAM` $Z=+2.79$** | Glacial climate is not a simple deterministic cycle, but exhibits genuine **bistable stadial/interstadial trapping** |
| **Greenland NGRIP (Periods)** | Centennial **`100–400 yr`** ($p_{\text{SP}} \sim 10^{-6}$) & millennial **`1,000–1,220 yr`** ($p_{\text{SP}} = 0.006$) | Significant centennial solar/AMOC coherence plus a weakly preferred ~1.0–1.2 kyr D–O pacing timescale |
| **Greenland NGRIP (Stability)** | Min pole gap at **`7.58 ka`** (`0.005`), max at **`17.78 ka`** (`9.0`) | Maximum stability in the **Mid-Holocene Thermal Optimum**; peak instability at **LGM / Heinrich Stadial 1** |
| **NOAA Niño 3.4 (Seasonality)** | `Dec` $p_{11}=0.956$ vs. `Jan`/`May` $p_{11}=0.708\text{–}0.716$ | Directly quantifies **Boreal Winter ENSO lock-in** and the **Spring Predictability Barrier** |
| **NOAA Niño 3.4 (Periods)** | **`51–52 mo` (`4.25–4.33 yr`)** ridge ($\max Z = +4.70, p_{\text{SP}} = 2.8 \times 10^{-4}$) | Surrogate-free evidence for the **~4.3-year recharge–discharge ENSO mode** above seasonal red noise |
| **Niño 1+2 vs. Niño 4** | Cross-RQA peak at **`+6 mo`** ($p_{\text{SP}}=0.034$), `composite_z = +3.39` | Basin-wide equatorial coupling with **westward East→Central Pacific anomaly propagation** |
