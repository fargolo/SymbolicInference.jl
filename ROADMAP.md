# Scientific & Development Roadmap: `SymbolicInference.jl` & `AnalyticComb.jl`

## Strategic Vision

Across climate physics, genomics, astrophysics, and neuroscience, nonlinear time-series and sequence analysis still relies heavily on brute-force Monte Carlo / IAAFT surrogate ensembles. Surrogates are computationally prohibitive on long records, suffer from hard $p$-value floors ($p \ge 10^{-3}\text{–}10^{-4}$), and struggle to separate colored-noise memory, seasonality, and amplitude decay from true deterministic or non-equilibrium structure.

`SymbolicInference.jl` (powered by `AnalyticComb.jl`) replaces surrogate ensembles with **exact analytical probability laws derived from Flajolet & Sedgewick's *Analytic Combinatorics* (2009)**.

- **Completed (`v1.x` / Part A & Ch. IV–V core):** Bernoulli & 1st-order Markov binary run BGFs (`rqa_moments_test`, vertical `LAM`, `rec_matrix_motifs`), damping-invariant Hilbert unit-cylinder embedding, Bandt–Pompe ordinal encoding, single-pattern Guibas–Odlyzko & KMP–Markov automata (`symbolic_word_test`), multimode beating, circular time-slide cross-coincidence, simple-pole `sliding_pole_scan`, Symbolic Transition Networks, finite-$n$ `cycle_asymmetry_test`, and recurrence network motifs — validated on damped oscillators, AR(1) drift, and GRCh38 vertebrate limb DNA (`HOXD13`, `SOX9`, `SHH` ZRS).
- **Strategic Objective:** Systematically unlock Chapters **V.4–V.6** and **VI–IX** of Flajolet & Sedgewick while sequencing releases around high-impact, reproducible scientific benchmarks — led by **climate & Earth-system science**.

---

## Sequencing for Maximum Scientific Impact

| Stage | Milestone | Target Deliverable / Impact |
| :--- | :--- | :--- |
| **Stage 1** | **`v2.0` Release** (`AnalyticComb.jl` + `SymbolicInference.jl`) | Saddle-point large-deviation tails ($O(1)$ in $n$), cyclostationary (periodic-Markov) nulls, streaming/sparse RQA + cross-diagonal covariance, Markov-calibrated TDA persistence landscapes |
| **Stage 2** | **Methods Paper + JOSS Companion** | *"Surrogate-Free Hypothesis Testing for Recurrence, Persistence, and Irreversibility via Analytic Combinatorics"* (target: *Chaos*, *PRE*, or *PRX* + *JOSS*) |
| **Stage 3** | **Flagship Climate Paper(s)** | Track A: Paleoclimate irreversibility & tipping points (NGRIP, CENOGRID, EPICA); Track B: Modern heatwave/blocking persistence, weather-regime circulation flux & CMIP6 dynamical scorecard (ERA5, NOAA, CMIP6) |
| **Stage 4** | **`v3.0` Release** (Flajolet Ch. V.4, V.5, VI–IX.11) | Continued-fraction excursion inference (duration × severity), multi-pattern Aho–Corasick & hidden/gapped motifs, forbidden ordinal De Bruijn graphs & permutation records, semi-Markov/polylog renewal nulls & pole-coalescence criticality, 2D strips & context-free RNA/trees |
| **Stage 5** | **Cross-Domain Showcase Papers** | Evo-Devo Zoonomia `ZRS` & *Hox* TADs; GWOSC ringdown overtones & SILSO solar cycle; Non-equilibrium brain/HRV arrow-of-time (PhysioNet / Sleep-EDF) |

---

## Stage 1: `v2.0` Detailed Engineering & Mathematical Specification

### 1.1 Exact Saddle-Point & Large-Deviation Tail Inference (`AnalyticComb.jl`)
*Flajolet & Sedgewick: Ch. VIII (§VIII.9), Ch. IX.5–IX.10 (Theorems IX.7, IX.8, IX.9, IX.14, IX.15)*

**Problem solved:** Normal approximations (`ccdf(Normal(0,1), z)`) fail exponentially in rare-event tails ($Z > 4$, genome-wide FDR at $p < 10^{-10}$, extreme heatwaves), while exact `Taylor1` expansion costs $O(n^2)$ and breaks down for $n > 10^4$.

**Implementation:**
- **Log-scaled binary matrix exponentiation** of the exponentially tilted transfer matrix $\mathbf{T}(e^\theta)$ with degree-2 `Taylor1` perturbation in $\theta$, evaluating exact finite-$n$ cumulant generating function $K_n(\theta) = \log \mathbb{E}[e^{\theta X_n}]$, $K_n'(\theta)$, and $K_n''(\theta)$ in $O(m^3 \log n)$ time for arbitrary $n$ (up to $n \ge 10^9$) without overflow.
- **Exact binary run-automaton transfer matrices** (`markov_bin_runs_automaton`) for all four RQA modes (`"count_ge"`, `"length_ge"`, `"count_eq"`, `"double_count_ge"`), enabling:
  - $O(l^3 \log n)$ exact finite-$n$ moments (`markov_bin_runs_moments`, `weighted_bin_runs_moments`) for arbitrarily large $n$.
  - Saddle-point / Lugannani–Rice tail $p$-values, Cramér–Legendre large-deviation rate $I_n(x_{\text{obs}})$, exact Chernoff bound $e^{-I_n(x_{\text{obs}})}$, and local limit probability $P(X_n = x_{\text{obs}})$ (`transfer_matrix_saddlepoint_pval`, `markov_bin_runs_saddlepoint_pval`, `weighted_bin_runs_saddlepoint_pval`).
- **Validation criteria:**
  - Automaton moments match exact brute-force enumeration and `Taylor1` BGFs to $< 10^{-10}$ across all 4 modes and $l \ge 1$.
  - Saddle-point $p$-values track exact `pattern_pval` / brute-force tail probabilities across $p \in [10^{-12}, 0.5]$ far more accurately than Gaussian approximations.
  - Sub-millisecond evaluation at $n = 10^6$.

### 1.2 Cyclostationary (Periodic-Markov) Nulls (`AnalyticComb.jl` + `SymbolicInference.jl`)
*Flajolet & Sedgewick: Ch. V.6 (Transfer Matrix Models)*

**Problem solved:** Climate time series (annual/diurnal cycles), physiological rhythms (circadian), and protein-coding DNA (3-bp codon frame) have periodically modulated transition probabilities $\mathbf{P}^{(1)}, \dots, \mathbf{P}^{(P)}$. Homogeneous `:markov` nulls misclassify seasonal persistence as deterministic anomalies.

**Implementation:**
- `estimate_periodic_markov_params(seqs, period; laplace=...)`: estimates phase-specific binary transition parameters $(p_{00}^{(r)}, p_{01}^{(r)}, p_{10}^{(r)}, p_{11}^{(r)})$ for $r = 1, \dots, P$ and exact periodic stationary marginals via the full-cycle monodromy matrix $\mathbf{C} = \prod_{r=1}^P \mathbf{P}^{(r)}$.
- `periodic_transfer_matrix_moments(Ts, marks, n; ...)` and `periodic_transfer_matrix_saddlepoint_pval(...)`: exact finite-$n$ moments and saddle-point tails in $O(P m^3 + m^3 \log(n/P))$ via monodromy-matrix squaring.
- `periodic_markov_bin_runs_moments` and `periodic_markov_bin_runs_saddlepoint_pval`: phase-varying binary run inference for all 4 RQA modes.
- Exposed directly in `rqa_moments_test(...; null_model=:periodic_markov, period=P)`.

### 1.3 Streaming/Sparse RQA & Cross-Diagonal Covariance Calibration (`SymbolicInference.jl`)
*Flajolet & Sedgewick: Ch. IX.12 (Multivariate Limit Laws)*

**Problems solved:**
1. Calling `Matrix(rec_matrix)` in `rqa_interface.jl` allocates $O(N^2)$ dense memory even when `RecurrenceMatrix` is sparse, blocking $N \ge 20{,}000$ daily climate or EEG datasets.
2. Aggregating global variance as `tot_var = sum(var_vec)` assumes adjacent off-diagonals (or adjacent vertical columns) are uncorrelated — inflating global $Z$-scores on autocorrelated red-noise recurrence plots.

**Implementation:**
- **Zero-densification sparse extraction:** Extract diagonal and vertical binary segments directly from `AbstractRecurrenceMatrix` sparse columns (`rowvals` / `nzrange`) without dense conversion, plus a matrix-free streaming entry point `streaming_rqa_moments_test(data, epsilon; ...)` for arbitrarily long series.
- **Cross-window covariance adjustment (`cov_correction`):** Add `cov_correction::Symbol=:none | :bartlett | :auto` in `rqa_moments_test`. Using the empirical lag-to-lag autocorrelation of centered window residuals $r_k = (X_k - \mu_k)/\sigma_k$ with positive-definite Bartlett/Newey–West weights (calibrated against adjacent window persistence), report both `var_indep` and covariance-corrected `var` / `z_score` / `p_value` so global red-noise false positives remain strictly calibrated.
- **Saddle-point integration across tests:** Add `tail_method::Symbol=:auto | :saddlepoint | :gaussian | :exact` to `rqa_moments_test`, `symbolic_word_test`, and `cycle_asymmetry_test` (with exact per-window saddle-point $p$-values, Chernoff bounds, and large-deviation rates).

### 1.4 Markov-Calibrated Recurrence Persistence Diagrams (`src/tda.jl`)
**Problem solved:** Existing `persistence_motifs` and `persistence_barcode` only support i.i.d. `rec_matrix_motifs`, return raw figures without numerical summaries, and fail if diagonals contain `missing` motifs.

**Implementation:**
- `recurrence_persistence_scan(data; rr_range=..., window_range=..., lmin=2, null_model=:markov, metric="determinism", direction=:diagonal, tail_method=:saddlepoint)`: computes the full `(RR × window)` matrix of calibrated $Z$-scores and $p$-values, global $Z(RR)$ curve, and birth/death persistence intervals (`lifespan`, `max_z`, `min_p`) across the recurrence-rate filtration.
- `plot_persistence_landscape(scan; ...)`: 2-panel CairoMakie heatmap + barcode/lifespan visualization.
- Backwards-compatible upgrades to `persistence_motifs` and `persistence_barcode` supporting `null_model`, `method=:motifs | :moments`, and `missing`-safe plotting.

---

## Stage 2: Foundational Methods Paper & JOSS Release

- **Working Title:** *"Surrogate-Free Analytical Hypothesis Testing for Recurrence, Persistence, and Irreversibility via Analytic Combinatorics"*
- **Core Benchmarks:**
  1. **Calibration & False-Positive Control:** AR(1) red noise ($\phi \in [0, 0.95]$), cyclostationary seasonal AR(1), and equilibrium reversible walks — showing `:iid` catastrophe vs. exact `:markov` / `:periodic_markov` + covariance-corrected calibration.
  2. **Tail Accuracy & Speedup vs. Surrogates:** Compare `AnalyticComb.jl` saddle-point $p$-values against $10^4$ IAAFT/block-bootstrap surrogates and exact enumeration across $n \in [50, 10^5]$ (demonstrating $10^3\times\text{–}10^5\times$ speedup and accurate tails past $p = 10^{-15}$).
  3. **Cross-Domain Demonstrations:** (i) Damped structural/gravitational-wave ringdown (`hilbert_unit_cylinder`), (ii) Paleoclimate or seasonal temperature anomaly persistence, (iii) GRCh38 `HOXD13`/`SOX9`/`ZRS` genomic motif & codon-comb analysis.
- **Software Ecosystem:** Register `AnalyticComb.jl` v2.1+ and `SymbolicInference.jl` v2.0 in Julia General, publish Zenodo DOI, submit companion *JOSS* paper.

---

## Stage 3: Flagship Climate & Earth-Systems Research Program

### Track A — Paleoclimate Irreversibility & Tipping-Point Pole Scans *(Fastest high-impact paper)*
- **Datasets:** NGRIP/GISP2 Greenland $\delta^{18}\text{O}$ (120 kyr, 20-yr resolution, NOAA/PANGAEA), CENOGRID benthic $\delta^{18}\text{O}/\delta^{13}\text{C}$ (66 Myr, Westerhold et al. *Science* 2020), EPICA Dome C Antarctic $\delta\text{D}$ & $\text{CO}_2$ (800 kyr).
- **Hypotheses & Methods:**
  1. Measure broken time-reversal symmetry of Dansgaard–Oeschger sawtooth oscillations and glacial/interglacial cycles via `encode_ordinal_symbols` + `cycle_asymmetry_test` (with saddle-point tails).
  2. Test whether pre-tipping slowing down before D-O transitions and the Mid-Pleistocene Transition survives `:markov` calibration via `sliding_pole_scan` and vertical `LAM` (`direction=:vertical`).
  3. Quantify Greenland–Antarctica bipolar seesaw coupling lags via `cross_coincidence_test`.
- **Target venues:** *PNAS*, *Nature Communications*, *Climate of the Past*, *Chaos*.

### Track B — Modern Extreme Persistence, Weather-Regime Circulation & CMIP6 Scorecard
- **Datasets:** ERA5 daily `Z500` & `T2m` anomalies (1940–present, Copernicus CDS), NOAA ERSSTv5 Niño 3.4 / DMI / NAO, RAPID-MOCHA AMOC (26.5°N), IITM All-India Monsoon Rainfall (1871–present), ANA HidroWeb / GRDC Amazon discharge, CMIP6 historical ensembles.
- **Hypotheses & Methods:**
  1. **Heatwave & Blocking Persistence Attribution:** Separate mean warming from dynamical persistence shifts using `null_model=:periodic_markov` (period = 365 days or 12 months) + saddle-point extreme run $p$-values.
  2. **Euro-Atlantic Weather-Regime Irreversibility:** Discretize daily `Z500` into the 4 canonical regimes (`NAO+`, `NAO−`, Scandinavian Blocking, Atlantic Ridge) and test directed circulation flux shifts (1940–1982 vs. 1983–2025) with `cycle_asymmetry_test`.
  3. **ENSO Multimode Beating & Teleconnection Stability:** Apply `hilbert_unit_cylinder` + `rqa_resonance_beating_test` (2-yr vs. 4–5 yr ENSO modes) and sliding `cross_coincidence_test` on ENSO–Monsoon and ENSO–Amazon rainfall.
  4. **CMIP6 Dynamical Benchmark:** Score climate models on Markov-calibrated `DET`/`LAM`, STN irreversibility, and `recurrence_network_motifs` transitivity against ERA5/ERSSTv5.
- **Target venues:** *Geophysical Research Letters*, *npj Climate and Atmospheric Science*, *Journal of Climate*.

---

## Stage 4: `v3.0` Roadmap — Unlocking Flajolet & Sedgewick Ch. V.4–V.5 & VI–IX.11

1. **Lattice Paths & Continued Fractions for Compound Excursions** *(Ch. V.4, Prop. V.3, Theorem V.5, Examples V.8–V.9)*
   - Jacobi/Stieltjes continued-fraction BGFs for discrete-level Markov excursions: exact joint inference on **excursion duration, peak height, and cumulative area** (heatwave degree-days, drought severity, hydrological flood volume, financial drawdowns).
2. **Multi-Pattern Aho–Corasick Automata & Hidden (Gapped) Patterns** *(Ch. V.3 Example V.7 / Prop. V.2; Ch. V.5 Examples V.15–V.16)*
   - Exact Markov moments and saddle-point tails for sets of words (IUPAC TFBS motif families, forbidden Bandt–Pompe ordinal patterns on the ordinal De Bruijn graph) and gapped subsequence motifs (dimeric binding sites, climate precursor chains).
3. **Semi-Markov / Polylogarithmic Renewal Nulls & Pole-Coalescence Criticality** *(Ch. VI.8, VII.2, IX.7, IX.11, Theorem IX.16, Prop. IX.24)*
   - Non-geometric dwell-time OGFs (Weibull, Pareto/polylogarithmic $\text{Li}_\alpha(z)$) and spectral-gap coalescence diagnostics ($\rho_1/|\rho_2| \to 1$) separating exponential/Gaussian regimes from algebraic/Airy/stable critical fluctuations.
4. **Records, Turning Points & Global Entropy-Production Inference** *(Ch. II.4, III.3–III.4, Examples IX.9 & IX.12)*
   - Distribution-free permutation-record BGFs (Stirling cycle law for warming trend attribution), Eulerian run statistics, and exact transfer-matrix moments/saddle-point tails for full-network entropy production $\dot{S} = \sum_{i,j} \pi_i P_{ij}\log(P_{ij}/P_{ji})$.
5. **2D Strip Transfer Matrices & Context-Free / Tree Structures** *(Ch. V.6 Examples V.18–V.20; Ch. VII.3–VII.6, Theorems VII.2 & VII.5)*
   - Width-$w$ strip transfer matrices for gridded spatiotemporal recurrence/blocking patches; algebraic context-free BGFs for RNA secondary structures (*Hox* lncRNAs) and Horton–Strahler branching statistics for river/cascade trees.

---

## Stage 5: Cross-Domain High-Impact Applications

- **Evo-Devo & Comparative Genomics:** Zoonomia 240-mammal + snake/reptile `ZRS` enhancer evolutionary grammar loss (multi-pattern Markov + CpG irreversibility); whole *HoxA–D* TAD boundary & repeat-expansion scans; viral host-adaptation CpG trajectories (SARS-CoV-2 / Influenza).
- **Gravitational Waves & Space Weather:** GWOSC ringdown overtone beating (`rqa_resonance_beating_test` on off-source Markov-calibrated strain) and H1–L1 circular time-slide coincidence (`cross_coincidence_test`); SILSO sunspot / OMNI geomagnetic storm laminar grand minima & cycle asymmetry.
- **Neuroscience & Physiology:** Exact finite-$n$ arrow-of-time tests on Sleep-EDF, PhysioNet Fantasia HRV, and CHB-MIT Scalp EEG (pre-ictal `sliding_pole_scan` pole-gap collapse).
