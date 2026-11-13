# SymbolicInference

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://fargolo.github.io/SymbolicInference.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://fargolo.github.io/SymbolicInference.jl/dev/)
[![Build Status](https://github.com/fargolo/SymbolicInference.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/fargolo/SymbolicInference.jl/actions/workflows/CI.yml?query=branch%3Amain)

Probability-based inferences based on the symbolic method.  

This software implements algorithms that leverage analytic combinatorics to make inference about different types of objects. [See AnalyticComb.jl](https://fargolo.github.io/AnalyticComb.jl/dev/)  

## Time-series  

### Chaotic, non-linear systems and recurrence analysis  

See the [white-paper](https://osf.io/preprints/osf/3ws85) and its [repo](https://github.com/fargolo/paper-vignettes/)

The recurrence of states, in the meaning that states are again arbitrarily close after some time of divergence, is a fundamental property of deterministic dynamical systems and is typical for nonlinear or chaotic systems.  

Poincaré discussed this property in 1890 and it was later proved by Constantin Carathéodory (see Poincaré recurrence theorem). Further on, several techniques address recurrences in dynamical systems for inference.  

Recurrence plots (RPs) were creature to capture such patterns and several parameters that characterize the underlying time-series can be obtained with recurrence quantification analysis (RQA).  

Since each pair of states is mapped into a binary value ('close enough',1, or 'not close enough',0), making probabilistic inference with symbolic methods is straightforward.  

The procedure in `rec_matrix_motifs()` iterates over [recurrence matrices](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/recurrenceanalysis/stable/) diagonals and checks for repeated motifs. Specifically, whether the size of the longest consecutive sequence in each off-diagonal is unexpectedly large. This may hint at underlying patterns, such as autocorrelations and periodic components.  

![](https://raw.githubusercontent.com/fargolo/paper-vignettes/master/outputs/anim3_fps15.gif)  
![](https://raw.githubusercontent.com/fargolo/paper-vignettes/master/outputs/screen_peaks.png)  

### Analytical Hypothesis Testing for RQA Metrics via Marked BGFs

Using marked Bivariate Generating Functions from `AnalyticComb.jl` (`weighted_bin_runs_moments`), `rqa_moments_test` and `plot_rqa_moments` provide exact analytical means, variances, standardized $Z$-scores, and $p$-values for RQA diagonal statistics (**Determinism ($DET$)**, motif counts, and line-length histograms) without surrogate shuffling:

```julia
using RecurrenceAnalysis, SymbolicInference

rm = RecurrenceMatrix(noisy_sin, 0.35; fixedrate=true)
res = rqa_moments_test(rm; lmin=3, window_range=collect(1:30), metric="determinism")
fig = plot_rqa_moments(res; title_prefix="Noisy Sine Wave (DET points, lmin=3)")
```

![Noisy Sine Wave RQA Moments Test](docs/src/assets/rqa_moments_noisy_sin.png)
![White Noise RQA Moments Test](docs/src/assets/rqa_moments_white_noise.png)

See the [full RQA Moments Vignette](docs/src/vignette_moments.md) for details.

### Colored-Noise Calibration, Hilbert Unit Cylinder & Dynamical Transitions

Real oscillatory signals often suffer from autocorrelation false positives, exponential envelope decay, and non-stationary regime shifts. `SymbolicInference.jl` provides:

- **1st-order Markov RQA Nulls & Vertical Laminarity (`LAM`):** `rqa_moments_test(...; null_model=:markov, direction=:vertical)` calibrates run statistics to empirical transition persistence `(p00, p01, p10, p11)` instead of i.i.d. Bernoulli trials.
- **Damping-Invariant Phase Embedding & Discretization:** `compute_quarter_period_delay`, `hilbert_unit_cylinder`, `encode_quadrant_symbols`, `encode_ordinal_symbols`, `extract_phase_runs`, and exact motif testing (`symbolic_word_test`).
- **Multimode Beating, Coupled Coincidence & Pole Scans:** `rqa_resonance_beating_test`, time-slide calibrated `cross_coincidence_test`, and `sliding_pole_scan` tracking generating-function singularities along non-stationary trajectories.

![AR(1) Markov Calibration and Hilbert Unit-Cylinder RP](docs/src/assets/vignette_markov_hilbert.png)
![Sliding Pole Scan Across Dynamical Lock-In](docs/src/assets/vignette_pole_scan_beating.png)

See the [Dynamical Systems & Pole Scans Vignette](docs/src/vignette_dynamical_systems.md) for full code and interpretation.

## Graphs  

Symbolic trajectories and recurrence matrices form natural directed and undirected graphs analyzed with `AnalyticComb.jl` transfer-matrix generating functions:

- **Symbolic Transition Networks (STNs):** `symbolic_transition_network` builds transition counts, stationary distribution, entropy rate, reciprocal dynamical zeta polynomial $\det(\mathbf{I} - z\mathbf{P})$, and topological entropy.
- **Time-Reversal Irreversibility:** `cycle_asymmetry_test` evaluates exact analytical `AnalyticComb.transfer_matrix_moments` Z-scores of net cycle flux against a detailed-balance symmetrized Markov chain $\mathbf{P}_{\text{rev}}$.
- **Recurrence Network Motifs:** `recurrence_network_motifs` extracts closed walks $\text{Tr}(\mathbf{A}^2), \text{Tr}(\mathbf{A}^3), \text{Tr}(\mathbf{A}^4)$, triangles & global transitivity vs. Erdős–Rényi baselines, topological entropy, and `random_mapping_moments` state-space attractor baselines.

![Symbolic Transition Networks and Recurrence Network Transitivity](docs/src/assets/vignette_graphs_stn.png)

See the [Graphs & Symbolic Transition Networks Vignette](docs/src/vignette_graphs_networks.md) for worked examples.

## Genomics  
