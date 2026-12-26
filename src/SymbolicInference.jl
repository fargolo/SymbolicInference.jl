module SymbolicInference

using StatsBase
using RecurrenceAnalysis
using AnalyticComb
using Distributions
using LinearAlgebra
using Random
using SparseArrays

using Colors
using CairoMakie


include("rqa_interface.jl")
include("explore.jl")
include("tda.jl")
include("symbolic_encoding.jl")
include("dynamical_tests.jl")
include("graphs.jl")


export rec_matrix_probs, rec_matrix_motifs, rqa_moments_test, streaming_rqa_moments_test, plot_rqa_moments,
        extract_recurrences, plot_motifs, 
        extract_recurrences_cross , plot_motifs_cross ,
        extract_recurrences_joint , plot_motifs_joint ,
        persistence_motifs, persistence_barcode,
        recurrence_persistence_scan, plot_persistence_landscape,
        compute_quarter_period_delay, hilbert_unit_cylinder,
        encode_quadrant_symbols, encode_ordinal_symbols,
        extract_phase_runs, symbolic_word_test,
        rqa_resonance_beating_test, cross_coincidence_test, sliding_pole_scan,
        symbolic_transition_network, cycle_asymmetry_test, recurrence_network_motifs
        

end
