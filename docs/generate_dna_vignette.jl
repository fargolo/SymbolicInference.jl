using Pkg
Pkg.activate("/home/boitata/repos/SymbolicInference.jl")

using SymbolicInference
using AnalyticComb
using RecurrenceAnalysis
using CairoMakie
using Statistics
using LinearAlgebra

function read_fasta(path::AbstractString)
    lines = readlines(path)
    return uppercase(join([strip(l) for l in lines if !startswith(l, ">")]))
end

function dna_to_ints(seq::AbstractString)
    mapping = Dict('A' => 1, 'C' => 2, 'G' => 3, 'T' => 4)
    return [mapping[c] for c in seq if haskey(mapping, c)]
end

function voss_matrix(syms::Vector{Int})
    v = zeros(Float64, length(syms), 4)
    for i in eachindex(syms)
        v[i, syms[i]] = 1.0
    end
    return v
end

function voss_spectrum(syms::Vector{Int})
    v = voss_matrix(syms)
    n = size(v, 1)
    t = collect(0:(n - 1))
    # Include exact DFT bins k/n up to Nyquist (0.5) so f = 1/3 is hit cleanly
    ks = 2:floor(Int, n / 2)
    freqs = ks ./ n
    power = zeros(Float64, length(freqs))
    denom = sum(var(v[:, b]) for b in 1:4) * n / 4
    for (fi, f) in enumerate(freqs)
        s = 0.0
        for b in 1:4
            x = v[:, b] .- mean(v[:, b])
            re = sum(x .* cos.(2π * f .* t))
            im = sum(x .* sin.(2π * f .* t))
            s += re^2 + im^2
        end
        power[fi] = s / denom
    end
    return freqs, power
end

data_dir = joinpath(@__DIR__, "src", "assets", "data")
assets_dir = joinpath(@__DIR__, "src", "assets")

hoxd13_gene = read_fasta(joinpath(data_dir, "hoxd13_gene_grch38.fasta"))
hoxd13_cds  = read_fasta(joinpath(data_dir, "hoxd13_cds_grch38.fasta"))
sox9_cds    = read_fasta(joinpath(data_dir, "sox9_cds_grch38.fasta"))
zrs_enh     = read_fasta(joinpath(data_dir, "zrs_enhancer_grch38.fasta"))

syms_hox_gene = dna_to_ints(hoxd13_gene)
syms_hox_cds  = dna_to_ints(hoxd13_cds)
syms_sox9_cds = dna_to_ints(sox9_cds)
syms_zrs      = dna_to_ints(zrs_enh)

# 1. Motif enrichment (IID vs Markov)
println("=== Motif Tests (ZRS Enhancer & SOX9 CDS) ===")
for (label, syms) in [("ZRS", syms_zrs), ("HOXD13_CDS", syms_hox_cds), ("SOX9_CDS", syms_sox9_cds)]
    for (mname, pat) in [("AAAA", [1,1,1,1]), ("ACGT", [1,2,3,4]), ("GCC", [3,2,2])]
        wi = symbolic_word_test(syms, pat; alphabet_size=4, null_model=:iid)
        wm = symbolic_word_test(syms, pat; alphabet_size=4, null_model=:markov)
        println("$label | $mname: obs=$(Int(wi.observed)), IID exp=$(round(wi.expected,digits=2)) Z=$(round(wi.z_score,digits=2)) p=$(round(wi.p_value,sigdigits=3)) | MKV exp=$(round(wm.expected,digits=2)) Z=$(round(wm.z_score,digits=2)) p=$(round(wm.p_value,sigdigits=3))")
    end
end

# 2. 1-mer Voss RQA across lags 1..15
lags = collect(1:15)
rqa_hox  = rqa_moments_test(RecurrenceMatrix(StateSpaceSet(voss_matrix(syms_hox_cds)), 0.1); lmin=2, window_range=lags, null_model=:markov)
rqa_sox9 = rqa_moments_test(RecurrenceMatrix(StateSpaceSet(voss_matrix(syms_sox9_cds)), 0.1); lmin=2, window_range=lags, null_model=:markov)
rqa_zrs  = rqa_moments_test(RecurrenceMatrix(StateSpaceSet(voss_matrix(syms_zrs)), 0.1); lmin=2, window_range=lags, null_model=:markov)
rqa_zrs_iid = rqa_moments_test(RecurrenceMatrix(StateSpaceSet(voss_matrix(syms_zrs)), 0.1); lmin=2, window_range=lags, null_model=:iid)

println("\n=== RQA Z_mkv Lags 1..15 ===")
println("HOXD13_cds: ", round.(rqa_hox["ZScores"]; digits=2))
println("SOX9_cds:   ", round.(rqa_sox9["ZScores"]; digits=2))
println("ZRS_enh(MKV): ", round.(rqa_zrs["ZScores"]; digits=2))
println("ZRS_enh(IID): ", round.(rqa_zrs_iid["ZScores"]; digits=2))

# 3. Voss spectra
freqs_hox, pwr_hox   = voss_spectrum(syms_hox_cds)
freqs_sox, pwr_sox   = voss_spectrum(syms_sox9_cds)
freqs_zrs, pwr_zrs   = voss_spectrum(syms_zrs)

# 4. Sliding scan across HOXD13_gene (window=210, step=40)
win = 210
step = 40
centers = Float64[]
pole_gaps = Float64[]
snr3_vals = Float64[]
rqa3_vals = Float64[]

gc_gene = [s in (2, 3) ? 1 : 0 for s in syms_hox_gene]
v_gene = voss_matrix(syms_hox_gene)

for i in 1:step:(length(syms_hox_gene) - win + 1)
    idx = i:(i + win - 1)
    push!(centers, i + (win - 1) / 2)

    mp = estimate_markov_params(gc_gene[idx]; laplace=0.5)
    pole = markov_dominant_pole(mp.p00, mp.p01, mp.p10, mp.p11, 4)
    push!(pole_gaps, pole.persistence_gap)

    # 3-bp Voss SNR
    vw = v_gene[idx, :]
    t = 0:(win - 1)
    num = 0.0
    den = 0.0
    for b in 1:4
        x = vw[:, b] .- mean(vw[:, b])
        re = sum(x .* cos.(2π .* t ./ 3))
        im = sum(x .* sin.(2π .* t ./ 3))
        num += re^2 + im^2
        den += var(x) * win / 4
    end
    push!(snr3_vals, num / den)

    # 3-bp harmonic RQA contrast: mean Z_mkv at [3,6,9,12] using 1..12 background
    rm_w = RecurrenceMatrix(StateSpaceSet(vw), 0.1)
    rw = rqa_moments_test(rm_w; lmin=2, window_range=collect(1:12), null_model=:markov)
    push!(rqa3_vals, mean(rw["ZScores"][[3, 6, 9, 12]]))
end

println("\n=== HOXD13 Sliding Scan Summary ===")
println("Min pole gap (Exon1 CpG/Poly-Ala): ", round(minimum(pole_gaps); digits=3), " at pos ", centers[argmin(pole_gaps)])
println("Max SNR3 (Exon1 Poly-Ala/CDS): ", round(maximum(snr3_vals); digits=2), " at pos ", centers[argmax(snr3_vals)])

# 5. Dinucleotide networks & cycle asymmetry
stn_zrs = symbolic_transition_network(syms_zrs; m=4, lag=1)
asy_names = ["ZRS Enhancer", "HOXD13 Gene", "SOX9 CDS", "HOXD13 CDS"]
asy_objs = [
    cycle_asymmetry_test(syms_zrs, [1,2,3,4]),
    cycle_asymmetry_test(syms_hox_gene, [1,2,3,4]),
    cycle_asymmetry_test(syms_sox9_cds, [1,2,3,4]),
    cycle_asymmetry_test(syms_hox_cds, [1,2,3,4]),
]

# 6. Build 2x2 CairoMakie figure
fig = Figure(size=(1280, 900), fontsize=13)

# Panel A: 1-mer Voss RQA Markov Z-scores across lags 1..15
ax1 = Axis(
    fig[1, 1];
    title="A. Symbolic Codon Comb: 1-mer Voss RQA (Markov Null)",
    xlabel="Diagonal Lag k (bp)",
    ylabel="Markov RQA Z-score (lmin = 2)",
    xticks=1:15,
    limits=(0.5, 15.5, -4.8, 8.2)
)
band!(ax1, [0.5, 15.5], [-1.96, -1.96], [1.96, 1.96]; color=(:gray, 0.15))
hlines!(ax1, [0.0]; color=:gray, linestyle=:dash, linewidth=1)
for k in [3, 6, 9, 12, 15]
    vlines!(ax1, [k]; color=(:steelblue, 0.25), linestyle=:dot, linewidth=1.2)
end
lines!(ax1, lags, rqa_sox9["ZScores"]; color=:navy, linewidth=2.4, label="SOX9 CDS (1,530 bp)")
scatter!(ax1, lags, rqa_sox9["ZScores"]; color=:navy, markersize=7)
lines!(ax1, lags, rqa_hox["ZScores"]; color=:teal, linewidth=2.4, label="HOXD13 CDS (1,032 bp)")
scatter!(ax1, lags, rqa_hox["ZScores"]; color=:teal, markersize=7)
lines!(ax1, lags, rqa_zrs["ZScores"]; color=:coral, linewidth=2.2, label="SHH ZRS Enhancer (2,372 bp)")
scatter!(ax1, lags, rqa_zrs["ZScores"]; color=:coral, markersize=7)
axislegend(ax1; position=:ct, orientation=:horizontal, framevisible=true, labelsize=10)

# Panel B: Normalized Voss Power Spectrum
ax2 = Axis(
    fig[1, 2];
    title="B. Normalized Voss Spectrum (3-bp Codon Frequency f = 1/3)",
    xlabel="Spatial Frequency f (cycles / bp)",
    ylabel="Normalized Voss Power S(f)",
    limits=(0.0, 0.5, 0.0, nothing)
)
s13_sox = round(pwr_sox[argmin(abs.(freqs_sox .- 1/3))]; digits=1)
s13_hox = round(pwr_hox[argmin(abs.(freqs_hox .- 1/3))]; digits=1)
s13_zrs = round(pwr_zrs[argmin(abs.(freqs_zrs .- 1/3))]; digits=1)
vlines!(ax2, [1/3]; color=:black, linestyle=:dash, linewidth=1.2, label="f = 1/3 bp⁻¹")
lines!(ax2, freqs_zrs, pwr_zrs; color=(:coral, 0.85), linewidth=1.5, label="ZRS Enhancer (S(1/3)=$(s13_zrs))")
lines!(ax2, freqs_hox, pwr_hox; color=:teal, linewidth=1.9, label="HOXD13 CDS (S(1/3)=$(s13_hox))")
lines!(ax2, freqs_sox, pwr_sox; color=:navy, linewidth=1.9, label="SOX9 CDS (S(1/3)=$(s13_sox))")
axislegend(ax2; position=:lt, framevisible=true, labelsize=10)
println("S(1/3): SOX9=", s13_sox, ", HOXD13=", s13_hox, ", ZRS=", s13_zrs)

# Panel C: Sliding Scan across HOXD13 Gene (3,551 bp)
ax3 = Axis(
    fig[2, 1];
    title="C. HOXD13 Locus Scan: GC Pole Gap vs. 3-bp Codon Periodicity",
    xlabel="Genomic Position along GRCh38 HOXD13 (bp)",
    ylabel="Markov GC Pole Gap (1/p₁₁ - 1)",
    limits=(1, 3551, 0, 4.15)
)
# Shaded genomic annotations: Exon1 CDS (202..982), Intron1 (983..1790), Exon2 CDS (1791..2041)
vspan!(ax3, 202, 982; color=(:teal, 0.10))
vspan!(ax3, 983, 1790; color=(:gray, 0.08))
vspan!(ax3, 1791, 2041; color=(:teal, 0.14))
text!(ax3, 590, 4.02; text="Exon 1 CDS\n(Poly-Ala)", align=(:center, :top), fontsize=10, color=:teal)
text!(ax3, 1385, 4.02; text="Intron 1", align=(:center, :top), fontsize=10, color=:gray35)
text!(ax3, 1916, 4.02; text="Exon 2\n(HD)", align=(:center, :top), fontsize=10, color=:teal)
text!(ax3, 2340, 4.02; text="3' UTR", align=(:center, :top), fontsize=10, color=:gray35)

l_gap = lines!(ax3, centers, pole_gaps; color=:crimson, linewidth=2.4)
ax3_r = Axis(
    fig[2, 1];
    yaxisposition=:right,
    ylabel="3-bp Voss SNR (210-bp window)",
    limits=(1, 3551, 0, 78),
    xticksvisible=false, xticklabelsvisible=false,
    xgridvisible=false, ygridvisible=false
)
hidespines!(ax3_r, :l, :t, :b)
l_snr = lines!(ax3_r, centers, snr3_vals; color=:navy, linewidth=2.2)
axislegend(ax3, [l_gap, l_snr], ["GC Pole Gap (left)", "3-bp Voss SNR (right)"]; position=:rt, framevisible=true, labelsize=10)

# Panel D: ZRS Dinucleotide Matrix + Cycle Asymmetry Z_flux
ax4 = Axis(
    fig[2, 2];
    title="D. ZRS Dinucleotides (ACGT Cycle Z = -6.36, p = 2.0e-10)",
    xlabel="Next Base (j)",
    ylabel="Current Base (i)",
    xticks=(1:4, ["A", "C", "G", "T"]),
    yticks=(1:4, ["A", "C", "G", "T"]),
    yreversed=true
)
hm = heatmap!(ax4, 1:4, 1:4, stn_zrs.P'; colormap=:Blues, colorrange=(0.0, 0.45))
for i in 1:4, j in 1:4
    val = stn_zrs.P[i, j]
    txtcol = val > 0.25 ? :white : :black
    lbl = lpad(string(round(val; digits=3)), 5)
    lbl_fmt = (i == 2 && j == 3) ? "$(round(val; digits=3))\n(CpG)" : "$(round(val; digits=3))"
    # Pad trailing zeros to 3 decimals
    s_val = string(round(Int, val * 1000))
    while length(s_val) < 4
        s_val = "0" * s_val
    end
    s_fmt = "0." * s_val[end-2:end]
    if i == 2 && j == 3
        s_fmt *= "\n(CpG)"
    end
    text!(ax4, j, i; text=s_fmt, align=(:center, :center), color=txtcol, fontsize=12)
end
# Annotate CpG suppression cell C(2)->G(3)
poly!(ax4, Point2f[(2.5, 1.5), (3.5, 1.5), (3.5, 2.5), (2.5, 2.5)]; color=(:transparent), strokecolor=:red, strokewidth=2.5)
Colorbar(fig[2, 2], hm; tellwidth=false, width=12, halign=:right, ticklabelsize=10)

# Add informative subtitle/supertitle
Label(fig[0, :], "Probing Real Vertebrate Limb DNA Frequencies with AnalyticComb.jl & SymbolicInference.jl (GRCh38)"; fontsize=16, font=:bold)

out_png = joinpath(assets_dir, "vignette_dna_frequencies.png")
save(out_png, fig; px_per_unit=2)
println("\nSaved figure to: ", out_png)
