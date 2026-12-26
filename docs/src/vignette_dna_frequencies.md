```@meta
CurrentModule = SymbolicInference
```

# Vignette: Probing Vertebrate Limb DNA Frequencies with Symbolic Methods

Vertebrate limb morphogenesis transforms a uniform mesenchymal bud into a patterned skeleton through a cascade of **symmetry-breaking switches** integrating 3D chromatin architecture, morphogen gradients, and reaction-diffusion waves:

1. **Bimodal *HoxD* Chromatin Switching (Andrey et al., *Science* 2013):** The *HoxD* cluster sits at the boundary between two flanking Topologically Associating Domains—a telomeric domain (**T-DOM**, containing early proximal enhancers such as CNS 39 and CNS 65 for `Hoxd8–11`) and a centromeric domain (**C-DOM**, containing distal digit enhancers such as Island 3). **`Hoxd13`** is constitutively sequestered in C-DOM (`H3K27me3`-repressed during early outgrowth, then activated in presumptive digits), while central `Hoxd9–11` genes swing from T-DOM to C-DOM. Its N-terminal polyalanine tract (`GCG`/`GCC`/`GCT` repeat; expansions cause type II synpolydactyly) sits inside Exon 1.
2. **SHH Positional Signaling (ZRS Enhancer; McQueen & Towers, *Development* 2020):** Posterior *SHH* expression in the Zone of Polarizing Activity is governed over $\sim 1\text{ Mb}$ by the non-coding **ZRS** cis-regulatory enhancer inside *LMBR1* intron 5, integrating ETS, Hand2, Hox, and Plzf/Gata inputs.
3. **Bmp–Sox9–Wnt Turing Digit Periodicity (Raspopovic et al., *Science* 2014):** Within the distal autopod paddle, **`Sox9`** is not merely a downstream chondrogenic marker—it forms an active three-node Turing reaction-diffusion network with **BMP** (`Bmp2`) and **WNT** ($\beta$-catenin) in which `Sox9` oscillates **out-of-phase** with both `Bmp2` and `Wnt`:
   $$\frac{\partial\,\text{sox9}}{\partial t} = \alpha_{\text{sox9}} + k_2\,\text{bmp} - k_3\,\text{wnt} - \text{sox9}^3, \qquad \frac{\partial\,\text{bmp}}{\partial t} = \alpha_{\text{bmp}} - k_4\,\text{sox9} - k_5\,\text{bmp} + d_b \nabla^2 \text{bmp}, \qquad \frac{\partial\,\text{wnt}}{\partial t} = \alpha_{\text{wnt}} - k_7\,\text{sox9} - k_9\,\text{wnt} + d_w \nabla^2 \text{wnt}$$
   Crucially, distal **`Hoxd13`** and apical **FGF** gradients jointly modulate the coupling parameters $k_4$ and $k_7$ to steer the tissue into the Turing instability window and tune the spatial digit wavelength.

Rather than encoding a pixel-by-pixel blueprint, the genomic DNA underlying these switches operates across multiple spatial and compositional **frequency scales** simultaneously:
- **1-bp / Dinucleotide stacking & CpG asymmetry:** Local base persistence and methylation-driven CpG deamination break base-transition symmetry.
- **3–6 bp cis-regulatory & homopolymer motifs:** Transcription-factor binding words and low-complexity tracts whose variance depends strongly on self-overlap (Guibas–Odlyzko autocorrelation) and dinucleotide stickiness.
- **3-bp ($f = 1/3\text{ bp}^{-1}$) codon periodicity:** Protein-coding exons carry an unmistakable period-3 oscillation from unequal codon-position usage, whereas non-coding enhancers and introns do not.
- **Kilobase compositional domains:** CpG islands, trinucleotide repeats (such as the *HOXD13* polyalanine tract), and AT-rich introns create slow spatial shifts in recurrence persistence and dominant generating-function poles.

In this vignette, we analyze **four real human (GRCh38) genomic sequences** from the vertebrate limb circuit (stored in `docs/src/assets/data/`, retrieved from Ensembl):

| Sequence | Locus / Transcript (GRCh38) | Length (bp) | GC Fraction | Biological Role in Limb Patterning |
| :--- | :--- | :---: | :---: | :--- |
| **`HOXD13` Gene** | `ENSG00000128714` (`chr2:176092690–176096240`) | 3,551 | `0.483` | 5′ *HoxD* transcription factor; spans 5′ UTR, Exon 1 (poly-Ala repeat), Intron 1, Exon 2 (homeodomain), 3′ UTR |
| **`HOXD13` CDS** | `ENST00000392539` (canonical coding) | 1,032 | `0.635` | Coding sequence modulating *Gli3*/*Sox9* enhancers and Turing digit wavelength |
| **`SOX9` CDS** | `ENST00000245479` (canonical coding) | 1,530 | `0.678` | Core chondrogenic readout of the BMP–Sox9–Wnt Turing reaction-diffusion network |
| **`SHH` ZRS Enhancer** | `LOC105804841` (`chr7:156790708–156793079`) | 2,372 | `0.361` | Non-coding cis-regulatory enhancer in *LMBR1* intron 5 driving posterior *SHH* expression |

---

## 1. Loading the Real GRCh38 Sequences

```julia
using SymbolicInference, AnalyticComb, RecurrenceAnalysis, Statistics

function read_fasta(path::AbstractString)
    lines = readlines(path)
    return uppercase(join([strip(l) for l in lines if !startswith(l, ">")]))
end

function dna_to_ints(seq::AbstractString)
    mapping = Dict('A' => 1, 'C' => 2, 'G' => 3, 'T' => 4)
    return [mapping[c] for c in seq if haskey(mapping, c)]
end

data_dir = joinpath(@__DIR__, "assets", "data")
syms_hox_gene = dna_to_ints(read_fasta(joinpath(data_dir, "hoxd13_gene_grch38.fasta")))
syms_hox_cds  = dna_to_ints(read_fasta(joinpath(data_dir, "hoxd13_cds_grch38.fasta")))
syms_sox9_cds = dna_to_ints(read_fasta(joinpath(data_dir, "sox9_cds_grch38.fasta")))
syms_zrs      = dna_to_ints(read_fasta(joinpath(data_dir, "zrs_enhancer_grch38.fasta")))
```

---

## 2. Motif Frequencies, Self-Overlap & Markov Calibration (`symbolic_word_test`)

When scanning genomic enhancers and coding regions for short words (`AAAA`, `GCC`, `ACGT`), an **i.i.d.** null (`null_model=:iid`) accounts for base frequencies and Guibas–Odlyzko self-overlap (`autocorrelation_poly`), but ignores **dinucleotide transition stickiness**. Conditioning on the empirical $4 \times 4$ Markov matrix (`null_model=:markov`, solved via `AnalyticComb.transfer_matrix_moments`) separates true motif enrichment from nearest-neighbor stacking:

```julia
# Compare i.i.d. vs. 1st-order Markov nulls in the SHH ZRS limb enhancer (2,372 bp)
for (name, pat) in [("AAAA", [1,1,1,1]), ("GCC", [3,2,2]), ("ACGT", [1,2,3,4])]
    w_iid = symbolic_word_test(syms_zrs, pat; alphabet_size=4, null_model=:iid)
    w_mkv = symbolic_word_test(syms_zrs, pat; alphabet_size=4, null_model=:markov)
    println(name, " | obs=", Int(w_iid.observed),
            " | IID exp=", round(w_iid.expected; digits=2), " Z=", round(w_iid.z_score; digits=2),
            " | MKV exp=", round(w_mkv.expected; digits=2), " Z=", round(w_mkv.z_score; digits=2))
end
# AAAA | obs=64 | IID exp=33.18 Z=3.87 (p=4.94e-4) | MKV exp=49.29 Z=1.45 (p=0.0729)
# GCC  | obs=24 | IID exp=14.81 Z=2.43 (p=0.0155)  | MKV exp=20.06 Z=0.91 (p=0.183)
# ACGT | obs=1  | IID exp=7.81  Z=-2.46            | MKV exp=1.15  Z=-0.14 (p=0.555)

# Contrast with SOX9 CDS (1,530 bp), where CpG-bearing ACGT stays enriched under Markov:
w_sox_acgt = symbolic_word_test(syms_sox9_cds, [1,2,3,4]; alphabet_size=4, null_model=:markov)
# observed = 6, expected = 2.55, z_score = 2.18, p_value = 0.0147
```

**Interpretation of Results:**
- In the AT-rich `ZRS` enhancer, `AAAA` appears $64$ times (`IID` expected $33.18$, $Z = +3.87$, $p = 4.94 \times 10^{-4}$), and `GCC` appears $24$ times (`IID` expected $14.81$, $Z = +2.43$). Both are **false positives** of the i.i.d. baseline: once A-stacking ($P(A \mid A) = 0.393$) and dinucleotide transitions are modeled via `null_model=:markov`, both fall within the null range ($Z = +1.45$ and $Z = +0.91$).
- Conversely, `ACGT` appears only once in `ZRS` (`IID` expects $7.81$), which `null_model=:markov` predicts almost exactly (`expected = 1.15`, $Z = -0.14$) because vertebrate CpG methylation/deamination suppresses `C -> G` transitions ($P(G \mid C) = 0.037$). In the CpG-preserving `SOX9` coding sequence, `ACGT` remains significantly over-represented ($Z = +2.18, p = 0.0147$).

---

## 3. Dinucleotide Transition Networks & CpG-Deamination Irreversibility (`cycle_asymmetry_test`)

Mapping $\{\text{A}=1, \text{C}=2, \text{G}=3, \text{T}=4\}$ into a Symbolic Transition Network (`symbolic_transition_network`) reveals whether forward and reverse base-transition cycles obey detailed balance ($P_{ij} = P_{ji}$) or exhibit directional evolutionary flux:

```julia
stn_zrs = symbolic_transition_network(syms_zrs; m=4, lag=1)
# entropy_rate = 1.3162 nats/step, topological_entropy = 1.3863 nats/step
# P(C -> G) = 0.037 vs. P(C -> A) = 0.412, P(C -> T) = 0.322

asy_zrs      = cycle_asymmetry_test(syms_zrs, [1, 2, 3, 4])      # A -> C -> G -> T -> A
asy_hox_gene = cycle_asymmetry_test(syms_hox_gene, [1, 2, 3, 4])
asy_sox9_cds = cycle_asymmetry_test(syms_sox9_cds, [1, 2, 3, 4])
asy_hox_cds  = cycle_asymmetry_test(syms_hox_cds, [1, 2, 3, 4])

# ZRS Enhancer : fwd=428, rev=624, net_flux=-196, Z_flux=-6.36, p=1.99e-10
# HOXD13 Gene  : fwd=664, rev=906, net_flux=-242, Z_flux=-6.12, p=9.59e-10
# SOX9 CDS     : fwd=324, rev=426, net_flux=-102, Z_flux=-4.14, p=3.41e-5
# HOXD13 CDS   : fwd=229, rev=271, net_flux=-42,  Z_flux=-1.98, p=0.048
```

**Interpretation of Results:**
Across every vertebrate limb sequence tested, the directed cycle `A -> C -> G -> T -> A` is strongly outcompeted by its reverse `A -> T -> G -> C -> A` ($Z_{\text{flux}} = -6.36$ in `ZRS`, $p = 1.99 \times 10^{-10}$). Physically, methylated cytosines at `CpG` dinucleotides undergo spontaneous hydrolytic deamination (`5mCpG -> TpG / CpA`), creating an evolutionary bottleneck at the `C -> G` step ($0.037$ in `ZRS`) while enriching `C -> A`, `T -> G`, and `G -> C` transitions. `cycle_asymmetry_test` detects this broken detailed balance directly from the symbolic sequence.

---

## 4. Probing the 3-bp Codon Frequency ($f = 1/3\text{ bp}^{-1}$) via Voss RQA (`rqa_moments_test`)

How can recurrence analysis probe **spatial DNA frequencies** without imposing bandpass filters? Represent the DNA sequence as a 4D binary **Voss indicator matrix** $\mathbf{v}_t \in \{0,1\}^4$ ($\mathbf{v}_t = \mathbf{e}_b$ for base $b \in \{\text{A},\text{C},\text{G},\text{T}\}$). An exact-match recurrence matrix ($\epsilon = 0.1$) records $R_{i,j} = 1$ whenever positions $i$ and $j$ share the same nucleotide, and a diagonal run of length $\ge 2$ at lag $k$ marks an exact matching dinucleotide or longer $m$-mer separated by $k$ base pairs:

```julia
function voss_matrix(syms::Vector{Int})
    v = zeros(Float64, length(syms), 4)
    for i in eachindex(syms)
        v[i, syms[i]] = 1.0
    end
    return v
end

lags = collect(1:15)
rqa_sox9 = rqa_moments_test(RecurrenceMatrix(StateSpaceSet(voss_matrix(syms_sox9_cds)), 0.1);
                            lmin=2, window_range=lags, null_model=:markov)
rqa_hox  = rqa_moments_test(RecurrenceMatrix(StateSpaceSet(voss_matrix(syms_hox_cds)), 0.1);
                            lmin=2, window_range=lags, null_model=:markov)
rqa_zrs  = rqa_moments_test(RecurrenceMatrix(StateSpaceSet(voss_matrix(syms_zrs)), 0.1);
                            lmin=2, window_range=lags, null_model=:markov)

# Markov Z-scores across lags k = 1..15:
# SOX9_cds:     [-2.59, -1.22, +2.83, -2.80, -3.45, +3.60, -1.33, -2.12, +5.75, -0.97, -0.83, +4.88, -1.80, -4.15, +4.01]
# HOXD13_cds:   [-2.63, -2.09, +3.29, -2.43, -3.07, +4.50, -0.87, -1.86, +1.10, -1.67, -0.54, +3.80, -1.23, -3.30, +2.82]
# ZRS_enhancer: [+3.89, +0.32, -1.76, -1.12, +0.30, +0.34, -0.36, -1.02, -0.43, +0.48, +0.65, -1.51, +0.07, -1.11, -1.30]
```

And across the full `HOXD13` genomic locus (`3,551 bp`), sliding a 210-bp window (step 40 bp) pairs `AnalyticComb.markov_dominant_pole` on binary GC tracts (`1` = G/C, `0` = A/T) with the local 3-bp Voss SNR:

```julia
gc_gene = [s in (2, 3) ? 1 : 0 for s in syms_hox_gene]
# Across HOXD13 Exon 1 (5' CpG island & poly-Ala repeat, pos 202..982):
#   min pole_gap (1/p11 - 1) = 0.238 at pos 305.5; max 3-bp Voss SNR = 61.54 at pos 465.5
# Across Intron 1 (pos 983..1790) and 3' UTR (pos 2042..3255):
#   pole_gap rises to 1.3–3.2 and 3-bp Voss SNR drops to background noise
```

![Probing Real Vertebrate Limb DNA Frequencies](assets/vignette_dna_frequencies.png)

**Interpretation of Figure Panels:**
- **Panel A (Symbolic Codon Comb):** Under `null_model=:markov` over lags $k = 1 \dots 15$, both coding sequences (`SOX9` and `HOXD13`) exhibit a crisp **period-3 harmonic comb** at $k \in \{3, 6, 9, 12, 15\}$ (peaking at $Z = +5.75$ for `SOX9` at lag 9 and $Z = +4.50$ for `HOXD13` at lag 6), while every non-3-multiple lag drops below zero. In contrast, the non-coding `ZRS` enhancer shows zero codon comb (only lag $k=1$ reaches $Z = +3.89$ from local homopolymer/stacking tracts; under `:iid`, nearly all lags were falsely inflated).
- **Panel B (Voss Fourier Spectrum):** In the frequency domain, `SOX9` ($S(1/3) = 157.3$) and `HOXD13` ($S(1/3) = 48.9$) show razor-sharp peaks at $f = 1/3\text{ cycles/bp}$, whereas `ZRS` remains flat ($S(1/3) = 7.4$). Panel A recovers the exact symbolic time-domain counterpart of this spectral line.
- **Panel C (`HOXD13` Locus Scan):** Sliding `markov_dominant_pole` across the 3.55 kb `HOXD13` locus reveals how the dominant singularity gap $z_0 - 1 = 1/p_{11} - 1$ collapses (`0.238`) across the GC-rich Exon 1 CpG island and polyalanine repeat (`GCG`/`GCC`/`GCT`, where 3-bp Voss SNR peaks at `61.54`), expands (`1.3–2.4`) in Intron 1 as 3-bp coding power disappears, dips again at the Exon 2 homeodomain (`pos 1791–2041`), and climbs to `> 3.0` in the AT-rich 3′ UTR.
- **Panel D (`ZRS` Dinucleotides & Cycle Flux):** The $4 \times 4$ Markov matrix of the `ZRS` enhancer highlights the `C -> G` CpG-depletion trough (`0.037`, red box) driving the $Z_{\text{flux}} = -6.36$ ($p = 2.0 \times 10^{-10}$) directional asymmetry around `A -> C -> G -> T -> A`.

*(The full asset-generation script is available in `docs/generate_dna_vignette.jl`.)*
