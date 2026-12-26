using SymbolicInference
using Documenter

DocMeta.setdocmeta!(SymbolicInference, :DocTestSetup, :(using SymbolicInference); recursive=true)

makedocs(;
    modules=[SymbolicInference],
    authors="= <=> and contributors",
    repo=Documenter.Remotes.GitHub("fargolo", "SymbolicInference.jl"),
    sitename="SymbolicInference.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", "false") == "true",
        canonical="https://fargolo.github.io/SymbolicInference.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
        "RQA Moments Vignette" => "vignette_moments.md",
        "Dynamical Systems & Pole Scans" => "vignette_dynamical_systems.md",
        "Graphs & Transition Networks" => "vignette_graphs_networks.md",
        "Vertebrate Limb DNA Frequencies" => "vignette_dna_frequencies.md",
        "v2.0: Saddle-Point, Periodic & Persistence" => "vignette_v2_features.md",
        "Paleoclimate & Modern Climate (NGRIP & ENSO)" => "vignette_climate_paleoclimate.md",
    ],
)

deploydocs(;
    repo="github.com/fargolo/SymbolicInference.jl",
    devbranch="main",
    push_preview=true,
)
