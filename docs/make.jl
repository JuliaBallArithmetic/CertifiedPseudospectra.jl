using CertifiedPseudospectra
using CertifiedPseudospectra.CertifScripts
using Documenter

DocMeta.setdocmeta!(CertifiedPseudospectra, :DocTestSetup, :(using CertifiedPseudospectra);
    recursive = true)

makedocs(;
    modules = [CertifiedPseudospectra, CertifiedPseudospectra.CertifScripts],
    authors = "Isaia Nisoli",
    sitename = "CertifiedPseudospectra.jl",
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://juliaballarithmetic.github.io/CertifiedPseudospectra.jl/",
        edit_link = "main"
    ),
    pages = [
        "Home" => "index.md",
        "Pseudospectra Certification" => "dense/pseudospectra.md",
        "API" => [
            "The Reverse Ritz Inclusion" => "reverse_ritz.md",
            "Pseudospectra" => "dense/pseudospectra_api.md",
            "CertifScripts" => "dense/certifscripts.md"
        ]
    ])

deploydocs(;
    repo = "github.com/JuliaBallArithmetic/CertifiedPseudospectra.jl.git",
    devbranch = "main"
)
