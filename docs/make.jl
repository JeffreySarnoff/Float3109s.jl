using Float3109s
using Documenter

DocMeta.setdocmeta!(Float3109s, :DocTestSetup, :(using Float3109s); recursive=true)

const PAGES = [
    "Home" => "index.md",
    "Getting started" => "10-getting-started.md",
    "Concepts" => "20-concepts.md",
    "Binary formats" => "30-formats.md",
    "Equality and identity" => "40-datums.md",
    "Exact conversion and tables" => "45-codecs.md",
    "Projection" => "46-projection.md",
    "Examples" => "70-examples.md",
    "Reference" => "95-reference.md",
    "Scope" => "50-status.md",
    "Developing and contributing" => "91-developer.md",
]

function check_documentation()
    source = joinpath(@__DIR__, "src")
    listed = last.(PAGES)
    found = [relpath(joinpath(root, file), source)
             for (root, _, files) in walkdir(source)
             for file in files if endswith(file, ".md")]
    missing = setdiff(listed, found)
    unlisted = setdiff(found, listed)
    isempty(missing) || error("PAGES names missing files: $missing")
    isempty(unlisted) || error("Markdown pages absent from PAGES: $unlisted")

    undocumented = [name for name in names(Float3109s)
                   if name != :Float3109s && Base.ispublic(Float3109s, name) &&
                      !Docs.hasdoc(Float3109s, name)]
    isempty(undocumented) || error("Public bindings need docstrings: $undocumented")
end

check_documentation()

makedocs(;
    modules=[Float3109s],
    authors="Jeffrey Sarnoff <JeffreySarnoff@users.noreply.github.com> and contributors",
    sitename="Float3109s.jl",
    checkdocs=:public,
    format=Documenter.HTML(;
        canonical="https://JeffreySarnoff.github.io/Float3109s.jl",
        edit_link="main",
        assets=String[],
        prettyurls=get(ENV, "CI", "false") == "true",
    ),
    pages=PAGES,
)

deploydocs(;
    repo="github.com/JeffreySarnoff/Float3109s.jl",
    devbranch="main",
)
