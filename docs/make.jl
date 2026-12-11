using Documenter
using QuantumHamiltonian

makedocs(
    modules=[QuantumHamiltonian],
    doctest=true,
    sitename="QuantumHamiltonian.jl",
    format=Documenter.HTML(
        prettyurls=!("local" in ARGS),
        # the API page lists every docstring of the package on one page
        size_threshold_warn=200 * 2^10,
        size_threshold=400 * 2^10,
    ),
    authors="Kyungmin Lee",
    checkdocs=:all,
    pages = [
        "Home" => "index.md",
        "Types" => [
            "Hilbert space" => "hilbertspace.md",
            "Operator" => "operator.md",
            "Representation" => "representation.md",
            "Symmetry" => "symmetry.md"
        ],
        "Examples" => [
            "examples/spinhalf.md",
        ],
        "Index" => "links.md",
        "API" => "api.md",
    ]
  )

if !("local" in ARGS)
    deploydocs(;
        repo="github.com/kyungminlee/QuantumHamiltonian.jl.git",
        devbranch="main",
    )
end
