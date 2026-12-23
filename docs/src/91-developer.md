# [Developing and contributing](@id developing)

Run the following commands from the repository root.

## Source layout

| Path | Responsibility |
|:--|:--|
| `src/Float3109s.jl` | Module includes and current load-time demonstration |
| `src/constants.jl` | Internal parameter and carrier aliases; display characters |
| `src/types/traits/signedness.jl` | Signedness tags, queries, and display |
| `src/types/traits/domain.jl` | Domain tags, queries, and display |
| `src/types/Binary.jl` | Format descriptions, validation, and metadata |
| `src/types/Datum.jl` | Raw code containers, metadata, equality, and hashing |
| `test/runtests.jl` | Active test suite |
| `docs/src/` | Published manual pages |
| `docs/make.jl` | Explicit navigation, documentation checks, and deployment configuration |

`test/signedness0.jl` is a standalone prototype; `runtests.jl` does not include it.

## Run tests

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

The suite covers format parameter bounds, type inference, datum constructors,
trait dispatch, equality and hashing of matching datums, and tag display.

## Build documentation

Prepare the documentation environment once:

```sh
julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
```

Build the HTML site and run the manual's doctests:

```sh
julia --project=docs docs/make.jl
```

Open `docs/build/index.html` for a local preview. The build uses flat HTML paths
locally so links work when opened as files. Generated output is ignored by Git.
Deployment is handled by the existing documentation CI job using Documenter.
Running the build locally does not publish the site.

To run only source docstring doctests:

```sh
julia --project=docs -e 'using Float3109s, Documenter; DocMeta.setdocmeta!(Float3109s, :DocTestSetup, :(using Float3109s); recursive=true); doctest(Float3109s)'
```

The full site build also checks examples in `docs/src`. `PAGES` in `docs/make.jl`
is the navigation source of truth; add each new page there. The build rejects
missing or unlisted Markdown pages, public bindings without docstrings, and
public docstrings omitted from the manual.

## Contribute

Report issues and propose changes in the
[GitHub repository](https://github.com/JeffreySarnoff/Float3109s.jl).
For a bug report, include the Julia version, format parameters, raw code and
carrier type if relevant, and a small reproducer with expected and actual
behavior.

When extending the package, update source docstrings and the relevant guide,
add tests for changed behavior, and run the test suite and documentation build.
Keep the [implementation status](@ref status) aligned with the supported API.
