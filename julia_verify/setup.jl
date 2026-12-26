# One-off environment bootstrap. Run with JULIA_DEPOT_PATH=D:\julia-depot, TMP/TEMP=D:\tmp
using Pkg
Pkg.activate(@__DIR__)
Pkg.add(["BSeries", "RootedTrees", "DiffEqBase", "OrdinaryDiffEqExplicitRK", "JSON3"])
Pkg.precompile()
Pkg.status()
Pkg.status(; mode = Pkg.PKGMODE_MANIFEST)
