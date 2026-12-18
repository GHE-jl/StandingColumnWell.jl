# StandingColumnWell.jl

[![CI](https://github.com/GHE-jl/StandingColumnWell.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/GHE-jl/StandingColumnWell.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Docs](https://img.shields.io/badge/docs-blue.svg)](https://GHE-jl.github.io/StandingColumnWell.jl/)
[![License: AGPL v3](https://img.shields.io/badge/License-AGPLv3-blue.svg)](LICENSE)

A Julia package for the **thermal response of standing column wells** (SCW) operated with bleed.
It implements the β-ILS analytical model of Nguyen et al. (2025), improved by Jacques et al.
(2025): the SCW thermal resistance, the convergent flow induced in a layered aquifer, and the
borehole wall and outlet g-functions, for simulation and design without a numerical model of the
well and aquifer.

The package is part of the [GHE.jl](https://GHE-jl.github.io/GHE.jl-docs) ecosystem: it uses
[GroundHeatExchanger.jl](https://github.com/GHE-jl/GroundHeatExchanger.jl) for the infinite line
source, the temporal superposition (`convolution`, `convolution_ns`) and the fluid properties and
correlations.

## Installation

```julia
using Pkg
Pkg.add("StandingColumnWell")
```

## Example

```julia
using StandingColumnWell

t = collect(3600.0:3600.0:(3600.0 * 24 * 365)) # time [s], 1 h to 1 year
V, β, T₀ = 0.001633, 0.1, 10.0                 # flow rate [m³/s], bleed ratio [-], T [°C]
rb, ri, ro, H = 0.0855, 0.0247, 0.0302, 213.0  # borehole/pipe radii [m], saturated length [m]
kp, ϵb, ϵp = 0.4, 0.0, 0.0                     # pipe conductivity [W/mK], roughness [m]
ΔHₚ, rₚ = 0.22, 100.0                          # drawdown [m], influence radius [m]
k = [H 2.7 2.2e6]                              # thermal layers: thickness, ks, Cs
K = [H 1e-6]                                   # hydraulic layers: thickness, K [m/s]

g = βils_outlet(t, V, β, H, rb, ro, ri, k, kp, K, T₀, ϵb, ϵp, ΔHₚ, rₚ) # outlet g-function, 1 W/m
```

## Documentation

The [documentation](https://GHE-jl.github.io/StandingColumnWell.jl/) has the model overview, the
references and the API reference. The `script/` folder (own environment,
`julia --project=script script/<name>.jl`) holds the validation scripts of the model.
