```@meta
CurrentModule = StandingColumnWell
```

# StandingColumnWell.jl

These docs follow the latest release on main.

*Thermal response of standing column wells (SCW), part of the GHE.jl ecosystem.*

The package implements the β-ILS analytical model of Nguyen et al. (2025), improved by Jacques et
al. (2025), for a standing column well operated with bleed. It depends on
[`GroundHeatExchanger.jl`](https://github.com/GHE-jl/GroundHeatExchanger.jl) for the infinite line
source, the temporal superposition and the fluid properties/correlations.

## What it does

- **SCW thermal resistance** ([`borehole_resistance_scw`](@ref)) — subsurface effective borehole
  thermal resistance `Rfb`, hydraulic resistance `Rv` and borehole friction factor `f` of a SCW
  (Jacques et al. 2025, Eqs. 15-18).
- **Induced convergent flow** ([`convergence_flow`](@ref)) — balance point and effective hydraulic
  properties of a layered aquifer under the recirculation flow (Jacques et al. 2025, Eq. 31).
- **β-ILS g-function** ([`βils`](@ref)) — borehole wall g-function of the SCW, from the ILS and a
  scaling function of the Péclet number and the bleed ratio `β` (Jacques et al. 2025, Eq. 8).
- **Outlet g-function** ([`βils_outlet`](@ref)) — outlet fluid temperature response of the
  SCW for 1 W/m (Jacques et al. 2025, Eq. 27), to be used with `convolution` or `convolution_ns`
  from `GroundHeatExchanger.jl`.

## Quick start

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

## Scripts

The `script/` folder has its own environment: `julia --project=script script/<name>.jl`.

| Script | What it shows |
|---|---|
| `script_validation_GBeaudry.jl` | Borehole wall and outlet β-ILS g-functions of a SCW in a layered ground |
| `script_validation_LJacques.jl` | Non-stationary simulation of a SCW with variable pumping and bleed flow rates |

## References

- Nguyen, A., Jacques, L., & Pasquier, P. (2025). An easy-to-use analytical model for standing
  column wells operating with bleed. *Applied Thermal Engineering*.
  <https://doi.org/10.1016/j.applthermaleng.2024.124543>
- Jacques, L., Pasquier, P., Nguyen, A., & Beaudry, G. (2025). Improvement and experimental
  validation of an analytical model for standing column wells operated with bleed. *Applied
  Thermal Engineering*, 279, 127620.
