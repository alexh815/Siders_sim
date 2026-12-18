# initial conditions and forcing.

import Pkg
# Activates the project environment where the notebook file lives
Pkg.activate("/home/ahochroth/research/siders_sim")

using Oceananigans
using Oceananigans.Units
using CairoMakie

# ---------------- grid & parameters (mirrors npo2.jl) ----------------
depth = 15     # m
nz = 32        # number of boxes

grid = RectilinearGrid(size=nz, z=(-depth, 0.0), topology=(Flat, Flat, Bounded))
z = znodes(grid, Center(), Center(), Center())

const year = 365days

bgc = (
    Vmax_o2  = 1 / day,    # umol O2 / umol biomass / s
    Vmax_no3 = 1 / day,    # umol NO3 / umol biomass / s
    Vmax_hs  = 1 / day,    # umol HS / umol biomass / s
    Ko2      = 5.0,          # umol/L
    Kom      = 5.0,          # umol/L
    Kno3     = 5.0,         # umol/L
    Khs      = 5.0,         # umol/L
    Y_om_o2  = 0.7,          # umol biomass / umol OM
    Y_om_no3 = 0.6,          # umol biomass / umol OM
    Y_hs     = 0.5,          # umol biomass / umol HS
    r_o2     = 1.0,          # O2:OM stoichiometric ratio
    r_no3    = 0.8,          # NO3:OM stoichiometric ratio
    r_hs     = 1.6,          # 5 HS: 8 NO3 stoichiometric ratio (converting from hs to no3)
    r_o2hs   = 2,            # O2 used to oxidize h2s
    m        = 0.1 / day,    # mortality rate / s
    kso4  = 0.005357 / day    # sulfide oxidation rate / s * g^2 (prokopkin 2010)
)

# parameters for sources
gas = (kw   = 0.1 / day,       # piston velocity (m s⁻¹)
       Osat = 250.0)           # O₂ saturation (mmol m⁻³)

const Kml = 1e-2     # mixed layer diffusivity (m^2 s^-1)
const Kdeep = 1e-5   # deep pond diffusivity (m^2 s^-1)
const hml = 3        # mixed layer depth (m)
const dml = 1        # mixed layer thickness (m)

K(z) = Kdeep + (Kml - Kdeep) * (1 + tanh((z + hml) / dml)) / 2

N0(z) = -10 * (z) - 0.5 * ((z)^2)
O20(z) = gas.Osat * exp(1) ^ (0.5 * z)
HS0(z) = 150 * exp(1) ^ (2 * -(15 - (-z)))

@inline function no3_source(z)
    return (2 - .028 * (-z-8.5)^2)
end
const om_s = 3

# ---------------- palette (validated categorical slots, dataviz skill) ----------------
blue, orange, aqua, yellow = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
ink, muted, grid_col = "#0b0b0b", "#52514e", "#e1e0d9"
seq_blue = ("#9ec5f4", "#5598e7", "#256abf", "#104281")  # steps 200,350,500,650: light→dark, time-ordinal

fig = Figure(size = (1500, 950), fontsize = 14)

axkw = (; xgridcolor = grid_col, ygridcolor = grid_col,
          topspinevisible = false, rightspinevisible = false)

# ---- (a) initial N ----
axN = Axis(fig[1, 1]; title = "(a) Initial NO3", xlabel = "N (umol / L)", ylabel = "z (m)", axkw...)
lines!(axN, N0.(z), z, color = blue, linewidth = 2)
ylims!(axN, -depth, 0)

# ---- (b) initial O2 ----
axO = Axis(fig[1, 2]; title = "(b) Initial O2", xlabel = "O2 (umol / L)", axkw...)
lines!(axO, O20.(z), z, color = orange, linewidth = 2)
ylims!(axO, -depth, 0)
hideydecorations!(axO, grid = false, ticks = false)

# ---- (c) initial HS ----
axHS = Axis(fig[1, 3]; title = "(c) Initial HS", xlabel = "HS (umol N / L)", axkw...)
lines!(axHS, HS0.(z), z, color = aqua, linewidth = 2)
ylims!(axHS, -depth, 0)
hideydecorations!(axHS, grid = false, ticks = false)

# ---- (d) diffusivity profile ----
axK = Axis(fig[2, 1]; title = "(d) Vertical diffusivity κ(z)", xlabel = "κ (m² s⁻¹)", ylabel = "z (m)",
           xscale = log10, axkw...)
lines!(axK, K.(z), z, color = muted, linewidth = 2)
ylims!(axK, -depth, 0)
hlines!(axK, [-hml], color = muted, linestyle = :dash, linewidth = 1)
text!(axK, 1.2e-5, -hml + 6; text = "mixed layer base", color = muted, fontsize = 11)

# ---- (e) NO3 forcing ----
axSno3 = Axis(fig[2, 2]; title = "(e) NO3 Forcing", xlabel = "NO3 (umol / L / day)", axkw...)
lines!(axSno3, no3_source.(z), z, color = blue, linewidth = 2)
ylims!(axSno3, -depth, 0)
hideydecorations!(axSno3, grid = false, ticks = false)

# ---- (f) OM forcing ---
axSom = Axis(fig[2, 3]; title = "(f) OM Forcing", xlabel = "OM (umol / L / day)", axkw...)
lines!(axSom, om_s * ones(size(z)), z, color = orange, linewidth = 2)
ylims!(axSom, -depth, 0)
hideydecorations!(axSom, grid = false, ticks = false)

Label(fig[0, :], "Model setup: initial conditions and forcing", fontsize = 18, font = :bold)

save("three_layer_setup.png", fig)

# ---------------- individual plots ----------------

# ----- Martin Curve -----
# Martin curve params
const F0 = 50                   # umol / m2 * d (export flux at reference depth)
const b = 0.8                   # martin flux attentuation coefficient
const z0 = 1                    # m (reference depth)

# Martin curve function
function martin_curve(z)
    depth = -z
    return F0 * (depth / z0) ^ (-b)
end

# Martin curve derivative function
function martin_curve_derivative(z)
    depth = -z
    return (b * F0 / z0) * (depth / z0) ^ (-b - 1)
end

# Martin Curve plot
fig2 = Figure(size = (900, 900), fontsize = 14)

axMC = Axis(fig2[1, 1]; title = "OM Martin curve", xlabel = "flux (umol / m2 * d)", ylabel = "z (m)")
lines!(axMC, martin_curve.(z), z, color = blue, linewidth = 2)
hlines!(axMC, -z0, color = :gray, linestyle = :dash, linewidth = 1.5,
        label = "export depth")
ylims!(axMC, -depth, 0)

save("figures/martin_curve.png", fig2)

# martin curve derivative plot
fig3 = Figure(size = (900, 900), fontsize = 14)

axMCd = Axis(fig3[1, 1]; title = "OM Martin curve derivative", xlabel = "derivative (umol / m2 * d / m)", ylabel = "z (m)")
lines!(axMCd, martin_curve_derivative.(z), z, color = orange, linewidth = 2)
hlines!(axMCd, -z0, color = :gray, linestyle = :dash, linewidth = 1.5,
        label = "export depth")
ylims!(axMCd, -depth, 0)
xlims!(axMCd, 0, 100)
save("figures/martin_curve_derivative.png", fig3)

# ----- NO3 source profile -----
# NO3 exponential params
const r = 0.5          # m^-1 (decay rate)
const No30 = 50          # umol / L (surface concentration)

@inline function gw_source(z)
    depth = -z
    return No30 * exp(-r * depth)
end

# NO3 source profile plot
fig4 = Figure(size = (900, 900), fontsize = 14)

axNS = Axis(fig4[1, 1]; title = "NO3 source profile", xlabel = "NO3 source (umol / L / d)", ylabel = "z (m)")
lines!(axNS, gw_source.(z), z, color = aqua, linewidth = 2)
ylims!(axNS, -depth, 0)
save("figures/no3_source_profile.png", fig4)


diff(z) = 1e-6
fig5 = Figure(size = (900, 900), fontsize = 25)

axK2 = Axis(fig5[1, 1]; title = "Vertical diffusivity κ(z)", xlabel = "κ (m² s⁻¹)", ylabel = "z (m)",
           xscale = log10, axkw...)
lines!(axK2, diff.(z), z, color = muted, linewidth = 2)
ylims!(axK2, -depth, 0)

save("figures/biomass_diffusivity.png", fig5)