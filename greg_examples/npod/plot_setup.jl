# Multi-panel figure documenting the npdo2.jl model setup: initial conditions and forcing.
# Mirrors the parameters/functions in npdo2.jl but does not run the simulation.

using Oceananigans
using Oceananigans.Units
using CairoMakie

# ---------------- grid & parameters (mirrors npdo2.jl) ----------------
H  = 200.0
Nz = 100
grid = RectilinearGrid(size = Nz, z = (-H, 0), topology = (Flat, Flat, Bounded))
z = znodes(grid, Center(), Center(), Center())

const year = 365days

bgc = (μmax = 1.0 / day, kN = 0.5, kI = 30.0, I₀ = 150.0, ΔI = 0.8, kd = 25.0,
       m = 0.1 / day, ws = 8.0 / day, kremin = 0.03 / day, kO2 = 5.0, r = 138 / 16)

gas = (kw = 5.0 / day, Osat = 250.0)

const κml, κdeep, hml, δml = 1e-2, 1e-5, 40.0, 25.0
κ(z) = κdeep + (κml - κdeep) * (1 + tanh((z + hml) / δml)) / 2

light(z, t, p) = p.I₀ * (1 - p.ΔI * cos(2π * t / year)) * exp(z / p.kd)

Nᵢ(z) = 2.0 + 18.0 * (1 - exp(z / 50))
Pᵢ(z) = 0.1 * exp(z / 20)
Dᵢ(z) = 0.0
Oᵢ(z) = gas.Osat

# ---------------- palette (validated categorical slots, dataviz skill) ----------------
blue, orange, green, aqua, yellow = "#2a78d6", "#eb6834", "#008300", "#1baf7a", "#eda100"
ink, muted, grid_col = "#0b0b0b", "#52514e", "#e1e0d9"
seq_blue = ("#9ec5f4", "#5598e7", "#256abf", "#104281")  # steps 200,350,500,650: light→dark, time-ordinal

fig = Figure(size = (1900, 950), fontsize = 14)
axkw = (; xgridcolor = grid_col, ygridcolor = grid_col,
          topspinevisible = false, rightspinevisible = false)

# ---- (a-d) initial profiles ----
axN = Axis(fig[1, 1]; title = "(a) Initial N", xlabel = "N (mmol N m⁻³)", ylabel = "z (m)", axkw...)
lines!(axN, Nᵢ.(z), z, color = blue, linewidth = 2)
ylims!(axN, -H, 0)

axP = Axis(fig[1, 2]; title = "(b) Initial P", xlabel = "P (mmol N m⁻³)", axkw...)
lines!(axP, Pᵢ.(z), z, color = orange, linewidth = 2)
ylims!(axP, -H, 0)
hideydecorations!(axP, grid = false, ticks = false)

axD = Axis(fig[1, 3]; title = "(c) Initial D", xlabel = "D (mmol N m⁻³)", axkw...)
lines!(axD, Dᵢ.(z), z, color = green, linewidth = 2)
xlims!(axD, -0.05, 1)
ylims!(axD, -H, 0)
hideydecorations!(axD, grid = false, ticks = false)

axO = Axis(fig[1, 4]; title = "(d) Initial O₂", xlabel = "O₂ (mmol m⁻³)", axkw...)
lines!(axO, Oᵢ.(z), z, color = aqua, linewidth = 2)
xlims!(axO, 0, 300)
ylims!(axO, -H, 0)
hideydecorations!(axO, grid = false, ticks = false)

# ---- (e) diffusivity profile ----
axK = Axis(fig[2, 1]; title = "(e) Vertical diffusivity κ(z)", xlabel = "κ (m² s⁻¹)", ylabel = "z (m)",
           xscale = log10, axkw...)
lines!(axK, κ.(z), z, color = muted, linewidth = 2)
ylims!(axK, -H, 0)
hlines!(axK, [-hml], color = muted, linestyle = :dash, linewidth = 1)
text!(axK, 1.2e-5, -hml + 6; text = "mixed layer base", color = muted, fontsize = 11)

# ---- (f) light profile at four seasonal snapshots ----
axI = Axis(fig[2, 2]; title = "(f) Light profile I(z,t)", xlabel = "I (W m⁻²)", axkw...)
season_days = (0.0, 91.25, 182.5, 273.75)
season_labels = ("day 0 (winter min)", "day 91 (spring)", "day 183 (summer max)", "day 274 (fall)")
for (t_days, label, col) in zip(season_days, season_labels, seq_blue)
    t = t_days * day
    lines!(axI, light.(z, t, Ref(bgc)), z, color = col, linewidth = 2, label = label)
end
ylims!(axI, -H, 0)
hideydecorations!(axI, grid = false, ticks = false)
axislegend(axI, position = :rb, framevisible = false, labelsize = 10)

# ---- (g) seasonal surface irradiance forcing ----
axI0 = Axis(fig[2, 3]; title = "(g) Surface irradiance I₀(t)", xlabel = "time (days)",
            ylabel = "I₀ (W m⁻²)", axkw...)
t_days = range(0, 365, length = 200)
I0_t = [bgc.I₀ * (1 - bgc.ΔI * cos(2π * (t * day) / year)) for t in t_days]
lines!(axI0, t_days, I0_t, color = yellow, linewidth = 2)
xlims!(axI0, 0, 365)

# ---- (h) O2-limited remineralization rate ----
axR = Axis(fig[2, 4]; title = "(h) Remineralization O₂-limitation", xlabel = "O₂ (mmol m⁻³)",
           ylabel = "rate / kremin", axkw...)
O2_range = range(0, 50, length = 200)
remin_frac = O2_range ./ (bgc.kO2 .+ O2_range)
lines!(axR, O2_range, remin_frac, color = green, linewidth = 2)
vlines!(axR, [bgc.kO2], color = muted, linestyle = :dash, linewidth = 1)
text!(axR, bgc.kO2 + 1, 0.1; text = "kO2 = $(bgc.kO2)", color = muted, fontsize = 11)
xlims!(axR, 0, 50)
ylims!(axR, 0, 1.05)

Label(fig[0, :], "Model setup: initial conditions and forcing (npdo2.jl)", fontsize = 18, font = :bold)

save("npdo_setup.png", fig)
