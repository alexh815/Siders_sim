# Diagnostic time series of the detritus model's rate processes, computed from the
# saved npdo_column.jld2 output (N, P, D, O snapshots). Run npdo2.jl first.

using Oceananigans
using Oceananigans.Units
using CairoMakie
using Statistics: mean

# ---------------- parameters (mirrors npdo2.jl) ----------------
const year = 365days

bgc = (μmax = 1.0 / day, kN = 0.5, kI = 30.0, I₀ = 150.0, ΔI = 0.8, kd = 25.0,
       m = 0.1 / day, ws = 8.0 / day, kremin = 0.03 / day, kO2 = 5.0, r = 138 / 16)

gas = (kw = 5.0 / day, Osat = 250.0)

light(z, t, p) = p.I₀ * (1 - p.ΔI * cos(2π * t / year)) * exp(z / p.kd)
growth(z, t, N, p) = p.μmax * max(N, 0) / (p.kN + max(N, 0)) * light(z, t, p) / (p.kI + light(z, t, p))
remin(D, O, p) = p.kremin * max(D, 0) * max(O, 0) / (p.kO2 + max(O, 0))

# ---------------- load saved output ----------------
Nt = FieldTimeSeries("npdo_column.jld2", "N")
Pt = FieldTimeSeries("npdo_column.jld2", "P")
Dt = FieldTimeSeries("npdo_column.jld2", "D")
Ot = FieldTimeSeries("npdo_column.jld2", "O")

z  = znodes(Nt)
Δz = z[2] - z[1]
times = Nt.times
nt = length(times)

export_idx = argmin(abs.(z .- (-100.0)))  # depth horizon for the export-flux diagnostic

# ---------------- compute diagnostics at every saved time ----------------
GPP    = zeros(nt)  # euphotic-zone production, mmol N m⁻² d⁻¹
Export = zeros(nt)  # mortality flux P->D, mmol N m⁻² d⁻¹
Remin  = zeros(nt)  # column-integrated remineralization D->N, mmol N m⁻² d⁻¹
SinkFlux100 = zeros(nt)  # detrital sinking flux across z=-100 m, mmol N m⁻² d⁻¹ (+down)
O2flux = zeros(nt)  # air-sea O2 flux, mmol O2 m⁻² d⁻¹ (+out)
Ninv, Pinv, Dinv = zeros(nt), zeros(nt), zeros(nt)

for n in 1:nt
    t = times[n]
    Np = interior(Nt, 1, 1, :, n)
    Pp = interior(Pt, 1, 1, :, n)
    Dp = interior(Dt, 1, 1, :, n)
    Op = interior(Ot, 1, 1, :, n)

    μ = growth.(z, t, Np, Ref(bgc))
    gpp_z   = μ .* max.(Pp, 0)
    export_z = bgc.m .* max.(Pp, 0)
    remin_z  = remin.(Dp, Op, Ref(bgc))

    GPP[n]    = sum(gpp_z)    * Δz * day
    Export[n] = sum(export_z) * Δz * day
    Remin[n]  = sum(remin_z)  * Δz * day

    SinkFlux100[n] = bgc.ws * max(Dp[export_idx], 0) * day

    O2flux[n] = gas.kw * (Op[end] - gas.Osat) * day

    Ninv[n] = sum(Np) * Δz
    Pinv[n] = sum(Pp) * Δz
    Dinv[n] = sum(Dp) * Δz
end

t_days = times ./ day
total_inv = Ninv .+ Pinv .+ Dinv

# ---------------- palette (dataviz skill categorical slots) ----------------
green, red, violet, aqua, blue, orange = "#008300", "#e34948", "#4a3aa7", "#1baf7a", "#2a78d6", "#eb6834"
muted, grid_col = "#52514e", "#e1e0d9"

fig = Figure(size = (1500, 950), fontsize = 14)
axkw = (; xgridcolor = grid_col, ygridcolor = grid_col,
          topspinevisible = false, rightspinevisible = false)

axGPP = Axis(fig[1, 1]; title = "(a) Euphotic-zone production", xlabel = "time (days)",
             ylabel = "mmol N m⁻² d⁻¹", axkw...)
lines!(axGPP, t_days, GPP, color = green, linewidth = 2)

axExp = Axis(fig[1, 2]; title = "(b) Export (mortality P→D)", xlabel = "time (days)",
             ylabel = "mmol N m⁻² d⁻¹", axkw...)
lines!(axExp, t_days, Export, color = red, linewidth = 2)

axRem = Axis(fig[1, 3]; title = "(c) Remineralization (D→N)", xlabel = "time (days)",
             ylabel = "mmol N m⁻² d⁻¹", axkw...)
lines!(axRem, t_days, Remin, color = violet, linewidth = 2)

axSink = Axis(fig[2, 1]; title = "(d) Detrital sinking flux at 100 m", xlabel = "time (days)",
              ylabel = "mmol N m⁻² d⁻¹ (+down)", axkw...)
lines!(axSink, t_days, SinkFlux100, color = muted, linewidth = 2)

axO2 = Axis(fig[2, 2]; title = "(e) Air–sea O₂ flux", xlabel = "time (days)",
            ylabel = "mmol O₂ m⁻² d⁻¹ (+out)", axkw...)
hlines!(axO2, [0], color = muted, linewidth = 1)
lines!(axO2, t_days, O2flux, color = aqua, linewidth = 2)

axInv = Axis(fig[2, 3]; title = "(f) Column inventory (mass check)", xlabel = "time (days)",
             ylabel = "mmol N m⁻²", axkw...)
lines!(axInv, t_days, Ninv, color = blue, linewidth = 2, label = "N")
lines!(axInv, t_days, Pinv, color = orange, linewidth = 2, label = "P")
lines!(axInv, t_days, Dinv, color = green, linewidth = 2, label = "D")
lines!(axInv, t_days, total_inv, color = muted, linewidth = 2, linestyle = :dash, label = "N+P+D")
axislegend(axInv, position = :rc, framevisible = false, labelsize = 10)

for ax in (axGPP, axExp, axRem, axSink, axO2, axInv)
    xlims!(ax, 0, maximum(t_days))
end

Label(fig[0, :], "Model rate processes over time (npdo2.jl)", fontsize = 18, font = :bold)

save("npdo_rates.png", fig)

println("N+P+D inventory drift: ", maximum(total_inv) - minimum(total_inv), " mmol N m⁻² ",
        "(", 100 * (maximum(total_inv) - minimum(total_inv)) / mean(total_inv), "% of mean)")
