# Diagnostic time series of the model's rate processes, computed from the saved
# npo_column.jld2 output (N, P, O snapshots). Run npo2.jl first to (re)generate it.

using Oceananigans
using Oceananigans.Units
using CairoMakie
using Statistics: mean

# ---------------- parameters (mirrors npo2.jl) ----------------
const year = 365days

bgc = (μmax = 1.0 / day, kN = 0.5, kI = 30.0, I₀ = 150.0, ΔI = 0.5, kd = 25.0,
       m = 0.1 / day, r = 138 / 16)

gas = (kw = 5.0 / day, Osat = 250.0)

const κml, κdeep, hml, δml = 1e-2, 1e-5, 40.0, 5.0
κ(z) = κdeep + (κml - κdeep) * (1 + tanh((z + hml) / δml)) / 2

light(z, t, p) = p.I₀ * (1 - p.ΔI * cos(2π * t / year)) * exp(z / p.kd)
growth(z, t, N, p) = p.μmax * max(N, 0) / (p.kN + max(N, 0)) * light(z, t, p) / (p.kI + light(z, t, p))

# ---------------- load saved output ----------------
Nt = FieldTimeSeries("npo_column.jld2", "N")
Pt = FieldTimeSeries("npo_column.jld2", "P")
Ot = FieldTimeSeries("npo_column.jld2", "O")

z  = znodes(Nt)
Δz = z[2] - z[1]
times = Nt.times
nt = length(times)

mld_idx = argmin(abs.(z .- (-hml)))

# ---------------- compute diagnostics at every saved time ----------------
GPP   = zeros(nt)   # column-integrated gross production, mmol N m⁻² d⁻¹
Mort  = zeros(nt)   # column-integrated mortality/remineralization, mmol N m⁻² d⁻¹
O2flux = zeros(nt)  # air-sea O2 flux, mmol O2 m⁻² d⁻¹ (positive = outgassing)
Nflux_mld = zeros(nt)  # diffusive N supply across the mixed-layer base, mmol N m⁻² d⁻¹ (positive = upward, into ML)
Ninv, Pinv = zeros(nt), zeros(nt)

for n in 1:nt
    t = times[n]
    Np = interior(Nt, 1, 1, :, n)
    Pp = interior(Pt, 1, 1, :, n)
    Op = interior(Ot, 1, 1, :, n)

    μ = growth.(z, t, Np, Ref(bgc))
    gpp_z  = μ .* max.(Pp, 0)
    mort_z = bgc.m .* max.(Pp, 0)

    GPP[n]  = sum(gpp_z)  * Δz * day
    Mort[n] = sum(mort_z) * Δz * day

    O2flux[n] = gas.kw * (Op[end] - gas.Osat) * day

    dNdz = (Np[mld_idx + 1] - Np[mld_idx - 1]) / (z[mld_idx + 1] - z[mld_idx - 1])
    Nflux_mld[n] = -κ(z[mld_idx]) * dNdz * day

    Ninv[n] = sum(Np) * Δz
    Pinv[n] = sum(Pp) * Δz
end

NCP = GPP .- Mort
t_days = times ./ day

# ---------------- palette (dataviz skill categorical slots) ----------------
green, red, violet, aqua, blue, orange = "#008300", "#e34948", "#4a3aa7", "#1baf7a", "#2a78d6", "#eb6834"
muted, grid_col = "#52514e", "#e1e0d9"

fig = Figure(size = (1500, 950), fontsize = 14)
axkw = (; xgridcolor = grid_col, ygridcolor = grid_col,
          topspinevisible = false, rightspinevisible = false)

axGPP = Axis(fig[1, 1]; title = "(a) Gross primary production", xlabel = "time (days)",
             ylabel = "mmol N m⁻² d⁻¹", axkw...)
lines!(axGPP, t_days, GPP, color = green, linewidth = 2)

axMort = Axis(fig[1, 2]; title = "(b) Mortality / remineralization", xlabel = "time (days)",
              ylabel = "mmol N m⁻² d⁻¹", axkw...)
lines!(axMort, t_days, Mort, color = red, linewidth = 2)

axNCP = Axis(fig[1, 3]; title = "(c) Net community production", xlabel = "time (days)",
             ylabel = "mmol N m⁻² d⁻¹", axkw...)
hlines!(axNCP, [0], color = muted, linewidth = 1)
lines!(axNCP, t_days, NCP, color = violet, linewidth = 2)

axO2 = Axis(fig[2, 1]; title = "(d) Air–sea O₂ flux", xlabel = "time (days)",
            ylabel = "mmol O₂ m⁻² d⁻¹ (+out)", axkw...)
hlines!(axO2, [0], color = muted, linewidth = 1)
lines!(axO2, t_days, O2flux, color = aqua, linewidth = 2)

axNF = Axis(fig[2, 2]; title = "(e) Diffusive N supply at MLD base", xlabel = "time (days)",
            ylabel = "mmol N m⁻² d⁻¹ (+upward)", axkw...)
hlines!(axNF, [0], color = muted, linewidth = 1)
lines!(axNF, t_days, Nflux_mld, color = blue, linewidth = 2)

axInv = Axis(fig[2, 3]; title = "(f) Column inventory (mass check)", xlabel = "time (days)",
             ylabel = "mmol N m⁻²", axkw...)
lines!(axInv, t_days, Ninv, color = blue, linewidth = 2, label = "N")
lines!(axInv, t_days, Pinv, color = orange, linewidth = 2, label = "P")
lines!(axInv, t_days, Ninv .+ Pinv, color = muted, linewidth = 2, linestyle = :dash, label = "N+P")
axislegend(axInv, position = :rc, framevisible = false, labelsize = 11)

for ax in (axGPP, axMort, axNCP, axO2, axNF, axInv)
    xlims!(ax, 0, maximum(t_days))
end

Label(fig[0, :], "Model rate processes over time (npo2.jl)", fontsize = 18, font = :bold)

save("npo_rates.png", fig)

println("N+P inventory drift: ", maximum(Ninv .+ Pinv) - minimum(Ninv .+ Pinv), " mmol N m⁻² ",
        "(", 100 * (maximum(Ninv .+ Pinv) - minimum(Ninv .+ Pinv)) / mean(Ninv .+ Pinv), "% of mean)")
