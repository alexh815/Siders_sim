# 1D N–P–O2 column model in Oceananigans.jl (no OceanBioME)
#
# Tracers (mmol m⁻³): N (nitrogen), P (phytoplankton, N units), O (oxygen)
#   ∂N/∂t = ∂z(κ ∂z N) - μ P + m P
#   ∂P/∂t = ∂z(κ ∂z P) + μ P - m P
#   ∂O/∂t = ∂z(κ ∂z O) + r (μ P - m P)
# μ = μmax · N/(kN+N) · I/(kI+I),  I = I₀(t) exp(z/kd)
# Dead phytoplankton remineralizes instantly to N, consuming r mol O₂ per mol N.
# Top: air–sea O₂ flux. Bottom: closed (no flux) for all tracers. No advection.

using Oceananigans
using Oceananigans.Units
using Oceananigans.Grids: znode
using CairoMakie

# ---------------- grid ----------------
H  = 200.0      # m
Nz = 100
grid = RectilinearGrid(size = Nz, z = (-H, 0), topology = (Flat, Flat, Bounded))

# ---------------- parameters ----------------
const year = 365days

bgc = (μmax = 1.0 / day,       # max growth rate
       kN   = 0.5,             # N half-saturation (mmol N m⁻³)
       kI   = 30.0,            # light half-saturation (W m⁻²)
       I₀   = 150.0,           # mean surface PAR (W m⁻²)
       ΔI   = 0.5,             # fractional seasonal amplitude
       kd   = 25.0,            # light e-folding depth (m)
       m    = 0.1 / day,       # mortality rate
       r    = 138 / 16)        # O₂ : N stoichiometry

gas = (kw   = 5.0 / day,       # piston velocity (m s⁻¹)
       Osat = 250.0)           # O₂ saturation (mmol m⁻³)

# ---------------- depth-variable diffusivity ----------------
const κml   = 1e-2   # mixed layer (m² s⁻¹)
const κdeep = 1e-5   # interior (m² s⁻¹)
const hml   = 40.0   # mixed layer depth (m)
const δml   = 5.0    # transition width (m)

κ(x, y, z, t) = κdeep + (κml - κdeep) * (1 + tanh((z + hml) / δml)) / 2

closure = VerticalScalarDiffusivity(VerticallyImplicitTimeDiscretization(), κ = κ)

# ---------------- biogeochemical sources ----------------
# NOTE: written in "discrete form" (i, j, k, grid, clock, model_fields, parameters) rather than
# continuous form with field_dependencies. With PrescribedVelocityFields, this Oceananigans
# version (0.85.0) mis-regularizes field_dependencies indices (they end up pointing at the
# zero u, v, w velocity fields instead of N, P, O), silently zeroing out all forcing. Indexing
# model_fields by name in discrete form sidesteps that bug.
@inline light(z, t, p) = p.I₀ * (1 - p.ΔI * cos(2π * t / year)) * exp(z / p.kd)

@inline function growth(z, t, N, p)
    I = light(z, t, p)
    Nₚ = max(N, 0)
    return p.μmax * Nₚ / (p.kN + Nₚ) * I / (p.kI + I)
end

@inline function N_forcing(i, j, k, grid, clock, model_fields, p)
    @inbounds begin
        z = znode(i, j, k, grid, Center(), Center(), Center())
        μ = growth(z, clock.time, model_fields.N[i, j, k], p)
        return (-μ + p.m) * max(model_fields.P[i, j, k], 0)
    end
end

@inline function P_forcing(i, j, k, grid, clock, model_fields, p)
    @inbounds begin
        z = znode(i, j, k, grid, Center(), Center(), Center())
        μ = growth(z, clock.time, model_fields.N[i, j, k], p)
        return (μ - p.m) * max(model_fields.P[i, j, k], 0)
    end
end

@inline function O_forcing(i, j, k, grid, clock, model_fields, p)
    @inbounds begin
        z = znode(i, j, k, grid, Center(), Center(), Center())
        μ = growth(z, clock.time, model_fields.N[i, j, k], p)
        return p.r * (μ - p.m) * max(model_fields.P[i, j, k], 0)
    end
end

forcing = (N = Forcing(N_forcing, discrete_form = true, parameters = bgc),
           P = Forcing(P_forcing, discrete_form = true, parameters = bgc),
           O = Forcing(O_forcing, discrete_form = true, parameters = bgc))

# ---------------- boundary conditions ----------------
# Positive flux = upward (out of ocean): F = kw (O_surface - Osat)
@inline air_sea_O₂(i, j, grid, clock, fields, p) =
    @inbounds p.kw * (fields.O[i, j, grid.Nz] - p.Osat)

closed = FluxBoundaryCondition(0)

O_bcs = FieldBoundaryConditions(top    = FluxBoundaryCondition(air_sea_O₂, discrete_form = true, parameters = gas),
                                bottom = closed)
N_bcs = FieldBoundaryConditions(top = closed, bottom = closed)
P_bcs = FieldBoundaryConditions(top = closed, bottom = closed)

# ---------------- model ----------------
model = HydrostaticFreeSurfaceModel(; grid,
                                    velocities = PrescribedVelocityFields(),
                                    tracer_advection = nothing,
                                    momentum_advection = nothing,
                                    buoyancy = nothing,
                                    tracers = (:N, :P, :O),
                                    closure,
                                    forcing,
                                    boundary_conditions = (N = N_bcs, P = P_bcs, O = O_bcs))

# ---------------- initial conditions ----------------
Nᵢ(x, y, z) = 2.0 + 18.0 * (1 - exp(z / 50))   # nutricline
Pᵢ(x, y, z) = 0.1 * exp(z / 20)
Oᵢ(x, y, z) = gas.Osat

set!(model, N = Nᵢ, P = Pᵢ, O = Oᵢ)

# ---------------- simulation ----------------
simulation = Simulation(model, Δt = 10minutes, stop_time = 2year)

progress(sim) = @info string("t = ", prettytime(sim.model.clock.time),
                             ", max P = ", maximum(sim.model.tracers.P))
simulation.callbacks[:progress] = Callback(progress, IterationInterval(1000))

simulation.output_writers[:tracers] =
    JLD2OutputWriter(model, model.tracers;
               filename = "npo_column.jld2",
               schedule = TimeInterval(1day),
               overwrite_existing = true)

run!(simulation)

# ---------------- plot ----------------
Nt = FieldTimeSeries("npo_column.jld2", "N")
Pt = FieldTimeSeries("npo_column.jld2", "P")
Ot = FieldTimeSeries("npo_column.jld2", "O")

t = Nt.times ./ day
z = znodes(Nt)

fig = Figure(size = (900, 900))
for (row, (f, name)) in enumerate(((Nt, "N (mmol N m⁻³)"),
                                   (Pt, "P (mmol N m⁻³)"),
                                   (Ot, "O₂ (mmol m⁻³)")))
    ax = Axis(fig[row, 1], xlabel = "time (days)", ylabel = "z (m)", title = name)
    hm = heatmap!(ax, t, z, interior(f, 1, 1, :, :)')
    Colorbar(fig[row, 2], hm)
end
save("npo_column.png", fig)