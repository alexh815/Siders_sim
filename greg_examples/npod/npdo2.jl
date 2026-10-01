# 1D N–P–D–O2 column model in Oceananigans.jl (no OceanBioME)
#
# Extends ../npo2.jl with a sinking detritus pool: dead phytoplankton no longer
# remineralize instantly. Instead they become detritus D, which sinks at speed
# ws and is remineralized back to N (consuming O2) as it falls, mostly below
# the euphotic zone. Photosynthesis remains the only O2 source, and it only
# occurs where growth occurs -- the light-limited euphotic zone -- so O2
# production and consumption are naturally separated in depth.
#
# Tracers (mmol m⁻³): N (nitrogen), P (phytoplankton, N units),
#                      D (detritus, N units), O (oxygen)
#
#   ∂N/∂t = ∂z(κ ∂z N)              - μ P            + remin(D,O)
#   ∂P/∂t = ∂z(κ ∂z P)              + μ P - m P
#   ∂D/∂t = ∂z(κ ∂z D) + sink(D)              + m P   - remin(D,O)
#   ∂O/∂t = ∂z(κ ∂z O)              + r μ P          - r remin(D,O)
#
# μ = μmax · N/(kN+N) · I/(kI+I),  I = I₀(t) exp(z/kd)
# remin(D,O) = kremin · D · O/(kO2+O)   -- O2-limited (Monod) remineralization,
#              so respiration throttles down as O2 is drawn down at depth
#              instead of driving O negative.
# sink(D) is a first-order upwind finite-volume sinking flux divergence at
#              speed ws (see D_forcing below).
#
# Boundary conditions: top -- air-sea O2 flux; N,P,D zero-flux.
#                       bottom -- zero-flux for all tracers (no burial loss:
#                       detritus that sinks to the seafloor accumulates there
#                       and remineralizes in place, so the water column's
#                       N+P+D inventory is exactly conserved). No advection
#                       besides the prescribed detrital sinking.

using Oceananigans
using Oceananigans.Units
using Oceananigans.Grids: znode
using CairoMakie

# ---------------- grid ----------------
H  = 200.0      # m
Nz = 100
Δz = H / Nz
grid = RectilinearGrid(size = Nz, z = (-H, 0), topology = (Flat, Flat, Bounded))

# ---------------- parameters ----------------
const year = 365days

bgc = (μmax   = 1.0 / day,      # max growth rate
       kN     = 0.5,            # N half-saturation (mmol N m⁻³)
       kI     = 30.0,           # light half-saturation (W m⁻²)
       I₀     = 150.0,          # mean surface PAR (W m⁻²)
       ΔI     = 0.8,            # fractional seasonal amplitude
       kd     = 25.0,           # light e-folding depth (m)
       m      = 0.1 / day,      # phytoplankton mortality rate -> detritus
       ws     = 8.0 / day,      # detritus sinking speed (m s⁻¹, "day" units as elsewhere)
       kremin = 0.03 / day,     # detritus remineralization rate (ws/kremin ~ 267 m attenuation scale)
       kO2    = 5.0,            # O2 half-saturation for remineralization (mmol m⁻³)
       r      = 138 / 16,       # O₂ : N stoichiometry
       Δz     = Δz)

gas = (kw   = 5.0 / day,        # piston velocity (m s⁻¹)
       Osat = 250.0)            # O₂ saturation (mmol m⁻³)

# ---------------- depth-variable diffusivity ----------------
const κml   = 1e-2   # mixed layer (m² s⁻¹)
const κdeep = 1e-5   # interior (m² s⁻¹)
const hml   = 40.0   # mixed layer depth (m)
const δml   = 25.0   # transition width (m) -- widened so mixing stays elevated
                      # through the nutricline below the mixed layer, instead of
                      # collapsing to κdeep within ~15 m of the mixed layer base,
                      # so more of the deep N reservoir can reach the euphotic zone

κ(x, y, z, t) = κdeep + (κml - κdeep) * (1 + tanh((z + hml) / δml)) / 2

closure = VerticalScalarDiffusivity(VerticallyImplicitTimeDiscretization(), κ = κ)

# ---------------- biogeochemical rate functions ----------------
@inline light(z, t, p) = p.I₀ * (1 - p.ΔI * cos(2π * t / year)) * exp(z / p.kd)

@inline function growth(z, t, N, p)
    I = light(z, t, p)
    Nₚ = max(N, 0)
    return p.μmax * Nₚ / (p.kN + Nₚ) * I / (p.kI + I)
end

@inline remin(D, O, p) = p.kremin * max(D, 0) * max(O, 0) / (p.kO2 + max(O, 0))

# ---------------- forcing (discrete form) ----------------
# NOTE: written in "discrete form" (i, j, k, grid, clock, fields, parameters), indexing
# `fields` by name, rather than continuous form with field_dependencies. With
# PrescribedVelocityFields, this Oceananigans version (0.85.0) mis-regularizes
# field_dependencies indices (they end up pointing at the zero u, v, w velocity
# fields instead of the named tracers), silently zeroing out all forcing -- see
# ../npo2.jl for the isolated repro. Indexing `fields` by name in discrete form
# sidesteps that bug entirely, so every forcing here uses it, including the
# hand-rolled detritus sinking term below.
@inline function N_forcing(i, j, k, grid, clock, fields, p)
    @inbounds begin
        z = znode(i, j, k, grid, Center(), Center(), Center())
        μ = growth(z, clock.time, fields.N[i, j, k], p)
        return -μ * max(fields.P[i, j, k], 0) + remin(fields.D[i, j, k], fields.O[i, j, k], p)
    end
end

@inline function P_forcing(i, j, k, grid, clock, fields, p)
    @inbounds begin
        z = znode(i, j, k, grid, Center(), Center(), Center())
        μ = growth(z, clock.time, fields.N[i, j, k], p)
        return (μ - p.m) * max(fields.P[i, j, k], 0)
    end
end

# First-order upwind sinking flux divergence. Grid index k increases upward
# (k = grid.Nz is the surface cell, k = 1 is the seafloor cell), and detritus
# sinks toward decreasing k, so each cell gains upwind flux from the cell
# above (k+1) and loses it to the cell below (k-1):
#   ∂D/∂t|sink = ws (D[k+1] - D[k]) / Δz
# with D[Nz+1] ≡ 0 (nothing sinks in from above the surface) and the k=1
# outflow term dropped (closed bottom -- no burial loss).
@inline function D_forcing(i, j, k, grid, clock, fields, p)
    @inbounds begin
        Dc  = max(fields.D[i, j, k], 0)
        Dup = k < grid.Nz ? max(fields.D[i, j, k + 1], 0) : 0.0
        sinking = k == 1 ? p.ws * Dup / p.Δz : p.ws * (Dup - Dc) / p.Δz

        return sinking + p.m * max(fields.P[i, j, k], 0) - remin(Dc, fields.O[i, j, k], p)
    end
end

@inline function O_forcing(i, j, k, grid, clock, fields, p)
    @inbounds begin
        z = znode(i, j, k, grid, Center(), Center(), Center())
        μ = growth(z, clock.time, fields.N[i, j, k], p)
        gpp = μ * max(fields.P[i, j, k], 0)
        rem = remin(fields.D[i, j, k], fields.O[i, j, k], p)
        return p.r * (gpp - rem)
    end
end

forcing = (N = Forcing(N_forcing, discrete_form = true, parameters = bgc),
           P = Forcing(P_forcing, discrete_form = true, parameters = bgc),
           D = Forcing(D_forcing, discrete_form = true, parameters = bgc),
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
D_bcs = FieldBoundaryConditions(top = closed, bottom = closed)  # diffusive flux only; sinking is handled in forcing

# ---------------- model ----------------
model = HydrostaticFreeSurfaceModel(; grid,
                                    velocities = PrescribedVelocityFields(),
                                    tracer_advection = nothing,
                                    momentum_advection = nothing,
                                    buoyancy = nothing,
                                    tracers = (:N, :P, :D, :O),
                                    closure,
                                    forcing,
                                    boundary_conditions = (N = N_bcs, P = P_bcs, D = D_bcs, O = O_bcs))

# ---------------- initial conditions ----------------
Nᵢ(x, y, z) = 2.0 + 18.0 * (1 - exp(z / 50))   # nutricline
Pᵢ(x, y, z) = 0.1 * exp(z / 20)
Dᵢ(x, y, z) = 0.0
Oᵢ(x, y, z) = gas.Osat

set!(model, N = Nᵢ, P = Pᵢ, D = Dᵢ, O = Oᵢ)

# ---------------- simulation ----------------
simulation = Simulation(model, Δt = 10minutes, stop_time = 2year)

progress(sim) = @info string("t = ", prettytime(sim.model.clock.time),
                             ", max P = ", maximum(sim.model.tracers.P),
                             ", max D = ", maximum(sim.model.tracers.D),
                             ", min O = ", minimum(sim.model.tracers.O))
simulation.callbacks[:progress] = Callback(progress, IterationInterval(1000))

simulation.output_writers[:tracers] =
    JLD2OutputWriter(model, model.tracers;
               filename = "npdo_column.jld2",
               schedule = TimeInterval(1day),
               overwrite_existing = true)

run!(simulation)

# ---------------- plot ----------------
Nt = FieldTimeSeries("npdo_column.jld2", "N")
Pt = FieldTimeSeries("npdo_column.jld2", "P")
Dt = FieldTimeSeries("npdo_column.jld2", "D")
Ot = FieldTimeSeries("npdo_column.jld2", "O")

t = Nt.times ./ day
z = znodes(Nt)

fig = Figure(size = (900, 1200))
# pseudolog10 (linear near 0, logarithmic beyond) instead of a linear colorscale:
# all four fields have most of their column-time variation squeezed into a small
# fraction of their range (e.g. D is ~0 almost everywhere except a huge pileup in
# the bottom cell; O2 has a supersaturated surface spike and a near-zero deep
# minimum) -- a linear colorbar makes everything else look uniformly flat.
for (row, (f, name)) in enumerate(((Nt, "N (mmol N m⁻³)"),
                                   (Pt, "P (mmol N m⁻³)"),
                                   (Dt, "D (mmol N m⁻³)"),
                                   (Ot, "O₂ (mmol m⁻³)")))
    ax = Axis(fig[row, 1], xlabel = "time (days)", ylabel = "z (m)", title = name)
    hm = heatmap!(ax, t, z, interior(f, 1, 1, :, :)'; colorscale = Makie.pseudolog10)
    Colorbar(fig[row, 2], hm)
end
save("npdo_column.png", fig)
