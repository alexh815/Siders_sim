# ---------------- import packages ---------------- 

import Pkg
# Activates the project environment where the notebook file lives
Pkg.activate("/home/ahochroth/research/siders_sim")

using Oceananigans
using Oceananigans.Units
using Oceananigans.OutputWriters
using Oceananigans.Grids: znode
using CairoMakie


# ---------------- grid setup ---------------- 
depth = 15     # m
nz = 32        # number of boxes

grid = RectilinearGrid(size=nz, z=(-depth, 0.0), topology=(Flat, Flat, Bounded))


# ---------------- parameters ---------------- 

# biogeochemical parameters
bgc = (
    Vmax_o2  = 0.5 / day,    # umol OM / umol biomass / s
    Vmax_no3 = 0.5 / day,    # umol NO3 / umol biomass / s
    Vmax_hs  = 0.5 / day,    # umol OM / umol biomass / s
    Ko2      = 5.0,          # umol/L
    Kom      = 5.0,          # umol/L
    Kno3     = 5.0,         # umol/L
    Khs      = 5.0,         # umol/L
    Y_om_o2  = 0.7,          # umol biomass / umol OM
    Y_om_no3 = 0.6,          # umol biomass / umol OM
    Y_hs     = 0.4,          # umol biomass / umol OM
    r_o2     = 1.0,          # stoichiometric ratio
    r_no3    = 0.8,          # stoichiometric ratio
    m        = 0.1 / day,   # mortality rate / s
)

# parameters for sources
gas = (kw   = 0.1 / day,       # piston velocity (m s⁻¹)
       Osat = 250.0)           # O₂ saturation (mmol m⁻³)


# ---------------- diffusivity ---------------- 
const Kml = 1e-2     # mixed layer diffusivity (m^2 s^-1)
const Kdeep = 1e-5   # deep pond diffusivity (m^2 s^-1)
const hml = 3        # mixed layer depth (m)
const dml = 1        # mixed layer thickness (m)

κ(z, t) = Kdeep + (Kml - Kdeep) * (1 + tanh((z + hml) / dml)) / 2

closure = VerticalScalarDiffusivity(VerticallyImplicitTimeDiscretization(), κ = κ)


# ---------------- forcing ---------------- 

# Max OM for source function
const om_s = 3 / day            # umol N / L

# depth-dependent sources for OM and NO3 (umol N / L / s)
@inline function om_source(z)
    return (2 * (exp(1)^(0.2 * z))) / day
end

@inline function no3_source(z)
    return (2 - .028 * (-z-8.5)^2) / day
end

# forcing functions with sources and sinks
@inline function o2_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    o2  = max(model_fields.O2[i, j, k],  0.0)
    om  = max(model_fields.OM[i, j, k],  0.0)
    bae = max(model_fields.Bae[i, j, k], 0.0)

    # Michaelis menten terms
    mm_om  = om  / (om  + p.Kom)
    mm_o2  = o2  / (o2  + p.Ko2)

    # uptake rate
    q_om_ae = p.Vmax_o2 * min(mm_om, mm_o2)

    # calculate the effect on O2 concentrations in the grid square
    o2_uptake = -q_om_ae * p.r_o2 * bae

    return o2_uptake
end

@inline function no3_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    om  = max(model_fields.OM[i, j, k],  0.0)
    bae = max(model_fields.Bae[i, j, k], 0.0)
    ban = max(model_fields.Ban[i, j, k], 0.0)

    # Michaelis menten terms
    mm_om  = om  / (om  + p.Kom)
    mm_no3 = no3 / (no3 + p.Kno3)

    # uptake rate
    q_om_an = p.Vmax_no3 * min(mm_om, mm_no3)

    # no3 supply from depth-dependent source
    z = znode(i, j, k, grid, Center(), Center(), Center())
    source = no3_source(z) 

    # calculate the effect on NO3 concentrations in the grid square
    no3_uptake = -q_om_an * p.r_no3 * ban + source

    return no3_uptake
end

@inline function om_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    o2  = max(model_fields.O2[i, j, k],  0.0)
    om  = max(model_fields.OM[i, j, k],  0.0)
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    bae = max(model_fields.Bae[i, j, k], 0.0)
    ban = max(model_fields.Ban[i, j, k], 0.0)

    # Michaelis menten terms
    mm_om  = om  / (om  + p.Kom)
    mm_o2  = o2  / (o2  + p.Ko2)
    mm_no3 = no3 / (no3 + p.Kno3)

    # uptake rate
    q_om_ae = p.Vmax_o2 * min(mm_om, mm_o2)
    q_om_an = p.Vmax_no3 * min(mm_om, mm_no3)

    # om supply from depth-dependent source
    z = znode(i, j, k, grid, Center(), Center(), Center())
    source = om_source(z)

    # calculate the effect on OM concentrations in the grid square
    om_uptake = -q_om_ae * bae - q_om_an * ban + om_s
    return om_uptake
end

@inline function hs_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    hs = max(model_fields.HS[i, j, k], 0.0)
    bauto = max(model_fields.Bauto[i, j, k], 0.0)

    # Michaelis menten terms
    mm_hs  = hs  / (hs  + p.Khs)

    # uptake rate
    q_hs = p.Vmax_hs * mm_hs

    # calculate the effect on OM concentrations in the grid square
    om_uptake = -q_hs * bauto
    return om_uptake
end

function bae_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    o2  = max(model_fields.O2[i, j, k],  0.0)
    om  = max(model_fields.OM[i, j, k],  0.0)
    bae = max(model_fields.Bae[i, j, k], 0.0)

    # Michaelis menten terms
    mm_om  = om  / (om  + p.Kom)
    mm_o2  = o2  / (o2  + p.Ko2)

    # uptake rate
    q_om_ae = p.Vmax_o2 * min(mm_om, mm_o2)

    # growth rate
    u_ae = p.Y_om_o2 * q_om_ae

    # change in microbial biomass
    bae_change = u_ae * bae - p.m * bae

    return bae_change
end

function ban_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    om  = max(model_fields.OM[i, j, k],  0.0)
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    ban = max(model_fields.Ban[i, j, k], 0.0)

    # Michaelis menten terms
    mm_om  = om  / (om  + p.Kom)
    mm_no3 = no3 / (no3 + p.Kno3)

    # uptake rate
    q_om_an = p.Vmax_no3 * min(mm_om, mm_no3)

    # growth rate
    u_an = p.Y_om_no3 * q_om_an

    # change in microbial biomass
    ban_change = u_an * ban - p.m * ban

    return ban_change
end

function bauto_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    hs = max(model_fields.HS[i, j, k], 0.0)
    bauto = max(model_fields.Bauto[i, j, k], 0.0)

    # Michaelis menten terms
    mm_hs  = hs  / (hs  + p.Khs)

    # uptake rate
    q_hs = p.Vmax_hs * mm_hs

    # growth rate
    u_an = p.Y_hs * q_hs

    # change in microbial biomass
    bauto_change = u_an * bauto - p.m * bauto

    return bauto_change
end

forcing = (O2 = Forcing(o2_forcing, discrete_form = true, parameters=bgc),
           OM = Forcing(om_forcing, discrete_form = true, parameters=bgc),
           NO3 = Forcing(no3_forcing, discrete_form = true, parameters=bgc),
           HS = Forcing(hs_forcing, discrete_form = true, parameters=bgc),
           Bae = Forcing(bae_forcing, discrete_form = true, parameters=bgc),
           Ban = Forcing(ban_forcing, discrete_form = true, parameters=bgc),
           Bauto = Forcing(bauto_forcing, discrete_form = true, parameters=bgc))

# ---------------- boundary conditions ---------------- 
@inline air_pond_O2(i, j, grid, clock, fields, p) =
    @inbounds p.kw * (fields.O2[i, j, grid.Nz] - p.Osat)

closed = FluxBoundaryCondition(0)
hs_flux = FluxBoundaryCondition(1 / day)

O2_bcs = FieldBoundaryConditions(top    = FluxBoundaryCondition(air_pond_O2, discrete_form = true, parameters = gas),
                                bottom = closed)
HS_bcs = FieldBoundaryConditions(top = closed, bottom = hs_flux)
NO3_bcs = FieldBoundaryConditions(top = closed, bottom = closed)
OM_bcs = FieldBoundaryConditions(top = closed, bottom = closed)
Bae_bcs = FieldBoundaryConditions(top = closed, bottom = closed)
Ban_bcs = FieldBoundaryConditions(top = closed, bottom = closed)
Bauto_bcs = FieldBoundaryConditions(top = closed, bottom = closed)
# ---------------- model ---------------- 
model = HydrostaticFreeSurfaceModel(grid;
                                    velocities = PrescribedVelocityFields(),
                                    tracer_advection = nothing,
                                    momentum_advection = nothing,
                                    buoyancy = nothing,
                                    tracers = (:O2, :NO3, :OM, :HS, :Bae, :Ban, :Bauto),
                                    closure,
                                    forcing,
                                    boundary_conditions = (O2 = O2_bcs, NO3 = NO3_bcs, OM = OM_bcs, HS = HS_bcs, Bae = Bae_bcs, Ban = Ban_bcs, Bauto = Bauto_bcs))

# ---------------- initial conditions ---------------- 
N0(z) = -10 * (z) - 0.5 * ((z)^2)
O20(z) = gas.Osat * exp(1) ^ (0.5 * z)
HS0(z) = 150 * exp(1) ^ (2 * -(15 - (-z)))

set!(model,
    O2  = O20,          # umol / L
    NO3 = N0,           # umol / L
    OM  = 100.0,        # umol N / L
    HS  = HS0,          # umol N / L
    Bae = 0.1,          # umol N / L
    Ban = 0.1,          # umol N / L
    Bauto = 0.1         # umol N / L
)

# ---------------- diagnostics ---------------- 
simulation = Simulation(model, Δt = 10minutes, stop_time = 365days)

progress(sim) = @info string("t = ", prettytime(sim.model.clock.time),
                             ", max Bae = ", maximum(sim.model.tracers.Bae),
                             ", max Ban = ", maximum(sim.model.tracers.Ban),
                             ", max Bauto = ", maximum(sim.model.tracers.Bauto))
simulation.callbacks[:progress] = Callback(progress, IterationInterval(1000))

simulation.output_writers[:tracers] =
    JLD2Writer(model, model.tracers;
               filename = "three_layer_column.jld2",
               schedule = TimeInterval(1day),
               overwrite_existing = true)

run!(simulation)

# ---------------- heatmaps ---------------- 
O2t = FieldTimeSeries("three_layer_column.jld2", "O2")
NO3t = FieldTimeSeries("three_layer_column.jld2", "NO3")
OMt = FieldTimeSeries("three_layer_column.jld2", "OM")
HSt = FieldTimeSeries("three_layer_column.jld2", "HS")
Baet = FieldTimeSeries("three_layer_column.jld2", "Bae")
Bant = FieldTimeSeries("three_layer_column.jld2", "Ban")
Bautot = FieldTimeSeries("three_layer_column.jld2", "Bauto")
t = O2t.times ./ day
z = znodes(O2t)

# Resource Heatmap
fig1 = Figure(size = (900, 900))

for (row, (f, name)) in enumerate(((O2t, "O₂ (umol / L)"),
                                   (NO3t, "NO₃ (umol / L)"),
                                   (OMt, "OM (umol N / L)"),
                                   (HSt, "HS (umol N / L)")))
                                   
    cmap = cgrad(:gnuplot, scale = :log10)
    
    ax = Axis(fig1[row, 1], xlabel = "time (days)", ylabel = "z (m)", title = name)
    hm = heatmap!(ax, t, z, interior(f, 1, 1, :, :)', colormap = cmap, colorscale = Makie.pseudolog10)
    
    Colorbar(fig1[row, 2], hm, scale = Makie.pseudolog10, tickformat = "{:.2f}")
end

save("three_layer_column_chem.png", fig1)

# Bio heatmap
fig2 = Figure(size = (900, 900))

for (row, (f, name)) in enumerate(((Baet, "Bae (umol N / L)"),
                                   (Bant, "Ban (umol N / L)"),
                                   (Bautot, "Bauto (umol / L)")))
                                   
    cmap = cgrad(:gnuplot, scale = :log10)
    
    ax = Axis(fig2[row, 1], xlabel = "time (days)", ylabel = "z (m)", title = name)
    hm = heatmap!(ax, t, z, interior(f, 1, 1, :, :)', colormap = cmap, colorscale = Makie.pseudolog10)
    
    Colorbar(fig2[row, 2], hm, scale = Makie.pseudolog10, tickformat = "{:.2f}")
end

save("three_layer_column_bio.png", fig2)