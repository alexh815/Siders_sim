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
    Vmax_o2  = 1 / day,    # umol O2 / umol biomass / s
    Vmax_no3 = 1 / day,    # umol NO3 / umol biomass / s
    Vmax_hs  = 1 / day,    # umol HS / umol biomass / s
    Ko2      = 5.0,          # umol/L
    Kom      = 5.0,          # umol/L
    Kno3     = 5.0,         # umol/L
    Khs      = 5.0,         # umol/L
    Knh4     = 5.0,         # umol/L
    Y_om_o2  = 0.7,          # umol biomass / umol OM
    Y_om_no3 = 0.6,          # umol biomass / umol OM
    Y_hs     = 0.5,          # umol biomass / umol HS
    r_o2     = 6.625,        # O2:OM stoichiometric ratio (C:N = 6.625, 1:1 O2 to CH2O)
    r_no3    = 5.3,          # NO3:OM stoichiometric ratio (C:N = 6.625, 0.8:1 NO3 to CH2O)
    r_hs     = 1.6,          # 5 HS: 8 NO3 stoichiometric ratio (converting from hs to no3)
    r_o2hs   = 2,            # O2 used to oxidize h2s
    r_nh4om  = 16.0,          # NH4:OM released from oxidation of OM
    r_o2nh4   = 2,         # O2:NH4 used to oxidize NH4 to NO3
    m        = 0.05 / day,    # mortality rate / s
    kso4  = 0.005357 / day,    # sulfide oxidation rate / s * g^2 (prokopkin 2010)
    knit  = 0.5 / day        # nitrification rate umol / L * d
)

# parameters for sources
gas = (kw   = 0.15 / day,       # piston velocity (m s⁻¹)
       Osat = 250.0)           # O₂ saturation (mmol m⁻³)


# ---------------- diffusivity ---------------- 
const Kml = 1e-2     # mixed layer diffusivity (m^2 s^-1)
const Kdeep = 1e-5   # deep pond diffusivity (m^2 s^-1)
const hml = 3        # mixed layer depth (m)
const dml = 1        # mixed layer thickness (m)

κ(z, t) = Kdeep + (Kml - Kdeep) * (1 + tanh((z + hml) / dml)) / 2

closure = VerticalScalarDiffusivity(VerticallyImplicitTimeDiscretization(), κ = (O2 = κ, NO3 = κ, OM = κ, HS = κ, NH4 = κ, Bae = 1e-6, Ban = 1e-6, Bauto = 1e-6))


# ---------------- forcing ---------------- 

# Max OM for source function
const om_s = 3 / day            # umol N / L / s
const no3_s = 1.5 / day         # umol NO3 / L / s
const nh4_ox_threshold = 5      # umol / L
const F0 = 5                   # umol / m2 * d (export flux at bottom of photic zone)
const b = 0.5                   # martin flux attentuation coefficient
const z0 = 3                    # m (depth of bottom of photic zone)
const d = 0.05 / day                # / s (dilution rate for no3 in groundwater)

# depth-dependent sources for OM and NO3 (umol N / L / s)
@inline function om_source(z)
    # If flux is below export depth, calculate om flux using martin curve
    # use the derivative of the martin curve to calculate how much om is available for remin in each box
    depth = -z
    if (depth > z0)        # only add om to boxes below export depth
        flux = (b * F0 / z0) * (depth / z0) ^ (-b - 1)
    else
        flux = 0
    end

    return flux / day
end

@inline function no3_source(z)
    depth = -z
    # return 50 * exp(-0.5 * depth)      # exponential version
    return 50 * log10(0.5 * depth)
end

# forcing functions with sources and sinks
@inline function o2_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    o2  = max(model_fields.O2[i, j, k],  0.0)
    om  = max(model_fields.OM[i, j, k],  0.0)
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    nh4 = max(model_fields.NH4[i, j, k], 0.0)
    hs  = max(model_fields.HS[i, j, k],  0.0)
    bae = max(model_fields.Bae[i, j, k], 0.0)

    # Michaelis menten terms
    mm_om  = om  / (om  + p.Kom)
    mm_o2  = o2  / (o2  + p.Ko2)
    mm_no3 = no3 / (no3 + p.Kno3)
    mm_nh4  = nh4  / (nh4  + p.Knh4)

    # uptake rate
    q_om_ae = p.Vmax_o2 * min(mm_om, mm_o2)
    R_nit = p.knit * min(mm_nh4, mm_o2)

    # calculate the effect on O2 concentrations in the grid square
    o2_uptake = -q_om_ae * p.r_o2 * bae - p.r_o2hs * p.kso4 * o2 * hs - 2 * R_nit

    return o2_uptake
end

@inline function no3_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    o2 = max(model_fields.O2[i, j, k], 0.0)
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    om  = max(model_fields.OM[i, j, k],  0.0)
    nh4 = max(model_fields.NH4[i, j, k], 0.0)
    hs  = max(model_fields.HS[i, j, k],  0.0)
    ban = max(model_fields.Ban[i, j, k], 0.0)
    bauto = max(model_fields.Bauto[i, j, k], 0.0)

    # Michaelis menten terms
    mm_om  = om  / (om  + p.Kom)
    mm_o2  = o2  / (o2  + p.Ko2)
    mm_no3 = no3 / (no3 + p.Kno3)
    mm_nh4 = nh4 / (nh4 + p.Knh4)
    mm_hs = hs / (hs + p.Khs)

    # uptake rate
    q_om_an = p.Vmax_no3 * min(mm_om, mm_no3)
    R_nit = p.knit * min(mm_nh4, mm_o2)
    q_hs = p.Vmax_hs * min(mm_hs, mm_no3)

    # no3 supply from depth-dependent source
    z = znode(i, j, k, grid, Center(), Center(), Center())
    source = d * (no3_source(z) - no3)
    #ox_source = (o2 > nh4_ox_threshold) ? no3_s : 0.0

    # calculate the effect on NO3 concentrations in the grid square
    # (AI suggested) include no3 assimilated by autotroph in addition to no3 used as e acceptor
    no3_uptake = -q_om_an * p.r_no3 * ban - q_hs * (p.r_hs + p.Y_hs) * bauto + source + R_nit
    # N from remin: (ban + bae + bauto) * p.m

    return no3_uptake
end

@inline function om_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    o2  = max(model_fields.O2[i, j, k],  0.0)
    om  = max(model_fields.OM[i, j, k],  0.0)
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    bae = max(model_fields.Bae[i, j, k], 0.0)
    ban = max(model_fields.Ban[i, j, k], 0.0)
    bauto = max(model_fields.Bauto[i, j, k], 0.0)

    # Michaelis menten terms
    mm_om  = om  / (om  + p.Kom)
    mm_o2  = o2  / (o2  + p.Ko2)
    mm_no3 = no3 / (no3 + p.Kno3)

    # uptake rate
    q_om_ae = p.Vmax_o2 * min(mm_om, mm_o2)
    q_om_an = p.Vmax_no3 * min(mm_om, mm_no3)

    # mortality
    mort = p.m * (bae + ban + bauto)

    # om supply from depth-dependent source
    z = znode(i, j, k, grid, Center(), Center(), Center())
    source = om_source(z)

    # calculate the effect on OM concentrations in the grid square
    om_uptake = -q_om_ae * bae - q_om_an * ban + source + mort
    return om_uptake
end

@inline function hs_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    o2 = max(model_fields.O2[i, j, k], 0.0)
    hs = max(model_fields.HS[i, j, k], 0.0)
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    bauto = max(model_fields.Bauto[i, j, k], 0.0)

    # Michaelis menten terms
    mm_hs  = hs  / (hs  + p.Khs)
    mm_no3 = no3 / (no3 + p.Kno3)

    # uptake rate
    q_hs = p.Vmax_hs * min(mm_hs, mm_no3)

    # calculate the effect on HS concentrations in the grid square
    hs_uptake = -q_hs * bauto - p.kso4 * hs * o2
    return hs_uptake
end

@inline function nh4_forcing(i, j, k, grid, clock, model_fields, p)
    # get nutrient concentrations at each grid point
    o2 = max(model_fields.O2[i, j, k], 0.0)
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    om = max(model_fields.OM[i, j, k], 0.0)
    nh4 = max(model_fields.NH4[i, j, k], 0.0)
    bae = max(model_fields.Bae[i, j, k], 0.0)
    ban = max(model_fields.Ban[i, j, k], 0.0)

    # Michaelis menten terms
    mm_nh4  = nh4  / (nh4  + p.Knh4)
    mm_o2 = o2 / (o2 + p.Ko2)
    mm_no3 = no3 / (no3 + p.Kno3)
    mm_om = om / (om + p.Kom)

    # uptake rate
    R_nit = p.knit * min(mm_nh4, mm_o2)
    q_om_ae = p.Vmax_o2 * min(mm_om, mm_o2)
    q_om_an = p.Vmax_no3 * min(mm_om, mm_no3)

    # calculate the effect on NH4 concentrations in the grid square
    nh4_uptake = (1 - p.Y_om_o2) * q_om_ae * bae + (1 - p.Y_om_no3) * q_om_an * ban - R_nit
    return nh4_uptake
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
    no3 = max(model_fields.NO3[i, j, k], 0.0)
    bauto = max(model_fields.Bauto[i, j, k], 0.0)

    # Michaelis menten terms
    mm_hs  = hs  / (hs  + p.Khs)
    mm_no3 = no3 / (no3 + p.Kno3)

    # uptake rate
    q_hs = p.Vmax_hs * min(mm_hs, mm_no3)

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
           NH4 = Forcing(nh4_forcing, discrete_form = true, parameters=bgc),
           Bae = Forcing(bae_forcing, discrete_form = true, parameters=bgc),
           Ban = Forcing(ban_forcing, discrete_form = true, parameters=bgc),
           Bauto = Forcing(bauto_forcing, discrete_form = true, parameters=bgc))

# ---------------- boundary conditions ---------------- 
@inline air_pond_O2(i, j, grid, clock, fields, p) =
    @inbounds p.kw * (fields.O2[i, j, grid.Nz] - p.Osat)

closed = FluxBoundaryCondition(0)
hs_flux = FluxBoundaryCondition(10 / day)

O2_bcs = FieldBoundaryConditions(top    = FluxBoundaryCondition(air_pond_O2, discrete_form = true, parameters = gas),
                                bottom = closed)
HS_bcs = FieldBoundaryConditions(top = closed, bottom = hs_flux)
NO3_bcs = FieldBoundaryConditions(top = closed, bottom = closed)
NH4_bcs = FieldBoundaryConditions(top = closed, bottom = closed)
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
                                    tracers = (:O2, :NO3, :OM, :HS, :Bae, :Ban, :Bauto, :NH4),
                                    closure,
                                    forcing,
                                    boundary_conditions = (O2 = O2_bcs, NO3 = NO3_bcs, OM = OM_bcs, HS = HS_bcs, Bae = Bae_bcs, Ban = Ban_bcs, Bauto = Bauto_bcs, NH4 = NH4_bcs))

# ---------------- initial conditions ---------------- 
N0(z) = 50 * exp(-0.4 * -z)
O20(z) = gas.Osat * exp(1) ^ (0.5 * z)
HS0(z) = 150 * exp(1) ^ (2 * -(15 - (-z)))

set!(model,
    O2  = O20,          # umol / L
    NO3 = N0,           # umol / L
    OM  = 0,            # umol N / L
    HS  = HS0,          # umol / L
    NH4 = 0,
    Bae = z -> z > -depth/2 ? 0.1 : 0.0,          # umol N / L
    Ban = z -> z < -depth/2 ? 0.1 : 0.0,          # umol N / L
    Bauto = z -> z < -depth/2 ? 0.1 : 0.0         # umol N / L
)

#set!(model,
#    O2  = O20,          # umol / L
#    NO3 = 0,           # umol / L
#    OM  = 0,        # umol N / L
#    HS  = 0,          # umol N / L
#    Bae = 0,          # umol N / L
#    Ban = 0,          # umol N / L
#    Bauto = 0         # umol N / L
#)

# ---------------- diagnostics ---------------- 
simulation = Simulation(model, Δt = 10minutes, stop_time = 1000days)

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
NH4t = FieldTimeSeries("three_layer_column.jld2", "NH4")
Baet = FieldTimeSeries("three_layer_column.jld2", "Bae")
Bant = FieldTimeSeries("three_layer_column.jld2", "Ban")
Bautot = FieldTimeSeries("three_layer_column.jld2", "Bauto")
t = O2t.times ./ day
keep = findall(>=(0), t)      # throw out the first 100 days of the simulation
tk = t[keep]
z = znodes(O2t)


# Resource Heatmap
fig1 = Figure(size = (900, 900))

# Get maximum of each time series for plotting
o2_max = maximum(interior(O2t, 1, 1, :, :))
no3_max = maximum(interior(NO3t, 1, 1, :, :))
om_max = maximum(interior(OMt, 1, 1, :, :))
hs_max = maximum(interior(HSt, 1, 1, :, :))
nh4_max = maximum(interior(NH4t, 1, 1, :, :))
bae_max = maximum(interior(Baet, 1, 1, :, :))
ban_max = maximum(interior(Bant, 1, 1, :, :))
bauto_max = maximum(interior(Bautot, 1, 1, :, :))

for (row, (f, name, rng, tks)) in enumerate((
        (O2t,  "O₂ (umol / L)",   (0, o2_max), [0, round(o2_max/50, digits=2), round(o2_max/10, digits=2), round(o2_max/2, digits=2), round(o2_max, RoundDown, digits=2)]),
        (NO3t, "NO₃ (umol / L)",  (0, no3_max), [0, round(no3_max/50, digits=2), round(no3_max/10, digits=2), round(no3_max/2, digits=2), round(no3_max, RoundDown, digits=2)]),
        (OMt,  "OM (umol N / L)", (0, om_max), [0, round(om_max/50, digits=2), round(om_max/10, digits=2), round(om_max/2, digits=2), round(om_max, RoundDown, digits=2)]),
        (HSt,  "HS (umol N / L)", (0, hs_max),  [0, round(hs_max/50, digits=2), round(hs_max/10, digits=2), round(hs_max/2, digits=2), round(hs_max, RoundDown, digits=2)]),
        (NH4t, "NH₄ (umol N / L)", (0, nh4_max), [0, round(nh4_max/50, digits=2), round(nh4_max/10, digits=2), round(nh4_max/2, digits=2), round(nh4_max, RoundDown, digits=2)])))

    cmap = cgrad(:gnuplot, scale = :log10)
    ax = Axis(fig1[row, 1], xlabel = "time (days)", ylabel = "z (m)", title = name)
    hm = heatmap!(ax, tk, z, interior(f, 1, 1, :, keep)', colormap = cmap,
                  colorscale = Makie.pseudolog10, colorrange = rng)

    Colorbar(fig1[row, 2], hm, ticks = (tks, string.(tks)))
end

save("three_layer_column_chem.png", fig1)

# Bio heatmap
fig2 = Figure(size = (900, 900))

for (row, (f, name, rng, tks)) in enumerate((
        (Baet,  "Bae (umol N / L)",   (0, bae_max), [0, round(bae_max/50, digits=2), round(bae_max/10, digits=2), round(bae_max/2, digits=2), round(bae_max, RoundDown, digits=2)]),
        (Bant, "Ban (umol N / L)",  (0, ban_max), [0, round(ban_max/50, digits=2), round(ban_max/10, digits=2), round(ban_max/2, digits=2), round(ban_max, RoundDown, digits=2)]),
        (Bautot,  "Bauto (umol N / L)", (0, bauto_max), [0, round(bauto_max/50, digits=2), round(bauto_max/10, digits=2), round(bauto_max/2, digits=2), round(bauto_max, RoundDown, digits=2)])))

    cmap = cgrad(:gnuplot, scale = :log10)
    ax = Axis(fig2[row, 1], xlabel = "time (days)", ylabel = "z (m)", title = name)
    hm = heatmap!(ax, tk, z, interior(f, 1, 1, :, keep)', colormap = cmap,
                  colorscale = Makie.pseudolog10, colorrange = rng)

    Colorbar(fig2[row, 2], hm, ticks = (tks, string.(tks)))
end

save("three_layer_column_bio.png", fig2)