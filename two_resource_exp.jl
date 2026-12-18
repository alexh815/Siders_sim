# ---------------- import packages ---------------- 

import Pkg
# Activates the project environment where the notebook file lives
Pkg.activate("/home/ahochroth/research/siders_sim")

# ---------------- include files ---------------- 

using Oceananigans
using Oceananigans.Units
using Oceananigans.OutputWriters
using Oceananigans.Grids: znode
using CairoMakie
using Statistics


include("simulation_function.jl")
include("supply_profiles.jl")
include("plotting_functions.jl")
include("run_sim.jl")
include("experiments.jl")

# ---------------- experiment setup ---------------- 
# biogeochemical parameters
bgc = (
    Vmax_o2  = 1 / day,    # umol O2 / umol biomass / s
    Vmax_no3 = 1 / day,    # umol NO3 / umol biomass / s
    Vmax_hs  = 1 / day,    # umol HS / umol biomass / s
    Ko2      = 5.0,          # umol/L
    Ko2_nit  = 5.0,          # umol/L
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
    knit  = 0.5 / day,        # nitrification rate umol / L * d
    gw_d  = .05 / day,        # groundwater dilution rate / s
    kw   = 0.15 / day,       # piston velocity (m s⁻¹)
    Osat = 250.0,           # O₂ saturation (mmol m⁻³)
    Kml = 1e-2,
    Kdeep = 1e-5,   # deep pond diffusivity (m^2 s^-1)
    hml = 3,        # mixed layer depth (m)
    dml = 1         # mixed layer thickness (m)     # mixed layer diffusivity (m^2 s^-1)
)

# nutrient supply parameters (supply rates, source profiles)
supply = (
    om = (total = 20000, profile = flat), # source of organic matter (umol / m^2 / d)
    no3 = (total = 5000, profile = flat), # source of nitrate (umol / m^2 / d)   
    hs_bound = 2 / day,       # sulfide boundary condition (umol / L / s)
)

# Initial conditions
ic = (
    O2 = 250.0,    # umol / L
    NO3 = 50,    # umol / L
    OM = 0,     # umol / L
    HS = 0.5,      # umol / L
    Bae = 0.1,     # umol / L
    Ban = 0.1,     # umol / L
    Bauto = 0.1    # umol / L
)

# simulation parameters
sim = (
    dt = 10minutes,    # time step for the simulation
    stop_time = 365days,   # total simulation time
    printout_iter = 1000,   # timestep to printout updates
    output_iter = 1day,    # timestep to output simulation results
    depth = 15,     # m
    nz = 32         # number of boxes
)

output_file = "no3_supply_exp.jld2"

# Supply experiment parameters

om_values = [500, 20000] # umol / m^2 / d
no3_values = [500, 20000] # umol / m^2 / d

res = two_resource_experiment(bgc, supply, ic, sim; resource1 = :om, resource2 = :no3, values1 = om_values, 
                              values2 = no3_values, output_dir = "experiments")

res

fig1, relative = plot_two_resource_relative(res; window_days=30, savefile="two_resource_relative_test.png", threshold_integrated=0.1)
fig2, center = plot_two_resource_center(res; window_days=30, savefile="two_resource_center_test.png", threshold_integrated=0.1)