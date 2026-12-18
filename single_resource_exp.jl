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
    Vmax_no3 = 0.6 / day,    # umol NO3 / umol biomass / s
    Vmax_hs  = 0.6 / day,    # umol HS / umol biomass / s
    Ko2      = 5.0,          # umol/L
    Ko2_nit  = 5.0,          # umol/L
    Kom      = 5.0,          # umol/L
    Kno3     = 5.0,         # umol/L
    Khs      = 5.0,         # umol/L
    Knh4     = 5.0,         # umol/L
    Y_om_o2  = 0.7,          # umol biomass / umol OM
    Y_om_no3 = 0.7,          # umol biomass / umol OM
    Y_hs     = 0.7,          # umol biomass / umol HS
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
    Kml = 1e-5,
    Kdeep = 1e-7,   # deep pond diffusivity (m^2 s^-1)
    hml = 3,        # mixed layer depth (m)
    dml = 1         # mixed layer thickness (m)     # mixed layer diffusivity (m^2 s^-1)
)

# nutrient supply parameters (supply rates, source profiles)
supply = (
    om = (total = 500, profile = surface_decay), # source of organic matter (umol / m^2 / d)
    no3 = (total = 2000, profile = z -> localized(z; zs = 10, sig = 0.2)), # source of nitrate (umol / m^2 / d)   
    hs_bound = 2 / day,       # sulfide boundary condition (umol / L / s)
)

# Initial conditions
ic = (
    O2 = 0,    # umol / L
    NO3 = 0,    # umol / L
    OM = 0,     # umol / L
    HS = 0,      # umol / L
    Bae = 0.1,     # umol / L
    Ban = 0.1,     # umol / L
    Bauto = 0.1    # umol / L
)

# simulation parameters
sim = (
    dt = 10minutes,         # time step for the simulation
    stop_time = 3000days,   # total simulation time
    printout_iter = 1000,   # timestep to printout updates
    output_iter = 1day,    # timestep to output simulation results
    depth = 15,             # m
    nz = 32,                 # number of boxes
    rtol = 1e-3,         # relative tolerance for steady state detection
    atol = 1e-6,         # absolute tolerance for steady state detection
    checks_required = 5,  # number of consecutive checks required to confirm steady state
    min_time = 100days,    # minimum simulation time before checking for steady state
    ss_iter = 10days         # interval for steady state checks
)

#plot_supply_profiles(supply, sim; savefile="localized_supply_profiles.png")

output_file = "no3_supply_exp.jld2"

#run_sim(bgc, supply, ic, sim, output_file)
#f1 = plot_biomass_profiles("no3_supply_exp.jld2"; savefile="test_biomass_profile.png")
#f2 = plot_resource_profiles("no3_supply_exp.jld2"; savefile="test_resource_profile.png")

# NO3 supply experiment parameters

no3_values = [5000] # umol / m^2 / d

res = one_resource_experiment(bgc, supply, ic, sim; resource = :no3, values = no3_values, output_dir = "experiments")


#fig1, summary = plot_one_resource_sweep(res, window_days=30, xlabel="NO3 supply", savefile="no3_sweep_test.png")

# OM supply experiment parameters

#om_values = [500, 1000, 5000, 10000, 15000] # umol / m^2 / d

#res = one_resource_experiment(bgc, supply, ic, sim; resource = :om, values = om_values, output_dir = "experiments")

#fig1, summary = plot_one_resource_sweep(res, window_days=30, xlabel="OM supply", savefile="om_sweep_test.png")



# TO DO
# find a good base case, using simple supply profile (exponential)
# C shape supply
# Depth sweep
# Sweep over parameter of resource curve
# profile shape sweep