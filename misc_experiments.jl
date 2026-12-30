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
include("steady_state.jl")


# ---------------- experiment setup ---------------- 
# biogeochemical parameters
bgc = (
    Vmax_o2  = 2 / day,    # umol O2 / umol biomass / s
    Vmax_no3 = 1 / day,    # umol NO3 / umol biomass / s
    Vmax_hs  = 2 / day,    # umol HS / umol biomass / s
    Ko2      = 2.0,          # umol/L
    Ko2_nit  = 2.0,          # umol/L
    Kom_aer  = 5.0,          # umol/L
    Kom_an   = 2.0,          # umol/L
    Kno3_an  = 5.0,          # umol/L
    Kno3_auto = 5.0,          # umol/L
    Khs      = 10.0,          # umol/L
    Y_om_o2  = 0.4,          # umol biomass / umol OM
    Y_om_no3 = 0.3,          # umol biomass / umol OM
    Y_hs     = 0.1,          # umol biomass / umol HS
    r_o2     = 6.625,        # O2:OM stoichiometric ratio (C:N = 6.625, 1:1 O2 to CH2O)
    r_no3    = 5.3,          # NO3:OM stoichiometric ratio (C:N = 6.625, 0.8:1 NO3 to CH2O)
    r_hs     = 1.6,          # 5 HS: 8 NO3 stoichiometric ratio (converting from hs to no3)
    r_o2hs   = 2,            # O2 used to oxidize h2s
    r_o2nh4   = 2,         # O2:NH4 used to oxidize NH4 to NO3
    m        = 0.05 / day,    # mortality rate / s
    gw_d  = .05 / day,        # groundwater dilution rate / s
    kw   = 0.15 / day,       # piston velocity (m s⁻¹)
    Osat = 250.0,           # O₂ saturation (mmol m⁻³)
    Kml = 1e-3,
    Kdeep = 1e-8,   # deep pond diffusivity (m^2 s^-1)
    hml = 3,        # mixed layer depth (m)
    dml = 1,         # mixed layer thickness (m)     # mixed layer diffusivity (m^2 s^-1)
    K_bio = 1e-6    # biomass diffusivity (m^2 s^-1)
)

# nutrient supply parameters (supply rates, source profiles)
supply = (
    om = (total = 3000, profile = (z; kwargs...) -> surface_decay(z; f0 = 0, kwargs...)),
    no3 = (total = 2000, profile = (z; kwargs...) -> localized(z; zs = 9.0, sig = 2.0, kwargs...)), # source of nitrate (umol / m^2 / d)
    hs_bound = 1 / day,       # sulfide boundary condition (umol / L / s)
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
    stop_time = 10000days,   # total simulation time
    printout_iter = 1000,   # timestep to printout updates
    output_iter = 1day,    # timestep to output simulation results
    depth = 15,             # m
    nz = 32,                 # number of boxes
    rtol = 1e-3,         # relative tolerance for steady state detection
    atol = 1e-4,         # absolute tolerance for steady state detection
    checks_required = 5,  # number of consecutive checks required to confirm steady state
    min_time = 100days,    # minimum simulation time before checking for steady state
    ss_iter = 10days         # interval for steady state checks
)

# ---------------- experiment execution ----------------

# Different diffusivities for biomass

bio_diffusivities = [1e-6, 1e-7, 1e-8]  # different diffusivities for biomass (m^2 s^-1)

#res = one_param_experiment(bgc, supply, ic, sim, bio_diffusivities; parameter=:K_bio, output_dir="K_bio_sweep")

#fig1, summary = plot_one_resource_sweep(res; xlabel = "Biomass diffusivity (m^2 s^-1)", savefile = "exp_figures/K_bio_sweep.png")

# Vary mixed layer diffusivities
ml_diffusivities = [1e-6, 1e-7, 1e-8]

res = one_param_experiment(bgc, supply, ic, sim, ml_diffusivities; parameter=:Kml, output_dir="Kml_sweep_low_Kdeep")

fig2, summary = plot_one_resource_sweep(res; xlabel = "Mixed layer diffusivity (m^2 s^-1)", savefile = "exp_figures/Kml_sweep_low_Kdeep.png")

# Increase f0 for exponential decay (non-normalized source) -- this one gets some 3 layer coexistence!
f0_values = 0.1:0.2:1.0

#res = run_profile_sweep(bgc, supply, ic, sim, f0_values; resource = :om, parameter=:k, output_dir="k_sweep", normalize = false)

#fig3, summary = plot_one_resource_sweep(res; xlabel = "k for exponential decay (non-normalized source)", savefile = "exp_figures/k_sweep.png")