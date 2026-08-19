### A Pluto.jl notebook ###
# v0.20.10

using Markdown
using InteractiveUtils

# ╔═╡ ae7858fa-48b5-45f5-b1b9-0c54dff46685
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "ae7858fa-48b5-45f5-b1b9-0c54dff46685"
begin
    import Pkg
    # Activates the project environment where the notebook file lives
    Pkg.activate("/home/ahochroth/research/siders_sim")

    using Plots
    using DifferentialEquations
    using DiffEqCallbacks
    using DataFrames
end

# ╔═╡ 7a7fd85e-c184-43fe-98b2-5b961672d2ba
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "7a7fd85e-c184-43fe-98b2-5b961672d2ba"
function competition_chemostat!(du, u, p, t)
    # Unpack state variables and parameters
    o2, no3, om, Bae, Ban = u
    o2_in, no3_in, om_in, umax_ae, umax_an, Ko2, Kno3, Kom, d = p

    # Michaelis Menten dynamics for each resource
    mm_om = om / (om + Kom)
    mm_no3 = no3 / (no3 + Kno3)
    mm_o2 = o2 / (o2 + Ko2)

    # Use Liebig law of minimum to decide which resource the microbe is using
    uae = umax_ae * min(mm_om, mm_o2)
    uan = umax_an * min(mm_om, mm_no3)

    # Obligate anaerobe inhibited by O2 (ai recommended)
    #o2_inhib = Ko2 / (o2 + Ko2)

    # Dynamical equations
    du[1] = do2 = d*(o2_in - o2) - uae * Bae
    du[2] = dno3 = d*(no3_in - no3) - uan * Ban
    du[3] = dom = d*(om_in - om) - (uae * Bae + uan * Ban)
    du[4] = dBae = (uae * Bae) - (d * Bae)
    du[5] = dBan = (uan * Ban) - (d * Ban)
end

# ╔═╡ 04ad3faf-c499-475e-b684-766e6eeb9288
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "04ad3faf-c499-475e-b684-766e6eeb9288"
## Simulation ##

begin 
    # Params
    # Ai suggested for now
    p = [
        0,             # o2_in, concentration of O2 in source (umol/L)
        25,             # no3_in, concentration of NO3 in source (umol/L)
        10,           # om_in, concentration of OM in source (umol/L C)
        0.40,          # umax_ae, max growth rate of aerobe (hr^-1)
        0.25,          # umax_an, max growth rate of anaerobe (hr^-1)
        5,             # Ko2, half saturation constant for O2 for both microbes (umol/L)
        3,             # Kno3, half saturation constant for NO3 for both microbes (umol/L)
        5,             # Kom, half saturation constant for OM for both microbes (umol/L)
        0.05           # Dilution rate (hr^-1)
    ]

    # Initial conditions
    # Resources (umol/L)
    # Biomass (umol C / L) -- maybe units of N (most common limiting factor)
    u0 = [10, 10, 10, 0.5, 0.5]

    tspan = (0.0, 500.0) # hours

    # Set termination condition for when system reaches steady state
    ss_stop = TerminateSteadyState(1e-6, 1e-6)  # abstol, reltol
end

# ╔═╡ e8556278-0f95-4b8f-a8ff-b48c1016109b
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "e8556278-0f95-4b8f-a8ff-b48c1016109b"
## Set up and run simulation

begin
    func = ODEFunction(competition_chemostat!, sys = SciMLBase.SymbolCache([:O2, :NO3, :OM, :Aerobe, :Anaerobe])) # Label output dataframe
    prob = ODEProblem(func, u0, tspan, p)
    sol = solve(prob, callback = ss_stop)

    # Save results to dataframe
    df = DataFrames.DataFrame(sol)
    #print(df)

    # Plot the dynamics
    Plots.plot(sol, label = ["O2" "NO3" "OM" "Aerobe" "Anaerobe"])
end

# ╔═╡ Cell order:
# ╠═ae7858fa-48b5-45f5-b1b9-0c54dff46685
# ╠═7a7fd85e-c184-43fe-98b2-5b961672d2ba
# ╠═04ad3faf-c499-475e-b684-766e6eeb9288
# ╠═e8556278-0f95-4b8f-a8ff-b48c1016109b
