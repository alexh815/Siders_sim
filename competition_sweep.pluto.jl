### A Pluto.jl notebook ###
# v0.20.10

using Markdown
using InteractiveUtils

# ╔═╡ ca1d42d8-4140-4978-ae0c-f42637185e1e
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "ca1d42d8-4140-4978-ae0c-f42637185e1e"
begin
    import Pkg
    # Activates the project environment where the notebook file lives
    Pkg.activate("/home/ahochroth/research/siders_sim")

    using Plots
    using DifferentialEquations
    using DiffEqCallbacks
    using DataFrames
end

# ╔═╡ 44aa6ba6-ee16-4f2a-b81e-5de3e6a168b5
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "44aa6ba6-ee16-4f2a-b81e-5de3e6a168b5"
## Chemostat version of system ##

begin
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

    # Instantiate function
    func = ODEFunction(competition_chemostat!, sys = SciMLBase.SymbolCache([:O2, :NO3, :OM, :Aerobe, :Anaerobe]))
end

# ╔═╡ eac5aedc-2f16-47d9-9ded-e2739ef8888e
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "eac5aedc-2f16-47d9-9ded-e2739ef8888e"
# Set up parameters and initial conditions

begin
    # time
    tspan = (0.0, 500.0)

    # initial conditions
    u0 = [1, 1, 10, 0.1, 0.1]    # O2, NO3, OM, Bae, Ban

    # params
    p = [
        25,             # o2_in, concentration of O2 in source (umol/L)
        25,             # no3_in, concentration of NO3 in source (umol/L)
        10,           # om_in, concentration of OM in source (umol/L C)
        0.40,          # umax_ae, max growth rate of aerobe (day^-1)
        0.30,          # umax_an, max growth rate of anaerobe (day^-1)
        5,             # Ko2, half saturation constant for O2 for both microbes (umol/L)
        1,             # Kno3, half saturation constant for NO3 for both microbes (umol/L)
        3,             # Kom, half saturation constant for OM for both microbes (umol/L)
        0.05           # Dilution rate (day^-1)
    ]

    # Set up Steady State stopping condition
    ss_cb = TerminateSteadyState(1e-8, 1e-6; min_t = 50.0)
end

# ╔═╡ 0a10ae1b-4c7a-4cde-8f2a-a69adebb8b58
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "0a10ae1b-4c7a-4cde-8f2a-a69adebb8b58"
## OM sweep with fixed NO3/O2 ##

begin
    no3_fixed = 5.0
    o2_fixed = 6.0

    # Set up sweep over OM 
    om_sweep = range(0.5, 30, length = 50)

    # Dataframe to hold results
    exp_result = DataFrames.DataFrame(
        om_supply = Float64[],
        om_final = Float64[],
        no3_final = Float64[],
        Bae = Float64[],
        Ban = Float64[],
        biomass_ratio = Float64[],
        supply_ratio = Float64[]  # OM:NO3 ratio
    )

    # Run the sweep
    for om in om_sweep
        # set up parameters with sweep conditions
        p_current = copy(p)
        p_current[1] = o2_fixed
        p_current[2] = no3_fixed
        p_current[3] = om

        # rebuild and solve problem
        prob = ODEProblem(func, u0, tspan, p_current)
        sol = solve(prob, callback = ss_cb)
        u = sol.u[end]

        # add results to dataframe
        push!(exp_result, (om, u[3], u[2], u[4], u[5], u[4]/u[5], om/o2_fixed))
    end
end

# ╔═╡ 8eb736e0-decd-46d9-b5d2-101c71ade28a
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "8eb736e0-decd-46d9-b5d2-101c71ade28a"
## Plot 1 - Competitive Outcomes ##

begin
    plt1 = Plots.plot(exp_result.supply_ratio, exp_result.Bae,
        label     = "Aerobe",
        color     = :steelblue,
        linewidth = 2,
        xlabel    = "OM : NO3 supply ratio",
        ylabel    = "Steady-state biomass (umol N/L)",
        title     = "Competitive outcome vs resource supply ratio",
        legend    = :right,
        framestyle = :box)
    Plots.plot!(plt1, exp_result.supply_ratio, exp_result.Ban,
        label     = "Anaerobe",
        color     = :firebrick,
        linewidth = 2)
    Plots.vline!(plt1, [exp_result.supply_ratio[argmin(abs.(exp_result.Bae .- exp_result.Ban))]],
        label     = "Crossover",
        color     = :gray,
        linestyle = :dash,
        linewidth = 1)
end

# ╔═╡ 96bafd85-7459-4590-870e-cf221037f752
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "96bafd85-7459-4590-870e-cf221037f752"
## Sweep over o2 and no3 ##

begin
    # Set up sweeps
    o2_sweep  = range(0.5, 25.0, length=30)
    no3_sweep = range(0.1, 20.0, length=30)
    #om_sweep2 = range(0.1, 10.0, length=30)
    #no3_fixed = 10
    om_fixed = 30

    # Set up matrix
    ratio_grid = zeros(length(o2_sweep), length(no3_sweep))

    # Run nested sweep
    for (i, o2) in enumerate(o2_sweep)
        for (j, no3) in enumerate(no3_sweep)
            # Set up the parameters for the current conditions
            p_current = copy(p)
            p_current[1] = o2 
            p_current[2] = no3
            p_current[3] = om_fixed

            # rebuild and solve problem
            prob = ODEProblem(func, u0, tspan, p_current)
            sol = solve(prob, callback = ss_cb)
            u = sol.u[end]
            
            # Clamp to avoid log(0); add small epsilon
            ratio_grid[i, j] = log10((u[4] + 1e-6) / (u[5] + 1e-6))
        end
    end
end

# ╔═╡ 2640a1c0-0e7b-419d-a4c7-1a0339f34a24
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "2640a1c0-0e7b-419d-a4c7-1a0339f34a24"
## Plot 2: Biomass ratio heatmap ##

begin
    plt2 = Plots.heatmap(
        collect(no3_sweep),
        collect(o2_sweep),
        ratio_grid,
        xlabel    = "NO3 supply (umol/L)",
        ylabel    = "O2 supply (umol/L)",
        title     = "log10(Aerobe / Anaerobe) at steady state",
        color     = :RdBu,        # red = aerobe dominates, blue = anaerobe dominates
        clims     = (-2, 2),      # symmetric around 0 = coexistence
        colorbar_title = "log10(Bae/Ban)")
    Plots.contour!(plt2,
        collect(no3_sweep),
        collect(o2_sweep),
        ratio_grid,
        levels    = [0.0],        # the coexistence boundary
        color     = :black,
        linewidth = 1.5,
        linestyle = :dash,
        label     = "")
end

# ╔═╡ d9cf9bec-2831-4271-9685-e77a3ffe05c5
# ╠═╡ show_logs = false
# ╠═╡ pluto_cell_id = "d9cf9bec-2831-4271-9685-e77a3ffe05c5"
## Plot 3: Representative Dynamics ##

begin
    # Pick representative params
    scenarios = [
        (label = "Aerobe dominated",   o2_in = 12.0, no3_in = 1.0, om_in = 10.0),
        (label = "Coexistence",        o2_in = 6.0,  no3_in = 4.0, om_in = 10.0),
        (label = "Anaerobe dominated", o2_in = 1.0,  no3_in = 9.0, om_in = 10.0),
    ]

    tspan_dyn = (0.0, 1000.0)  
    state_labels = ["O2" "NO3" "OM" "Aerobe" "Anaerobe"]
    state_colors = [:skyblue :darkgreen :sienna :steelblue :firebrick]

    # Keep this collection flat
    plots_all = []

    for sc in scenarios
        p_current = copy(p)
        p_current[1] = sc.o2_in
        p_current[2] = sc.no3_in
        p_current[3] = sc.om_in

        # rebuild and solve problem
        prob = ODEProblem(func, u0, tspan_dyn, p_current) # Fixed tspan -> tspan_dyn variable mismatch
        sol = solve(prob, callback = ss_cb)

        # ── EXTRACT DATA ARRAYS TO ESCAPE WRONG RECIPE OVERRIDES ──────────────
        # sol.t gets your time axis
        # sol[idxs, :]' gets the matching state variable data columns
        
        # Panel A: biomass only
        pa = Plots.plot(sol.t, sol[[4,5], :]',
            label     = ["Aerobe" "Anaerobe"],
            color     = [:steelblue :firebrick],
            linewidth = 2,
            xlabel    = "Time (d)",
            ylabel    = "Biomass (umol N/L)",
            title     = "$(sc.label): Biomass",
            legend    = :right,
            framestyle = :box)

        # Panel B: resources only
        pb = Plots.plot(sol.t, sol[[1,2,3], :]',
            label     = ["O2" "NO3" "OM"],
            color     = [:skyblue :darkgreen :sienna],
            linewidth = 2,
            linestyle = [:solid :dash :dot],
            xlabel    = "Time (d)",
            ylabel    = "Concentration (umol/L)",
            title     = "$(sc.label): Resources",
            legend    = :right,
            framestyle = :box)

        # Append flat panels directly
        push!(plots_all, pa)
        push!(plots_all, pb)
    end

    # ── Force the final layout with absolute dimensions ────────────────────────
    fig = Plots.plot(plots_all..., layout=(3,2), size=(1100,950),
                    left_margin=6Plots.mm, bottom_margin=6Plots.mm)
    fig
end

# ╔═╡ Cell order:
# ╠═ca1d42d8-4140-4978-ae0c-f42637185e1e
# ╠═44aa6ba6-ee16-4f2a-b81e-5de3e6a168b5
# ╠═eac5aedc-2f16-47d9-9ded-e2739ef8888e
# ╠═0a10ae1b-4c7a-4cde-8f2a-a69adebb8b58
# ╠═8eb736e0-decd-46d9-b5d2-101c71ade28a
# ╠═96bafd85-7459-4590-870e-cf221037f752
# ╠═2640a1c0-0e7b-419d-a4c7-1a0339f34a24
# ╠═d9cf9bec-2831-4271-9685-e77a3ffe05c5
