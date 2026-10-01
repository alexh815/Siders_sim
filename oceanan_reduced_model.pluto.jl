### A Pluto.jl notebook ###
# v0.20.10

using Markdown
using InteractiveUtils

# ╔═╡ eff9a4b4-69fd-40bb-b51e-dd2993e6a2d4
begin
    import Pkg
    # Activates the project environment where the notebook file lives
    Pkg.activate("/home/ahochroth/research/siders_sim")

    using Oceananigans
    using Oceananigans.Units
    using Oceananigans.OutputWriters
    using CairoMakie
    using Plots
    using Printf
    using JLD2
    using DataFrames
end

# ╔═╡ d1acfe9b-95ea-4c76-9ff3-94b3b3217dab
begin
    oned_grid = RectilinearGrid(size=32, z=(-15.0, 0.0), topology=(Flat, Flat, Bounded))
end

# ╔═╡ 42a8d188-f5ae-46d1-8b60-832aa4326221
# Parameters
# per day rates causing blow-ups, convert to seconds

begin
    # convert per-day rates to per-second rates
    per_day = 1 / 86400

    bio_params = (
        Vmax_o2  = 1.5 * per_day,    # umol OM / umol biomass / s
        Ko2      = 5.0,    # umol/L
        Kom      = 7.0,    # umol/L
        Y_om_o2  = 0.4,    # umol biomass / umol OM
        r_o2     = 1.0,    # stoichiometric ratio
        m        = 0.05 * per_day,    # mortality rate / s
        om_source = 1.0 * per_day,    # umol OM / L / s
    )
end

# ╔═╡ eb114022-5354-460e-9b25-16930a91863a
# Forcing functions
# Forcing functions are only the uptake or creation of the nutrients/bacteria
# No bc fluxes here- just sources created at each grid point

begin
    function om_forcing(z, t, OM, Bae, params)
        # get nutrient concentrations at each grid point
        om  = max(OM,  0.0)
        bae = max(Bae, 0.0)

        # Michaelis menten terms
        mm_om  = om  / (om  + params.Kom)

        # uptake rate
        q_om_ae = params.Vmax_o2 * mm_om

        # calculate the effect on OM concentrations in the grid square
        om_change = params.om_source - q_om_ae * bae

        return om_change
    end

    function bae_forcing(z, t, OM, Bae, params)
        # get nutrient concentrations at each grid point
        om  = max(OM,  0.0)
        bae = max(Bae, 0.0)

        # Michaelis menten terms
        mm_om  = om  / (om  + params.Kom)

        # uptake rate
        q_om_ae = params.Vmax_o2 * mm_om

        # growth rate
        u_ae = params.Y_om_o2 * q_om_ae

        # change in microbial biomass
        bae_change = u_ae * bae - params.m * bae

        return bae_change
    end

end

# ╔═╡ 3c3dcfa9-80d1-4a6d-913f-60b490fb4812
begin
    om_f = Forcing(om_forcing, field_dependencies=(:OM, :Bae), parameters=bio_params)
    bae_f = Forcing(bae_forcing, field_dependencies=(:OM, :Bae), parameters=bio_params)
end

# ╔═╡ 6a02ac34-3507-4eea-b3ee-84c4588af455
# Set diffusivity

begin
    K = 1e-4        # m^2/s, weak diffusivity = stratified
end

# ╔═╡ fb3b08a6-1caf-4cc8-b86f-ecda289311c7
# Define the model

begin
    model = NonhydrostaticModel(
        oned_grid,
        tracers = (:OM, :Bae),
        forcing = (OM = om_f, Bae = bae_f),
        closure = ScalarDiffusivity(κ = K)
    )
end

# ╔═╡ dc8949e4-5a93-40e5-a6fc-e3905a0e1e46
# Initial conditions
# homogeneous throughout the water column

begin
    set!(model,
        OM  = 100.0,        # uM
        Bae = 0.1           # uM
    )
end

# ╔═╡ 8458b61a-a666-469f-a027-767b25e59b2a
# compute diagnostics to figure out what is going on

begin
    # Define functions that compute the diagnostic fields cell-by-cell
    function compute_mm_om(i, j, k, grid, OM, Bae, params)
        om = max(0.0, @inbounds OM[i, j, k])
        return om / (om + params.Kom)
    end

    function compute_q_om_ae(i, j, k, grid, OM, Bae, params)
        om = max(0.0, @inbounds OM[i, j, k])
        mm_om = om / (om + params.Kom)
        return params.Vmax_o2 * mm_om
    end

    function compute_u_ae(i, j, k, grid, OM, Bae, params)
        q = compute_q_om_ae(i, j, k, grid, OM, Bae, params)
        return params.Y_om_o2 * q
    end

    # wrap into field operations
    mm_om_op  = KernelFunctionOperation{Center, Center, Center}(compute_mm_om, model.grid, model.tracers.OM, model.tracers.Bae, bio_params)
    q_om_ae_op = KernelFunctionOperation{Center, Center, Center}(compute_q_om_ae, model.grid, model.tracers.OM, model.tracers.Bae, bio_params)
    u_ae_op   = KernelFunctionOperation{Center, Center, Center}(compute_u_ae, model.grid, model.tracers.OM, model.tracers.Bae, bio_params)

    # Instantiate as actual Field objects
    mm_om_field  = Field(mm_om_op)
    q_om_ae_field = Field(q_om_ae_op)
    u_ae_field   = Field(u_ae_op)

    # 3. Add diagnostics into your simulation output writer dictionary
    outputs_to_save = Dict(
        :OM      => model.tracers.OM,
        :Bae     => model.tracers.Bae,
        :mm_om   => mm_om_field,
        :q_om_ae => q_om_ae_field,
        :u_ae    => u_ae_field,
    )
end

# ╔═╡ 40e6d579-2374-4d56-b4c2-d8ba9142223d
begin
    # Simulation setup
    # dt is in seconds by default
    simulation = Simulation(model, Δt = 60.0, stop_time = 30*86400)

    # Add a callback to track progress
    progress(sim) = @info "Time: $(sim.model.clock.time / 86400) days, Δt: $(sim.Δt)"
    simulation.callbacks[:progress] = Callback(progress, IterationInterval(100))

    # Save the output as a file (Claude)
    simulation.output_writers[:tracers] = JLD2Writer(
        model,
        outputs_to_save,
        filename  = "reduced_model_diagnostics.jld2",
        schedule  = TimeInterval(86400),
        overwrite_existing = true
    )

    # run the simulation
    run!(simulation)

end

# ╔═╡ 0b5f1db8-02b8-4f59-92fc-aaae2bddb1a0
# load time series results (from Claude)

begin
    # Load entire time series in one line each
    om_ts  = FieldTimeSeries("reduced_model_diagnostics.jld2", "OM")
    bae_ts = FieldTimeSeries("reduced_model_diagnostics.jld2", "Bae")

    println(size(om_ts)) 

    # Extract vertical profile with interior()
    om_profile  = interior(om_ts[30], 1, 1, :)   # snapshot 10, all depths
    println(om_profile)


    # Plot
    z = znodes(om_ts.grid, Center())
    t_indices = [1, 15, 30]

end

# ╔═╡ f5acf5ad-da2a-418c-9c8e-b7116abfc4f6
# Make matrices for time series results

begin
    times_days = round.(om_ts.times ./ 86400, digits=1)
    nt         = length(times_days)
    nz         = length(z)

    # ── Extract into plain matrices (depth × time) ────────────────────────────
    om_mat  = [interior(om_ts,  1, 1, k, t) for k in 1:nz, t in 1:nt]
    bae_mat = [interior(bae_ts, 1, 1, k, t) for k in 1:nz, t in 1:nt]

    # ── Build DataFrames with depth as rows, time as columns ─────────────────
    col_names = Symbol.("t" .* string.(times_days) .* "d")

    om_df  = DataFrames.DataFrame(om_mat,  col_names)
    bae_df = DataFrames.DataFrame(bae_mat, col_names)

    # Add depth as first column
    DataFrames.insertcols!(om_df,  1, :depth => z)
    DataFrames.insertcols!(bae_df, 1, :depth => z)

    println("=== OM ===");  println(om_df)
    println("=== Bae ==="); println(bae_df)
end

# ╔═╡ a3cfa679-556c-469d-8ed6-15a249ff5c31
# Look at timeseries diagnostics (Gemini)

begin
    # Load FieldTimeSeries for tracers and diagnostics
    filepath = "reduced_model_diagnostics.jld2"

    mm_om_ts = FieldTimeSeries(filepath, "mm_om")
    q_om_ts  = FieldTimeSeries(filepath, "q_om_ae")
    u_ae_ts  = FieldTimeSeries(filepath, "u_ae")

    # Extract into plain matrices (depth × time)
    mm_om_mat = [interior(mm_om_ts, 1, 1, k, t) for k in 1:nz, t in 1:nt]
    q_om_mat  = [interior(q_om_ts,  1, 1, k, t) for k in 1:nz, t in 1:nt]
    u_ae_mat  = [interior(u_ae_ts,  1, 1, k, t) for k in 1:nz, t in 1:nt]

    # Build DataFrames with depth as rows, time as columns
    diag_col_names = Symbol.("t" .* string.(times_days) .* "d")

    mm_om_df = DataFrames.DataFrame(mm_om_mat, diag_col_names)
    q_om_df  = DataFrames.DataFrame(q_om_mat,  diag_col_names)
    u_ae_df  = DataFrames.DataFrame(u_ae_mat,  diag_col_names)

    # Add depth as first column 
    DataFrames.insertcols!(mm_om_df, 1, :depth => z)
    DataFrames.insertcols!(q_om_df,  1, :depth => z)
    DataFrames.insertcols!(u_ae_df,  1, :depth => z)

    # Print out DataFrames
    println("=== MM OM ===");   println(mm_om_df)
    println("=== Uptake Q ==="); println(q_om_df)
    println("=== Growth μ ==="); println(u_ae_df)
end

# ╔═╡ e35661bc-f47b-4108-9cdc-d9a2e65bb9a4
# OM plot
begin
    p3 = Plots.plot(xlabel="OM (μmol/L)", ylabel="Depth (m)",
        title="OM", framestyle=:box)
    for i in t_indices
        Plots.plot!(p3, interior(om_ts[i], 1, 1, :), z,
            label = "t = $(round((bae_ts.times[i] / 86400), digits=1)) d",
            linewidth = 2)
    end

    p3
end

# ╔═╡ bb94412d-94ae-4feb-89e0-dd98a6709ef7
# Bae plot
begin
    p2 = Plots.plot(xlabel="Bae (μmol/L)", ylabel="Depth (m)",
        title="Bae", framestyle=:box)
    for i in t_indices
        Plots.plot!(p2, interior(bae_ts[i], 1, 1, :), z,
            label = "t = $(round((bae_ts.times[i] / 86400), digits=1)) d",
            linewidth = 2)
    end

    p2
end

# ╔═╡ Cell order:
# ╠═eff9a4b4-69fd-40bb-b51e-dd2993e6a2d4
# ╠═d1acfe9b-95ea-4c76-9ff3-94b3b3217dab
# ╠═42a8d188-f5ae-46d1-8b60-832aa4326221
# ╠═eb114022-5354-460e-9b25-16930a91863a
# ╠═3c3dcfa9-80d1-4a6d-913f-60b490fb4812
# ╠═6a02ac34-3507-4eea-b3ee-84c4588af455
# ╠═fb3b08a6-1caf-4cc8-b86f-ecda289311c7
# ╠═dc8949e4-5a93-40e5-a6fc-e3905a0e1e46
# ╠═8458b61a-a666-469f-a027-767b25e59b2a
# ╠═40e6d579-2374-4d56-b4c2-d8ba9142223d
# ╠═0b5f1db8-02b8-4f59-92fc-aaae2bddb1a0
# ╠═f5acf5ad-da2a-418c-9c8e-b7116abfc4f6
# ╠═a3cfa679-556c-469d-8ed6-15a249ff5c31
# ╠═e35661bc-f47b-4108-9cdc-d9a2e65bb9a4
# ╠═bb94412d-94ae-4feb-89e0-dd98a6709ef7
