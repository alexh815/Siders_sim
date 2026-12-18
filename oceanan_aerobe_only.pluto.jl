### A Pluto.jl notebook ###
# v0.20.10

using Markdown
using InteractiveUtils

# ╔═╡ 45b995da-8ca8-486b-acd2-6f1eb081df24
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

# ╔═╡ 7ee2bc58-fe5d-4491-b335-e94d888ceb2e
# Grid setup

begin
    oned_grid = RectilinearGrid(size=32, z=(-15.0, 0.0), topology=(Flat, Flat, Bounded))
end

# ╔═╡ 54156663-e97a-4ce7-84da-8880c6281868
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
    )
end

# ╔═╡ 4af6879b-a959-45a8-bdc6-94b00ebe9ca3
# Forcing functions
# Forcing functions are only the uptake or creation of the nutrients/bacteria-- sources come from external inputs
# (so the d*(Sin - S) is not included in forcing)

begin
    function o2_forcing(z, t, O2, OM, Bae, params)
        # get nutrient concentrations at each grid point
        o2  = max(O2,  0.0)
        om  = max(OM,  0.0)
        bae = max(Bae, 0.0)

        # Michaelis menten terms
        mm_om  = om  / (om  + params.Kom)
        mm_o2  = o2  / (o2  + params.Ko2)

        # uptake rate
        q_om_ae = params.Vmax_o2 * min(mm_om, mm_o2)

        # calculate the effect on O2 concentrations in the grid square
        o2_uptake = -q_om_ae * params.r_o2 * bae

        return o2_uptake
    end

    function om_forcing(z, t, O2, OM, Bae, params)
        # get nutrient concentrations at each grid point
        o2  = max(O2,  0.0)
        om  = max(OM,  0.0)
        bae = max(Bae, 0.0)

        # Michaelis menten terms
        mm_om  = om  / (om  + params.Kom)
        mm_o2  = o2  / (o2  + params.Ko2)

        # uptake rate
        q_om_ae = params.Vmax_o2 * min(mm_om, mm_o2)

        # calculate the effect on OM concentrations in the grid square
        om_uptake = -q_om_ae * bae

        return om_uptake
    end

    function bae_forcing(z, t, O2, OM, Bae, params)
        # get nutrient concentrations at each grid point
        o2  = max(O2,  0.0)
        om  = max(OM,  0.0)
        bae = max(Bae, 0.0)

        # Michaelis menten terms
        mm_om  = om  / (om  + params.Kom)
        mm_o2  = o2  / (o2  + params.Ko2)

        # uptake rate
        q_om_ae = params.Vmax_o2 * min(mm_om, mm_o2)

        # growth rate
        u_ae = params.Y_om_o2 * q_om_ae

        # change in microbial biomass
        bae_change = u_ae * bae - params.m * bae

        return bae_change
    end

end

# ╔═╡ 0a556c33-a728-469b-a4bd-df7411444c91
# Wrap forcing equations with Oceananigans Forcing struct
begin
    o2_f = Forcing(o2_forcing, field_dependencies=(:O2, :OM, :Bae), parameters=bio_params)
    om_f = Forcing(om_forcing, field_dependencies=(:O2, :OM, :Bae), parameters=bio_params)
    bae_f = Forcing(bae_forcing, field_dependencies=(:O2, :OM, :Bae), parameters=bio_params)
end

# ╔═╡ fbc48e9d-c066-465d-a276-350289f2f30f
# Set diffusivity

begin
    Kml = 1e-2     # mixed layer diffusivity (m^2 s^-1)
    Kdeep = 1e-5   # deep pond diffusivity (m^2 s^-1)
    hml = 3        # mixed layer depth (m)
    dml = 1        # mixed layer thickness (m)

    κ(x, y, z, t) = Kdeep + (Kml - Kdeep) * (1 + tanh((z + hml) / dml)) / 2

    closure = VerticalScalarDiffusivity(VerticallyImplicitTimeDiscretization(), κ = κ)
end

# ╔═╡ 32d75795-33ad-422a-b521-6f9aed1fa2bf
# Set boundary conditions
# set a flux, where positive means into the water and negative means out of the water
# designate flux to be at top
# default flux unit: umol/L/s
# o2 flux -- represents water diffusing in
# om flux -- represents particles created at the very top of the water column

begin
    # define flux boundary conditions
    o2_flux = FluxBoundaryCondition(-1e-4)
    om_flux = FluxBoundaryCondition(-1e-5)

    # apply to field
    o2_bc = FieldBoundaryConditions(top = o2_flux)
    om_bc = FieldBoundaryConditions(top = om_flux)

    # try to prevent biomass from being transported outside domain
    bae_bc = FieldBoundaryConditions(
        top    = FluxBoundaryCondition(0.0),
        bottom = FluxBoundaryCondition(0.0)
    )

end

# ╔═╡ cdbf0593-1ed3-41ad-bc1f-5ef74d1476a9
# Define the model

begin
    model = NonhydrostaticModel(
        oned_grid,
        tracers = (:O2, :OM, :Bae),
        forcing = (O2 = o2_f, OM = om_f, Bae = bae_f),
        closure = ScalarDiffusivity(κ = K),
        boundary_conditions = (O2 = o2_bc, OM = om_bc, Bae = bae_bc)
    )
end

# ╔═╡ 4ff2f793-023c-415c-92f7-42ff510262f1
# Initial conditions
# homogeneous throughout the water column

begin
    set!(model,
        O2  = 50.0,         # uM
        OM  = 100.0,        # uM
        Bae = 0.1           # uM
    )
end

# ╔═╡ ecedd11b-6112-4e3b-9848-725ffe72be09
# compute diagnostics to figure out what is going on

begin
    # Define functions that compute the diagnostic fields cell-by-cell
    function compute_mm_om(i, j, k, grid, O2, OM, Bae, params)
        om = max(0.0, @inbounds OM[i, j, k])
        return om / (om + params.Kom)
    end

    function compute_mm_o2(i, j, k, grid, O2, OM, Bae, params)
        o2 = max(0.0, @inbounds O2[i, j, k])
        return o2 / (o2 + params.Ko2)
    end

    function compute_q_om_ae(i, j, k, grid, O2, OM, Bae, params)
        om = max(0.0, @inbounds OM[i, j, k])
        o2 = max(0.0, @inbounds O2[i, j, k])
        mm_om = om / (om + params.Kom)
        mm_o2 = o2 / (o2 + params.Ko2)
        return params.Vmax_o2 * min(mm_om, mm_o2)
    end

    function compute_u_ae(i, j, k, grid, O2, OM, Bae, params)
        q = compute_q_om_ae(i, j, k, grid, O2, OM, Bae, params)
        return params.Y_om_o2 * q
    end

    # wrap into field operations
    mm_om_op  = KernelFunctionOperation{Center, Center, Center}(compute_mm_om, model.grid, model.tracers.O2, model.tracers.OM, model.tracers.Bae, bio_params)
    mm_o2_op  = KernelFunctionOperation{Center, Center, Center}(compute_mm_o2, model.grid, model.tracers.O2, model.tracers.OM, model.tracers.Bae, bio_params)
    q_om_ae_op = KernelFunctionOperation{Center, Center, Center}(compute_q_om_ae, model.grid, model.tracers.O2, model.tracers.OM, model.tracers.Bae, bio_params)
    u_ae_op   = KernelFunctionOperation{Center, Center, Center}(compute_u_ae, model.grid, model.tracers.O2, model.tracers.OM, model.tracers.Bae, bio_params)

    # Instantiate as actual Field objects
    mm_om_field  = Field(mm_om_op)
    mm_o2_field  = Field(mm_o2_op)
    q_om_ae_field = Field(q_om_ae_op)
    u_ae_field   = Field(u_ae_op)

    # 3. Add diagnostics into your simulation output writer dictionary
    outputs_to_save = Dict(
        :O2      => model.tracers.O2,
        :OM      => model.tracers.OM,
        :Bae     => model.tracers.Bae,
        :mm_om   => mm_om_field,
        :mm_o2   => mm_o2_field,
        :q_om_ae => q_om_ae_field,
        :u_ae    => u_ae_field,
    )
end

# ╔═╡ b9ebcb27-03c8-46b0-b7d2-e43e98b6e7ca
# Set up and run the simulation

begin
    # Simulation setup
    # dt is in seconds by default
    simulation = Simulation(model, Δt = 360.0, stop_time = 30*86400)

    # Add a callback to track progress
    progress(sim) = @info "Time: $(sim.model.clock.time / 86400) days, Δt: $(sim.Δt)"
    simulation.callbacks[:progress] = Callback(progress, IterationInterval(100))

    # Save the output as a file (Claude)
    simulation.output_writers[:tracers] = JLD2Writer(
        model,
        outputs_to_save,
        filename  = "aerobe_only_diagnostics.jld2",
        schedule  = TimeInterval(86400),
        overwrite_existing = true
    )

    # run the simulation
    #run!(simulation)

end

# ╔═╡ b1787de4-5014-4b70-8d21-310276743a0e
# load time series results (from Claude)

begin
    # Load entire time series in one line each
    o2_ts  = FieldTimeSeries("aerobe_only_diagnostics.jld2", "O2")
    om_ts  = FieldTimeSeries("aerobe_only_diagnostics.jld2", "OM")
    bae_ts = FieldTimeSeries("aerobe_only_diagnostics.jld2", "Bae")

    println(size(o2_ts)) 

    # Access a snapshot with simple indexing — last index is time
    #println(o2_ts[1])    # first snapshot
    #println(o2_ts[end])  # last snapshot

    # Extract vertical profile with interior()
    o2_profile  = interior(bae_ts[30], 1, 1, :)   # snapshot 10, all depths
    println(o2_profile)


    # Plot
    z = znodes(o2_ts.grid, Center())
    t_indices = [1, 15, 30]

end

# ╔═╡ 2ee31ae1-e175-4e7e-b0f0-685b78a0f126
# Make matrices for time series results

begin
    times_days = round.(o2_ts.times ./ 86400, digits=1)
    nt         = length(times_days)
    nz         = length(z)

    # ── Extract into plain matrices (depth × time) ────────────────────────────
    o2_mat  = [interior(o2_ts,  1, 1, k, t) for k in 1:nz, t in 1:nt]
    om_mat  = [interior(om_ts,  1, 1, k, t) for k in 1:nz, t in 1:nt]
    bae_mat = [interior(bae_ts, 1, 1, k, t) for k in 1:nz, t in 1:nt]

    # ── Build DataFrames with depth as rows, time as columns ─────────────────
    col_names = Symbol.("t" .* string.(times_days) .* "d")

    o2_df  = DataFrames.DataFrame(o2_mat,  col_names)
    om_df  = DataFrames.DataFrame(om_mat,  col_names)
    bae_df = DataFrames.DataFrame(bae_mat, col_names)

    # Add depth as first column
    DataFrames.insertcols!(o2_df,  1, :depth => z)
    DataFrames.insertcols!(om_df,  1, :depth => z)
    DataFrames.insertcols!(bae_df, 1, :depth => z)

    println("=== O2 ===");  println(o2_df)
    println("=== OM ===");  println(om_df)
    println("=== Bae ==="); println(bae_df)
end

# ╔═╡ 3112129b-c013-4c07-83a5-a5c8281260c2
# Look at timeseries diagnostics (Gemini)

begin
    # Load FieldTimeSeries for tracers and diagnostics
    filepath = "aerobe_only_diagnostics.jld2"

    mm_om_ts = FieldTimeSeries(filepath, "mm_om")
    mm_o2_ts = FieldTimeSeries(filepath, "mm_o2")
    q_om_ts  = FieldTimeSeries(filepath, "q_om_ae")
    u_ae_ts  = FieldTimeSeries(filepath, "u_ae")

    # Extract into plain matrices (depth × time)
    mm_om_mat = [interior(mm_om_ts, 1, 1, k, t) for k in 1:nz, t in 1:nt]
    mm_o2_mat = [interior(mm_o2_ts, 1, 1, k, t) for k in 1:nz, t in 1:nt]
    q_om_mat  = [interior(q_om_ts,  1, 1, k, t) for k in 1:nz, t in 1:nt]
    u_ae_mat  = [interior(u_ae_ts,  1, 1, k, t) for k in 1:nz, t in 1:nt]

    # Build DataFrames with depth as rows, time as columns
    diag_col_names = Symbol.("t" .* string.(times_days) .* "d")

    mm_om_df = DataFrames.DataFrame(mm_om_mat, diag_col_names)
    mm_o2_df = DataFrames.DataFrame(mm_o2_mat, diag_col_names)
    q_om_df  = DataFrames.DataFrame(q_om_mat,  diag_col_names)
    u_ae_df  = DataFrames.DataFrame(u_ae_mat,  diag_col_names)

    # Add depth as first column 
    DataFrames.insertcols!(mm_om_df, 1, :depth => z)
    DataFrames.insertcols!(mm_o2_df, 1, :depth => z)
    DataFrames.insertcols!(q_om_df,  1, :depth => z)
    DataFrames.insertcols!(u_ae_df,  1, :depth => z)

    # Print out DataFrames
    println("=== MM OM ===");   println(mm_om_df)
    println("=== MM O2 ===");   println(mm_o2_df)
    println("=== Uptake Q ==="); println(q_om_df)
    println("=== Growth μ ==="); println(u_ae_df)
end

# ╔═╡ e9a0abd4-832c-48e8-96d3-6c44180cef31
# O2 Plot

begin
    p1 = Plots.plot(xlabel="O2 (μmol/L)", ylabel="Depth (m)",
        title="O2", framestyle=:box)
    for i in t_indices
        Plots.plot!(p1, interior(o2_ts[i], 1, 1, :), z,
            label = "t = $(round((o2_ts.times[i] / 86400), digits=1)) d",
            linewidth = 2)
    end

    p1
end

# ╔═╡ 9d8ddd57-074f-48de-a35f-554b7838ef77
begin
    # Check what forcing actually returns at initial conditions
    o2  = 50.0
    om  = 100.0
    Bae = 0.1

    mm_om = om  / (om  + bio_params.Kom)
    mm_o2 = o2  / (o2  + bio_params.Ko2)
    q     = bio_params.Vmax_o2 * min(mm_om, mm_o2)
    force = -bio_params.r_o2 * q * Bae

    # growth rate
    u_ae = bio_params.Y_om_o2 * q

    # change in microbial biomass
    bae_change = u_ae * Bae - bio_params.m * Bae

    println("forcing value: $force")
    println("growth: $u_ae")
    println("change in microbial biomass: $bae_change")
    println("expected units: should be ~1e-6 to 1e-5 for per-second rates")
end

# ╔═╡ 5089f690-59b3-4b21-b57e-a0eaa1966e3f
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

# ╔═╡ 5ca49515-f5c3-4137-a0a2-136c27acd890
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
# ╠═45b995da-8ca8-486b-acd2-6f1eb081df24
# ╠═7ee2bc58-fe5d-4491-b335-e94d888ceb2e
# ╠═54156663-e97a-4ce7-84da-8880c6281868
# ╠═4af6879b-a959-45a8-bdc6-94b00ebe9ca3
# ╠═0a556c33-a728-469b-a4bd-df7411444c91
# ╠═fbc48e9d-c066-465d-a276-350289f2f30f
# ╠═32d75795-33ad-422a-b521-6f9aed1fa2bf
# ╠═cdbf0593-1ed3-41ad-bc1f-5ef74d1476a9
# ╠═4ff2f793-023c-415c-92f7-42ff510262f1
# ╠═ecedd11b-6112-4e3b-9848-725ffe72be09
# ╠═b9ebcb27-03c8-46b0-b7d2-e43e98b6e7ca
# ╠═b1787de4-5014-4b70-8d21-310276743a0e
# ╠═2ee31ae1-e175-4e7e-b0f0-685b78a0f126
# ╠═3112129b-c013-4c07-83a5-a5c8281260c2
# ╠═e9a0abd4-832c-48e8-96d3-6c44180cef31
# ╠═9d8ddd57-074f-48de-a35f-554b7838ef77
# ╠═5089f690-59b3-4b21-b57e-a0eaa1966e3f
# ╠═5ca49515-f5c3-4137-a0a2-136c27acd890
