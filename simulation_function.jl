# Create a callback that checks if all microbial populations are at steady state 
# Compares the whole profile for each bug, must all be unchanging to reach steady state
# Needs to pass check multiple times to avoid minor fluctuations being flagged as steady state
function steady_state_callback(sim; rtol=1e-3, atol=1e-6, checks_required=5, min_time=100days)

    previous = Ref{Any}(nothing)
    stable_checks = Ref(0)

    # Only monitor biomass
    biomass_names = (:Bae, :Ban, :Bauto)

    function check_steady_state(sim)

        model = sim.model
        current_time = model.clock.time

        if current_time < min_time
            return nothing
        end

        # Extract biomass profiles
        current = Dict(
            name => copy(Array(interior(model.tracers[name])))
            for name in biomass_names
        )

        if isnothing(previous[])
            previous[] = current
            return nothing
        end

        changes = Dict()
        converged = true

        for name in biomass_names

            old = vec(previous[][name])
            new = vec(current[name])

            max_change = maximum(abs.(new .- old))
            max_biomass = maximum(abs.(new))

            relative_change = max_change / max(max_biomass, 1e-12)

            # Stable if either relative OR absolute change is small
            stable = relative_change < rtol || max_change < atol

            changes[name] = (
                relative = relative_change,
                absolute = max_change,
                stable = stable
            )

            if !stable
                converged = false
            end

            @info "Biomass convergence" tracer=name relative_change=relative_change absolute_change=max_change stable=stable
        end

        if converged
            stable_checks[] += 1
        else
            stable_checks[] = 0
        end

        previous[] = current

        @info "Steady-state check" time=current_time/day stable_checks=stable_checks[]

        if stable_checks[] >= checks_required
            @info "Biomass steady state reached. Stopping simulation."
            sim.running = false
        end

        return nothing
    end

    return check_steady_state
end


# Build and run oceananigans simulation of 1-D water column
function run_sim(bgc, supply, ic, sim, output_file)

    # ---------------- grid setup ---------------- 
    depth = sim.depth     # m
    nz = sim.nz        # number of boxes
    dz = (depth / nz) # step size

    grid = RectilinearGrid(size=nz, z=(-depth, 0.0), topology=(Flat, Flat, Bounded))

    # Calculate the source profiles for each grid square based on the supply profiles

    # z_c contains the depths of the cell centers for each vertical grid box
    z_c = [-znode(1, 1, k, grid, Center(), Center(), Center()) for k in 1:nz]

    # Calculate vectors of source profiles
    om_source_profile = normalized_source(z_c, dz, supply.om.total, supply.om.profile)

    no3_source_profile = normalized_source(z_c, dz, supply.no3.total, supply.no3.profile)

    # ---------------- diffusivity ---------------- 
    # calculate diffusivity profile (mixed layer and stratified bottom layer)
    κ(z, t) = bgc.Kdeep + (bgc.Kml - bgc.Kdeep) * (1 + tanh((z + bgc.hml) / bgc.dml)) / 2

    closure = VerticalScalarDiffusivity(VerticallyImplicitTimeDiscretization(), κ = (O2 = κ, NO3 = κ, OM = κ, HS = κ, Bae = 1e-6, Ban = 1e-6, Bauto = 1e-6))


    # ---------------- forcing ---------------- 

    # forcing functions with sources and sinks
    @inline function o2_forcing(i, j, k, grid, clock, model_fields, p)
        # get nutrient concentrations at each grid point
        o2  = max(model_fields.O2[i, j, k],  0.0)
        om  = max(model_fields.OM[i, j, k],  0.0)
        no3 = max(model_fields.NO3[i, j, k], 0.0)
        hs  = max(model_fields.HS[i, j, k],  0.0)
        bae = max(model_fields.Bae[i, j, k], 0.0)
        ban = max(model_fields.Ban[i, j, k], 0.0)

        # Michaelis menten terms
        mm_om  = om  / (om  + p.Kom)
        mm_o2  = o2  / (o2  + p.Ko2)
        mm_o2_nit = o2 / (o2 + p.Ko2_nit)
        mm_no3 = no3 / (no3 + p.Kno3)

        # uptake rate
        q_om_ae = p.Vmax_o2 * min(mm_om, mm_o2)
        q_om_an = p.Vmax_no3 * min(mm_om, mm_no3)
        R_ammon = (1 - p.Y_om_o2) * q_om_ae * bae + (1 - p.Y_om_no3) * q_om_an * ban
        R_nit = R_ammon * mm_o2_nit

        # calculate the effect on O2 concentrations in the grid square
        o2_uptake = -(1 - p.Y_om_o2) * q_om_ae * p.r_o2 * bae - 2 * R_nit

        return o2_uptake
    end

    @inline function no3_forcing(i, j, k, grid, clock, model_fields, p)
        # get nutrient concentrations at each grid point
        o2 = max(model_fields.O2[i, j, k], 0.0)
        no3 = max(model_fields.NO3[i, j, k], 0.0)
        om  = max(model_fields.OM[i, j, k],  0.0)
        hs  = max(model_fields.HS[i, j, k],  0.0)
        bae = max(model_fields.Bae[i, j, k], 0.0)
        ban = max(model_fields.Ban[i, j, k], 0.0)
        bauto = max(model_fields.Bauto[i, j, k], 0.0)

        # Michaelis menten terms
        mm_om  = om  / (om  + p.Kom)
        mm_o2  = o2  / (o2  + p.Ko2)
        mm_o2_nit = o2 / (o2 + p.Ko2_nit)
        mm_no3 = no3 / (no3 + p.Kno3)
        mm_hs = hs / (hs + p.Khs)

        # uptake rate
        q_om_an = p.Vmax_no3 * min(mm_om, mm_no3)
        q_om_ae = p.Vmax_o2 * min(mm_om, mm_o2)
        R_ammon = (1 - p.Y_om_o2) * q_om_ae * bae + (1 - p.Y_om_no3) * q_om_an * ban
        R_nit = R_ammon * mm_o2_nit
        q_hs = p.Vmax_hs * min(mm_hs, mm_no3)

        # no3 supply from depth-dependent source
        z = znode(i, j, k, grid, Center(), Center(), Center())
        #source = bgc.gw_d * (normalized_source(z, dz, supply.no3_s, supply.no3_f) - no3)
        source = no3_source_profile[k]

        # calculate the effect on NO3 concentrations in the grid square
        # (AI suggested) include no3 assimilated by autotroph in addition to no3 used as e acceptor
        no3_uptake = -(1 - p.Y_om_no3) * q_om_an * p.r_no3 * ban - q_hs * (p.r_hs + p.Y_hs) * bauto + source + R_nit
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
        source = om_source_profile[k]

        # calculate the effect on OM concentrations in the grid square
        om_uptake = -q_om_ae * bae - q_om_an * ban + source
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
        hs_uptake = -q_hs * bauto
        return hs_uptake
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
            Bae = Forcing(bae_forcing, discrete_form = true, parameters=bgc),
            Ban = Forcing(ban_forcing, discrete_form = true, parameters=bgc),
            Bauto = Forcing(bauto_forcing, discrete_form = true, parameters=bgc))

    # ---------------- boundary conditions ---------------- 
    @inline air_pond_O2(i, j, grid, clock, fields, p) =
        @inbounds p.kw * (fields.O2[i, j, grid.Nz] - p.Osat)

    closed = FluxBoundaryCondition(0)
    hs_flux = FluxBoundaryCondition(supply.hs_bound)

    O2_bcs = FieldBoundaryConditions(top    = FluxBoundaryCondition(air_pond_O2, discrete_form = true, parameters = bgc),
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

    set!(model,
        O2  = ic.O2,          # umol / L
        NO3 = ic.NO3,           # umol / L
        OM  = ic.OM,            # umol N / L
        HS  = ic.HS,          # umol / L
        Bae = ic.Bae,          # umol N / L
        Ban = ic.Ban,          # umol N / L
        Bauto = ic.Bauto         # umol N / L
    )

    # ---------------- diagnostics ---------------- 
    simulation = Simulation(model, Δt = sim.dt, stop_time = sim.stop_time)

    # Check for steady state every 10 days
    steady_check = steady_state_callback(simulation; sim.rtol, sim.atol, sim.checks_required, sim.min_time)

    add_callback!(simulation, steady_check, TimeInterval(sim.ss_iter), name=:steady_state)

    # printout progress every printout_iter timesteps
    progress(sim) = @info string("t = ", prettytime(sim.model.clock.time),
                                ", max Bae = ", maximum(sim.model.tracers.Bae),
                                ", max Ban = ", maximum(sim.model.tracers.Ban),
                                ", max Bauto = ", maximum(sim.model.tracers.Bauto))
    simulation.callbacks[:progress] = Callback(progress, IterationInterval(sim.printout_iter))

    # write simulation output to JLD2 file every output_iter timesteps
    simulation.output_writers[:tracers] =
        JLD2Writer(model, model.tracers;
                filename = output_file,
                schedule = TimeInterval(sim.output_iter),
                overwrite_existing = true)

    run!(simulation)


end