# extract steady state biomass and biomass weighted centers (average of the last window of days) from
# time series files
# Biomass concentration: umol N / L
# Depth-integrated biomass: mmol N / m^2
function steady_state_biomass(output_file; window_days=30,
                              threshold_integrated=0.1)

    # Read biomass time series
    Baet = FieldTimeSeries(output_file, "Bae")
    Bant = FieldTimeSeries(output_file, "Ban")
    Bautot = FieldTimeSeries(output_file, "Bauto")

    # Select final time window
    t = Baet.times ./ day
    keep = findall(t .>= t[end] - window_days)

    isempty(keep) && error("No output times found in final window.")

    # Get depth information
    z = collect(znodes(Baet))
    depth = maximum(z) .- z
    dz = abs(z[2] - z[1])

    # Extract biomass matrices (time × depth)
    Bae = extract_ts(Baet, keep)
    Ban = extract_ts(Bant, keep)
    Bauto = extract_ts(Bautot, keep)

    # Mean depth-integrated biomass
    Bae_ss = mean(depth_integral(Bae, dz))
    Ban_ss = mean(depth_integral(Ban, dz))
    Bauto_ss = mean(depth_integral(Bauto, dz))

    # Calculate instantaneous biomass centers
    centers_ae = biomass_center(Bae, depth, dz;
        threshold_integrated=threshold_integrated)

    centers_an = biomass_center(Ban, depth, dz;
        threshold_integrated=threshold_integrated)

    centers_auto = biomass_center(Bauto, depth, dz;
        threshold_integrated=threshold_integrated)

    # Average centers, ignoring NaNs when biomass is below threshold
    mean_center(x) = begin
        valid = filter(isfinite, x)
        isempty(valid) ? NaN : mean(valid)
    end

    return (
        Bae = Bae_ss,
        Ban = Ban_ss,
        Bauto = Bauto_ss,
        center_ae = mean_center(centers_ae),
        center_an = mean_center(centers_an),
        center_auto = mean_center(centers_auto)
    )
end

# Calculate biomass convergence over time
# Includes both relative change in integrated biomass and relative change in the full vertical profile
function biomass_convergence(
    output_file;
    window_days=30,
    threshold_integrated=0.1
)

    # Read biomass time series
    Baet = FieldTimeSeries(output_file, "Bae")
    Bant = FieldTimeSeries(output_file, "Ban")
    Bautot = FieldTimeSeries(output_file, "Bauto")

    # Select final time window
    t = Baet.times ./ day
    keep = findall(t .>= t[end] - window_days)

    length(keep) < 2 &&
        error("At least two output times are needed in the final window.")

    # Get depth information
    z = collect(znodes(Baet))
    depth = maximum(z) .- z
    dz = abs(z[2] - z[1])

    # Extract biomass matrices (time × depth)
    Bae = extract_ts(Baet, keep)
    Ban = extract_ts(Bant, keep)
    Bauto = extract_ts(Bautot, keep)

    # Calculate convergence metrics
    function calculate_convergence(B)

        # Integrated biomass at each time (mmol N/m²)
        total = vec(depth_integral(B, dz))

        # Relative change in integrated biomass
        total_change = Float64[]

        # Relative change in the full vertical profile
        profile_change = Float64[]

        for i in 2:size(B, 1)

            old_total = total[i-1]
            new_total = total[i]

            # Integrated biomass change
            relative_total_change =
                abs(new_total - old_total) /
                max(abs(new_total), 1e-12)

            push!(total_change, relative_total_change)

            # Whole-profile change
            old_profile = B[i-1, :]
            new_profile = B[i, :]

            relative_profile_change =
                sum(abs.(new_profile .- old_profile)) * dz /
                max(sum(abs.(new_profile)) * dz, 1e-12)

            push!(profile_change, relative_profile_change)
        end

        return (
            mean_biomass = mean(total),
            total_change = mean(total_change),
            profile_change = mean(profile_change),
            final_biomass = total[end]
        )
    end

    ae = calculate_convergence(Bae)
    an = calculate_convergence(Ban)
    auto = calculate_convergence(Bauto)

    return (
        Bae = ae,
        Ban = an,
        Bauto = auto
    )
end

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