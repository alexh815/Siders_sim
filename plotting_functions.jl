# ------------- helper functions ---------------
# Extract a time × depth matrix from a FieldTimeSeries.
# The output has one row per time and one column per depth.
function extract_ts(field, keep)
    return permutedims(Array(interior(field, 1, 1, :, keep)))
end


# Integrate a concentration profile over depth.
# Biomass in µmol N/L is equivalent to mmol N/m³.
# Therefore, the result is mmol N/m².
function depth_integral(A, dz)
    return vec(sum(A, dims=2)) .* dz
end


# Calculate the biomass-weighted center of biomass.
# Depth is positive downward from the surface.
# Line disappears if population is below integrated threshold
function biomass_center(
    A,
    depth,
    dz;
    threshold_integrated=0.1
)

    centers = fill(NaN, size(A, 1))

    for i in axes(A, 1)

        total = sum(A[i, :]) * dz

        if total >= threshold_integrated
            centers[i] = sum(A[i, :] .* depth) / sum(A[i, :])
        end
    end

    return centers
end

# Find the shallowest and deepest depths where biomass
# exceeds a fraction of its maximum at each time, considering both an absolute and relative threshold.
function biomass_depth_range(
    A,
    depth;
    threshold_absolute=0.1,
    threshold_fraction=0.05
)

    shallow = fill(NaN, size(A, 1))
    deep = fill(NaN, size(A, 1))

    for i in axes(A, 1)

        max_biomass = maximum(A[i, :])

        threshold_relative = threshold_fraction * max_biomass

        # Require biomass to exceed BOTH thresholds
        threshold = max(threshold_absolute, threshold_relative)

        active = findall(A[i, :] .>= threshold)

        if !isempty(active)
            shallow[i] = minimum(depth[active])
            deep[i] = maximum(depth[active])
        end
    end

    return shallow, deep
end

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

# ---------------- plotting functions ----------------

# time series heatmaps
# one figure for resources, one figure for biomass
function ts_heatmap(output, chem_file, bio_file, toss = 100)

    # Read in the time series data from the specified output file
    O2t = FieldTimeSeries(output, "O2")
    NO3t = FieldTimeSeries(output, "NO3")
    OMt = FieldTimeSeries(output, "OM")
    HSt = FieldTimeSeries(output, "HS")
    Baet = FieldTimeSeries(output, "Bae")
    Bant = FieldTimeSeries(output, "Ban")
    Bautot = FieldTimeSeries(output, "Bauto")

    # Extract the time and depth information for plotting
    t = O2t.times ./ day
    keep = findall(>=(toss), t)      # throw out the first 100 days of the simulation
    tk = t[keep]
    z = znodes(O2t)

    # Resource Heatmap
    fig1 = Figure(size = (900, 900))

    # Get maximum of each time series for plotting
    o2_max = maximum(interior(O2t, 1, 1, :, :))
    no3_max = maximum(interior(NO3t, 1, 1, :, :))
    om_max = maximum(interior(OMt, 1, 1, :, :))
    hs_max = maximum(interior(HSt, 1, 1, :, :))
    bae_max = maximum(interior(Baet, 1, 1, :, :))
    ban_max = maximum(interior(Bant, 1, 1, :, :))
    bauto_max = maximum(interior(Bautot, 1, 1, :, :))

    # Loop over each resource to create separate heatmaps for each one
    for (row, (f, name, rng, tks)) in enumerate((
            (O2t,  "O₂ (umol / L)",   (0, o2_max), [0, round(o2_max/50, digits=2), round(o2_max/10, digits=2), round(o2_max/2, digits=2), round(o2_max, RoundDown, digits=2)]),
            (NO3t, "NO₃ (umol / L)",  (0, no3_max), [0, round(no3_max/50, digits=2), round(no3_max/10, digits=2), round(no3_max/2, digits=2), round(no3_max, RoundDown, digits=2)]),
            (OMt,  "OM (umol N / L)", (0, om_max), [0, round(om_max/50, digits=2), round(om_max/10, digits=2), round(om_max/2, digits=2), round(om_max, RoundDown, digits=2)]),
            (HSt,  "HS (umol / L)", (0, hs_max),  [0, round(hs_max/50, digits=2), round(hs_max/10, digits=2), round(hs_max/2, digits=2), round(hs_max, RoundDown, digits=2)])))

        cmap = cgrad(:gnuplot, scale = :log10)
        ax = Axis(fig1[row, 1], xlabel = "time (days)", ylabel = "z (m)", title = name)
        hm = heatmap!(ax, tk, z, interior(f, 1, 1, :, keep)', colormap = cmap,
                    colorscale = Makie.pseudolog10, colorrange = rng)

        Colorbar(fig1[row, 2], hm, ticks = (tks, string.(tks)))
    end

    save(chem_file, fig1)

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

    save(bio_file, fig2)
end

# time series diagnostics for biomass
function biomass_diagnostics(output, prefix; toss=100, threshold_fraction=0.05, threshold_absolute=0.1, 
                            threshold_integrated=0.1)

    # Read biomass time series
    Baet = FieldTimeSeries(output, "Bae")
    Bant = FieldTimeSeries(output, "Ban")
    Bautot = FieldTimeSeries(output, "Bauto")

    # Extract time and depth
    t = Baet.times ./ day
    keep = findall(>=(toss), t)
    tk = t[keep]

    z = collect(znodes(Baet))

    # Convert vertical coordinate to positive depth
    depth = maximum(z) .- z

    # Assumes a uniformly spaced vertical grid
    dz = abs(z[2] - z[1])

    # Extract biomass matrices: time x depth
    Bae = extract_ts(Baet, keep)
    Ban = extract_ts(Bant, keep)
    Bauto = extract_ts(Bautot, keep)

    populations = (
        (Bae, "Aerobic heterotroph"),
        (Ban, "Denitrifier"),
        (Bauto, "Sulfide oxidizer")
    )

    # Absolute integrated abundance

    integrated = [
        depth_integral(B, dz) for (B, name) in populations
    ]

    fig1 = Figure(size=(900, 450))
    ax1 = Axis(
        fig1[1, 1],
        xlabel="Time (days)",
        ylabel="Integrated biomass (mmol N / m^2)",
        title="Depth-integrated biomass"
    )

    for (i, (B, name)) in enumerate(populations)
        lines!(ax1, tk, integrated[i], label=name)
    end

    axislegend(ax1, position=:rt)
    save("$(prefix)_absolute_abundance.png", fig1)

    # Relative abundance

    total_biomass = integrated[1] .+
                    integrated[2] .+
                    integrated[3]

    relative = [
        integrated[i] ./ total_biomass
        for i in 1:3
    ]

    # Avoid NaN values when total biomass is zero
    for i in eachindex(total_biomass)
        if total_biomass[i] == 0
            for j in 1:3
                relative[j][i] = 0
            end
        end
    end

    fig2 = Figure(size=(900, 450))
    ax2 = Axis(
        fig2[1, 1],
        xlabel="Time (days)",
        ylabel="Fraction of total biomass",
        title="Relative population abundance",
        limits=(nothing, nothing, 0, 1)
    )

    for (i, (B, name)) in enumerate(populations)
        lines!(ax2, tk, relative[i], label=name)
    end

    axislegend(ax2, position=:rt)
    save("$(prefix)_relative_abundance.png", fig2)

    # Depth of center of biomass

    centers = [
        biomass_center(
            B,
            depth,
            dz;
            threshold_integrated = threshold_integrated
        )
        for (B, name) in populations
    ]

    fig3 = Figure(size=(900, 450))
    ax3 = Axis(
        fig3[1, 1],
        xlabel="Time (days)",
        ylabel="Depth (m)",
        title="Center of biomass",
        yreversed=true
    )

    for (i, (B, name)) in enumerate(populations)
        lines!(ax3, tk, centers[i], label=name)
    end

    Legend(fig3[1, 2], ax3)
    save("$(prefix)_biomass_center.png", fig3)

    # Depth range of biomass

    ranges = [
        biomass_depth_range(
            B,
            depth;
            threshold_absolute = threshold_absolute,
            threshold_fraction = threshold_fraction
        )
        for (B, name) in populations
    ]

    fig4 = Figure(size=(900, 450))
    ax4 = Axis(
        fig4[1, 1],
        xlabel="Time (days)",
        ylabel="Depth (m)",
        title="Depth range of populations",
        yreversed=true
    )

    for (i, (B, name)) in enumerate(populations)
        shallow, deep = ranges[i]

        lines!(
            ax4, tk, shallow,
            label="$(name) shallow boundary"
        )

        lines!(
            ax4, tk, deep,
            label="$(name) deep boundary",
            linestyle=:dash
        )
    end

    Legend(fig4[1, 2], ax4)
    save("$(prefix)_biomass_depth_range.png", fig4)

    return nothing
end

# Function to plot depth integrated average biomass as a function of one resource supply rate
function plot_one_resource_sweep(results; window_days=30, xlabel="Resource supply", savefile="sweep_results.png",
                                 threshold_integrated=0.1)

    # Calculate steady-state biomass for every simulation
    summary = [
        merge(
            r,
            steady_state_biomass(r.output_file; window_days=window_days, threshold_integrated=threshold_integrated)
        )
        for r in results
    ]

    # Sort by resource supply
    sort!(summary, by = r -> r.value)

    # Extract x and y values
    x = [r.value for r in summary]

    Bae = [r.Bae for r in summary]
    Ban = [r.Ban for r in summary]
    Bauto = [r.Bauto for r in summary]

    # Extract biomass centers
    center_ae = [r.center_ae for r in summary]
    center_an = [r.center_an for r in summary]
    center_auto = [r.center_auto for r in summary]

    # Create figure
    fig = Figure(size=(850, 750))

    # ---------------- Abundance panel ----------------

    ax1 = Axis(
        fig[1, 1],
        xlabel=xlabel,
        ylabel="Integrated biomass (mmol N / m²)",
        title="Steady-state microbial abundance"
    )

    scatterlines!(ax1, x, Bae, label="Aerobic heterotroph", color=:blue)
    scatterlines!(ax1, x, Ban, label="Denitrifier", color=:green)
    scatterlines!(ax1, x, Bauto, label="Sulfide oxidizer", color=:yellow)

    Legend(fig[1, 2], ax1)

    # ---------------- Biomass center panel ----------------

    ax2 = Axis(
        fig[2, 1],
        xlabel=xlabel,
        ylabel="Biomass center depth (m)",
        title="Steady-state center of biomass",
        yreversed=true
    )

    scatterlines!(ax2, x, center_ae, label="Aerobic heterotroph", color=:blue)
    scatterlines!(ax2, x, center_an, label="Denitrifier", color=:green)
    scatterlines!(ax2, x, center_auto, label="Sulfide oxidizer", color=:yellow)

    Legend(fig[2, 2], ax2)

    # Save figure
    save(savefile, fig)

    return fig, summary
end

# create a 3 panel heatmap showing the relative abundance of each microbial population as a function of two resource supply rates
function plot_two_resource_relative(results; window_days=30, savefile="two_resource_relative.png", threshold_integrated=0.1)

    # Unique resource supply values
    om_values = sort(unique(r.value1 for r in results))
    no3_values = sort(unique(r.value2 for r in results))

    n_om = length(om_values)
    n_no3 = length(no3_values)

    # Matrices: rows = OM, columns = NO3
    relative = [
        fill(NaN, n_om, n_no3) for _ in 1:3
    ]

    # Calculate metrics for every simulation
    for r in results

        metrics = steady_state_biomass(r.output_file; window_days=window_days, threshold_integrated=threshold_integrated)

        Bae = metrics.Bae
        Ban = metrics.Ban
        Bauto = metrics.Bauto

        biomass = (Bae, Ban, Bauto)

        i = findfirst(==(r.value1), om_values)
        j = findfirst(==(r.value2), no3_values)

        for k in 1:3

            other_biomass = sum(biomass) - biomass[k]

            if biomass[k] + other_biomass > 0
                relative[k][i, j] =
                    log10((biomass[k] + 1e-12) /
                          (other_biomass + 1e-12))
            end
        end
    end

    # Plot
    fig = Figure(size=(1400, 450))

    names = (
        "Aerobic heterotroph",
        "Denitrifier",
        "Sulfide oxidizer"
    )

    # Use one shared color range for comparison
    finite_values = vcat([
        filter(isfinite, A) for A in relative
    ]...)

    limit = isempty(finite_values) ? 1.0 :
            max(abs(minimum(finite_values)),
                abs(maximum(finite_values)))

    limit = max(limit, 0.1)

    for k in 1:3

        ax = Axis(
            fig[1, k],
            xlabel="NO3 supply",
            ylabel="OM supply",
            title=names[k],
            xticks = (no3_values, string.(no3_values)),
            yticks = (om_values, string.(om_values))
        )

        hm = heatmap!(
            ax,
            no3_values,
            om_values,
            permutedims(relative[k]),
            colormap=:balance,
            colorrange=(-limit, limit)
        )

        Colorbar(fig[1, 4], hm, label="log10(biomass / other biomass)")
    end

    save(savefile, fig)

    return fig, relative
end

# create a 3 panel heatmap showing the center of the biomass of each microbial population as a function of 
# two resource supply rates
function plot_two_resource_center(results; window_days=30, savefile="two_resource_centers.png", threshold_integrated=0.1)

    # Unique resource supply values
    om_values = sort(unique(r.value1 for r in results))
    no3_values = sort(unique(r.value2 for r in results))

    n_om = length(om_values)
    n_no3 = length(no3_values)

    centers = [
        fill(NaN, n_om, n_no3) for _ in 1:3
    ]

    for r in results

        metrics = steady_state_biomass(r.output_file; window_days=window_days, threshold_integrated=threshold_integrated)

        values = (
            metrics.center_ae,
            metrics.center_an,
            metrics.center_auto
        )

        i = findfirst(==(r.value1), om_values)
        j = findfirst(==(r.value2), no3_values)

        for k in 1:3
            centers[k][i, j] = values[k]
        end
    end

    fig = Figure(size=(1400, 450))

    names = (
        "Aerobic heterotroph",
        "Denitrifier",
        "Sulfide oxidizer"
    )

    for k in 1:3

        ax = Axis(
            fig[1, k],
            xlabel="NO₃ supply",
            ylabel="OM supply",
            title=names[k]
        )

        hm = heatmap!(
            ax,
            no3_values,
            om_values,
            permutedims(relative[k]),
            colormap=:viridis,
            colorrange=(0, 15)
        )

        Colorbar(fig[1, 4], hm, label="Center of biomass (m)")
    end

    save(savefile, fig)

    return fig, centers
end

# plot supply profiles
function plot_supply_profiles(supply, sim;
                              savefile="supply_profiles.png")

    # Vertical cell centers
    dz = sim.depth / sim.nz
    z = collect(range(-sim.depth + dz/2,
                       -dz/2,
                       length=sim.nz))

    depth = -z

    # Evaluate the three profile functions at every cell center
    om_profile = supply.om.profile.(z)
    no3_profile = supply.no3.profile.(z)

    profiles = (
        (om_profile, "OM", supply.om.total),
        (no3_profile, "NO₃", supply.no3.total)
    )

    fig = Figure(size=(1100, 400))

    for (i, (profile, name, total)) in enumerate(profiles)

        ax = Axis(
            fig[1, i],
            xlabel="Relative supply profile",
            ylabel="Depth (m)",
            title=name,
            yreversed=true
        )

        lines!(ax, profile, depth, linewidth=2)
        scatter!(ax, profile, depth, markersize=6)

    end

    save(savefile, fig)

    return fig
end

# plot biomass profiles in 3 panels for each microbial population
function plot_biomass_profiles(output_file; savefile="biomass_profiles.png")
    
    # Read biomass time series
    Baet = FieldTimeSeries(output_file, "Bae")
    Bant = FieldTimeSeries(output_file, "Ban")
    Bautot = FieldTimeSeries(output_file, "Bauto")
    t = Baet.times ./ day
    z = znodes(Baet)
    nt = length(t)

    biomass = ((Baet,   "Bae (umol N / L)"),
               (Bant,   "Ban (umol N / L)"),
               (Bautot, "Bauto (umol N / L)"))

    fig = Figure(size = (1500, 950), fontsize = 14)

    for (i, (f, name)) in enumerate(biomass)
        ax = Axis(fig[1, i]; title = name,
                  xlabel = "concentration",
                  ylabel = "z (m)")
        lines!(ax, interior(f, 1, 1, :, nt), z; linewidth = 2.5)
    end

    save(savefile, fig)

    return fig
end

# plot nutrient profiles in 4 panels for each resource
function plot_resource_profiles(output_file; savefile="resource_profiles.png")
    
    # Read biomass time series
    O2t = FieldTimeSeries(output_file, "O2")
    NO3t = FieldTimeSeries(output_file, "NO3")
    OMt = FieldTimeSeries(output_file, "OM")
    HSt = FieldTimeSeries(output_file, "HS")
    t = O2t.times ./ day
    z = znodes(O2t)
    nt = length(t)

    resources = ((O2t,   "O2 (umol O2 / L)"),
                  (NO3t,   "NO3 (umol NO3 / L)"),
                  (OMt,    "OM (umol OM / L)"),
                  (HSt,    "HS (umol HS / L)"))

    fig = Figure(size = (1500, 950), fontsize = 14)

    for (i, (f, name)) in enumerate(resources)
        ax = Axis(fig[1, i]; title = name,
                  xlabel = "concentration",
                  ylabel = "z (m)")
        lines!(ax, interior(f, 1, 1, :, nt), z; linewidth = 2.5)
    end

    save(savefile, fig)

    return fig
end

# Plot convergence of biomass over time


function plot_biomass_convergence(output_file; savefile="biomass_convergence.png")

    # Read biomass time series
    Baet = FieldTimeSeries(output_file, "Bae")
    Bant = FieldTimeSeries(output_file, "Ban")
    Bautot = FieldTimeSeries(output_file, "Bauto")

    # Time in days
    t = Baet.times ./ day

    # Get depth information
    z = collect(znodes(Baet))
    dz = abs(z[2] - z[1])

    # Extract biomass matrices (time × depth)
    Bae = extract_ts(Baet, :)
    Ban = extract_ts(Bant, :)
    Bauto = extract_ts(Bautot, :)

    # Calculate convergence metrics
    function calculate_convergence(B)

        total = vec(depth_integral(B, dz))

        total_change = fill(NaN, length(t))
        profile_change = fill(NaN, length(t))

        for i in 2:length(t)

            # Relative change in integrated biomass
            total_change[i] =
                abs(total[i] - total[i-1]) /
                max(abs(total[i]), 1e-12)

            # Relative change in the full vertical profile
            old_profile = B[i-1, :]
            new_profile = B[i, :]

            profile_change[i] =
                sum(abs.(new_profile .- old_profile)) * dz /
                max(sum(abs.(new_profile)) * dz, 1e-12)
        end

        return (
            total_biomass = total,
            total_change = total_change,
            profile_change = profile_change
        )
    end

    ae = calculate_convergence(Bae)
    an = calculate_convergence(Ban)
    auto = calculate_convergence(Bauto)

    # ---------------- plotting ----------------

    fig = Figure(size=(950, 900))

    # Panel 1: integrated biomass
    ax1 = Axis(
        fig[1, 1],
        xlabel = "Time (days)",
        ylabel = "Integrated biomass (mmol N/m²)",
        title = "Total biomass"
    )

    # Panel 2: total biomass convergence
    ax2 = Axis(
        fig[2, 1],
        xlabel = "Time (days)",
        ylabel = "Relative change",
        title = "Integrated biomass convergence",
        yscale = log10
    )

    # Panel 3: spatial profile convergence
    ax3 = Axis(
        fig[3, 1],
        xlabel = "Time (days)",
        ylabel = "Relative change",
        title = "Vertical profile convergence",
        yscale = log10
    )

    populations = [
        (ae, "Aerobic heterotroph", :blue),
        (an, "Denitrifier", :green),
        (auto, "Sulfide oxidizer", :yellow),
    ]

    for (result, label, color) in populations
        lines!(ax1, t, result.total_biomass, label=label, color=color)
        lines!(ax2, t, result.total_change, label=label, color=color)
        lines!(ax3, t, result.profile_change, label=label, color=color)
    end

    Legend(fig[2, 2], ax2)

    save(savefile, fig)

    return fig
end


