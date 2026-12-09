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