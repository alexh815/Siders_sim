import Pkg
# Activates the project environment where the notebook file lives
Pkg.activate("/home/ahochroth/research/siders_sim")

using Oceananigans
using Oceananigans.Units
using CairoMakie

# ---------------- time series outputs ----------------
O2t = FieldTimeSeries("three_layer_column.jld2", "O2")
NO3t = FieldTimeSeries("three_layer_column.jld2", "NO3")
OMt = FieldTimeSeries("three_layer_column.jld2", "OM")
HSt = FieldTimeSeries("three_layer_column.jld2", "HS")
Baet = FieldTimeSeries("three_layer_column.jld2", "Bae")
Bant = FieldTimeSeries("three_layer_column.jld2", "Ban")
Bautot = FieldTimeSeries("three_layer_column.jld2", "Bauto")
t = O2t.times ./ day
z = znodes(O2t)


# ---------------- palette (validated categorical slots, dataviz skill) ----------------
blue, orange, aqua, yellow = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
ink, muted, grid_col = "#0b0b0b", "#52514e", "#e1e0d9"
seq_blue = ("#9ec5f4", "#5598e7", "#256abf", "#104281")  # steps 200,350,500,650: light→dark, time-ordinal

fig = Figure(size = (1500, 950), fontsize = 14)

axkw = (; xgridcolor = grid_col, ygridcolor = grid_col,
          topspinevisible = false, rightspinevisible = false)

# ---------------- profile snapshots ----------------
nt = length(t)
snap        = [1, cld(nt, 2), nt]                       # start, middle, end
snap_cols   = [seq_blue[1], seq_blue[2], seq_blue[4]]   # light → dark = early → late
snap_labels = ["day $(round(Int, t[i]))" for i in snap]

resources = ((O2t,  "O₂ (umol / L)"),
             (NO3t, "NO₃ (umol / L)"),
             (OMt,  "OM (umol N / L)"),
             (HSt,  "HS (umol / L)"))

biomass = ((Baet,   "Bae (umol N / L)"),
           (Bant,   "Ban (umol N / L)"),
           (Bautot, "Bauto (umol N / L)"))

function profile_panel!(fig, row, col, f, name)
    ax = Axis(fig[row, col]; title = name,
              xlabel = "concentration",
              ylabel = col == 1 ? "z (m)" : "",
              axkw...)
    for (i, c) in zip(snap, snap_cols)
        lines!(ax, interior(f, 1, 1, :, i), z; color = c, linewidth = 2.5)
    end
    return ax
end

for (j, (f, name)) in enumerate(resources)
    profile_panel!(fig, 1, j, f, name)
end
for (j, (f, name)) in enumerate(biomass)
    profile_panel!(fig, 2, j, f, name)
end

Legend(fig[2, 4],
       [LineElement(color = c, linewidth = 2.5) for c in snap_cols],
       snap_labels, "Time";
       framevisible = false, valign = :center)

save("profile_snapshots.png", fig)
#fig