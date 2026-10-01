#using Plots
#using DifferentialEquations
using Oceananigans
using CairoMakie

# Build a 1-dim grid 128 grid points in z
grid = RectilinearGrid(size=128, z=(-0.5, 0.5), topology=(Flat, Flat, Bounded))

# models diffusion
closure = ScalarDiffusivity(κ=1)

# build the actual model
model = NonhydrostaticModel(grid; closure, tracers=:T)

# set initial condition for the tracer (in this case diffusion of gaussian)
# instantiate a gaussian with a width of 0.1 across grid centers in z
width = 0.1
initial_temperature(z) = exp(-z^2 / (2width^2))
set!(model, T=initial_temperature)

# Plot the initial condition
set_theme!(Theme(fontsize = 20, linewidth=3))

fig = Figure()
ax = Axis(fig[1, 1], xlabel = "Temperature (ᵒC)", ylabel = "z")
lines!(ax, model.tracers.T; label = "t = 0")
fig

# Set up the simulation
# The time step is set to be 0.1 times the diffusion time scale, which is 
# calculated based on the minimum grid spacing in z and the diffusivity κ. 
# 1000 iterations
min_Δz = minimum_zspacing(model.grid)
diffusion_time_scale = min_Δz^2 / model.closure.κ.T
simulation = Simulation(model, Δt = 0.1 * diffusion_time_scale, stop_iteration = 1000)

# run the simulation
run!(simulation)

# Visualize the output of the simulation (seeing how it changed between initial and final)
using Printf

label = @sprintf("t = %.3f", model.clock.time)
lines!(ax, model.tracers.T; label)
axislegend(ax)
fig

# Run simulation for longer and make a movie of the diffusion process
simulation.output_writers[:temperature] =
    JLD2Writer(model, model.tracers,
               filename = "one_dimensional_diffusion.jld2",
               schedule=IterationInterval(100),
               overwrite_existing = true)

simulation.stop_iteration += 10000
run!(simulation)

T_timeseries = FieldTimeSeries("one_dimensional_diffusion.jld2", "T")
times = T_timeseries.times

fig = Figure()
ax = Axis(fig[2, 1]; xlabel = "Temperature (ᵒC)", ylabel = "z")
xlims!(ax, 0, 1)

n = Observable(1)

T = @lift T_timeseries[$n]
lines!(T)

label = @lift "t = " * string(round(times[$n], digits=3))
Label(fig[1, 1], label, tellwidth=false)

fig

# Record the movie
frames = 1:length(times)

@info "Making an animation..."

record(fig, "one_dimensional_diffusion.mp4", frames, framerate=24) do i
    n[] = i
end

