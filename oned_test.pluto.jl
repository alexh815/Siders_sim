### A Pluto.jl notebook ###
# v0.20.10

using Markdown
using InteractiveUtils

# ╔═╡ 1f8a592d-e1cf-44f6-9b83-ff8970615c53
begin
    import Pkg
    # Activates the project environment where the notebook file lives
    Pkg.activate("/home/ahochroth/research/siders_sim")

    using Oceananigans
    using CairoMakie
    using Printf
end

# ╔═╡ 2988d05e-c5aa-4df4-9222-55d7f33442fa
# build the model

begin
    # Build a 1-dim grid 128 grid points in z
    grid = RectilinearGrid(size=128, z=(0.0, 1.0), topology=(Flat, Flat, Bounded))

    # models diffusion
    closure = ScalarDiffusivity(κ=1)

    # build the actual model
    model = NonhydrostaticModel(grid; closure, tracers= (:T, :O2, :S))
end

# ╔═╡ bdadeb61-6219-4096-b29c-10af27bf8308
# Set up the initial conditions

begin
    # set initial condition for temperature (gaussian)
    width = 0.1
    initial_temperature(z) = exp(-z^2 / (2width^2))
    set!(model, T=initial_temperature)

    # set initial condition for O2
    max_O2 = 300
    initial_O2(z) = max_O2 * tanh(z / 0.5)
    set!(model, O2=initial_O2)

    # set initial condition for sulfur
    max_S = 50
    initial_S(z) = max_S * tanh((1-z) / 0.5)
    set!(model, S=initial_S)

    # Plot the initial condition
    set_theme!(Theme(fontsize = 20, linewidth=3))

    # Create copies of initial conditions for later comparison (so that pluto doesnt struggle to handle mutations)
    z_nodes    = znodes(model.tracers.T)
    T_initial  = copy(interior(model.tracers.T)[1, 1, :])
    O2_initial = copy(interior(model.tracers.O2)[1, 1, :])
    S_initial  = copy(interior(model.tracers.S)[1, 1, :])
end

# ╔═╡ e2c2e115-f24c-4abf-bab1-42120c966988
# Initial temperature profile
begin
    fig_t_init = Figure()
    ax_t_init = Axis(fig_t_init[1, 1], xlabel = "Temperature (ᵒC)", ylabel = "z")
    lines!(ax_t_init, model.tracers.T; label = "t = 0")
    fig_t_init
end

# ╔═╡ 4668b15f-24c9-4907-ab10-70d8232c77f5
# Initial nutrient profile
begin
    fig_nut_init = Figure()
    ax_nut_init = Axis(fig_nut_init[1, 1], xlabel = "Concentration (uM)", ylabel = "z")
    lines!(ax_nut_init, model.tracers.O2; label = "t = 0")
    lines!(ax_nut_init, model.tracers.S; label = "t = 0")
    fig_nut_init
end

# ╔═╡ 47b295c2-7ab1-41f4-885b-2f8aef516750
# Set up and run the simulation

begin
    # The time step is set to be 0.1 times the diffusion time scale, which is 
    # calculated based on the minimum grid spacing in z and the diffusivity κ. 
    # 1000 iterations
    min_Δz = minimum_zspacing(model.grid)

    # Find the minimum diffusion time scale for all tracers
    diffusion_time_scale_T = min_Δz^2 / model.closure.κ.T
    diffusion_time_scale_O2 = min_Δz^2 / model.closure.κ.O2
    diffusion_time_scale_S = min_Δz^2 / model.closure.κ.S
    diffusion_time_scale = min(diffusion_time_scale_T, diffusion_time_scale_O2, diffusion_time_scale_S)
    
    simulation = Simulation(model, Δt = 0.1 * diffusion_time_scale_T, stop_iteration = 20000)

    # run the simulation
    run!(simulation)
end

# ╔═╡ 7ae54594-9b8e-44a8-82d6-e2d9414640cc
# Visualize the change in temperature profile over time

begin
    fig_t = Figure()
    ax_t = Axis(fig_t[1, 1], xlabel = "Temperature (ᵒC)", ylabel = "z")

    lines!(ax_t, T_initial, z_nodes; label = "t = 0")

    label_T = @sprintf("t = %.3f", model.clock.time)
    lines!(ax_t, model.tracers.T; label = label_T)

    axislegend(ax_t)
    fig_t
end

# ╔═╡ 5d9bb013-3abc-4f2b-8957-c999703bbe9c
begin
    fig_nut = Figure()
    ax_nut = Axis(fig_nut[1, 1], xlabel = "Concentration (uM)", ylabel = "z")

    lines!(ax_nut, O2_initial, z_nodes; label = "O2, t = 0")
    lines!(ax_nut, S_initial, z_nodes; label = "S, t = 0")

    label_nut = @sprintf("t = %.3f", model.clock.time)
    lines!(ax_nut, model.tracers.O2; label = "O2, $label_nut")
    lines!(ax_nut, model.tracers.S;  label = "S, $label_nut")

    axislegend(ax_nut)
    fig_nut
end

# ╔═╡ Cell order:
# ╠═1f8a592d-e1cf-44f6-9b83-ff8970615c53
# ╠═2988d05e-c5aa-4df4-9222-55d7f33442fa
# ╠═bdadeb61-6219-4096-b29c-10af27bf8308
# ╠═e2c2e115-f24c-4abf-bab1-42120c966988
# ╠═4668b15f-24c9-4907-ab10-70d8232c77f5
# ╠═47b295c2-7ab1-41f4-885b-2f8aef516750
# ╠═7ae54594-9b8e-44a8-82d6-e2d9414640cc
# ╠═5d9bb013-3abc-4f2b-8957-c999703bbe9c
