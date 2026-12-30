# function to sweep over a vector of values for one resource
function one_resource_experiment(bgc, supply, ic, sim; resource = :om, values, output_dir = "experiments")
    # make a container for each condition and the file it is saved in
    results = []

    # iterate over sweep values
    for value in values

        # change supply of selected resource
        new_resource = merge(getproperty(supply, resource), (total = value,))
        
        # update the supply with the new resource
        new_supply = merge(supply, NamedTuple{(resource,)}((new_resource,)))

        # define output file for this condition
        output_file = joinpath(output_dir, "$(resource)_$(value).jld2")

        # run the simulation
        run_sim(bgc, new_supply, ic, sim, output_file)

        # save the simlation conditions and file output
        record = (
            resource = resource,
            value = value,
            output_file = output_file   
        )

        # store the result
        push!(results, record)

        # plot profiles of the end state of the simulation
        profile_dir = joinpath(output_dir, "profiles")
        mkpath(profile_dir)
        f1 = plot_biomass_profiles(output_file; savefile="$(profile_dir)/$(resource)_$(value)_biomass_profile.png")
        f2 = plot_resource_profiles(output_file; savefile="$(profile_dir)/$(resource)_$(value)_resource_profile.png")
    end

    return results
end

# function to do a matrix experiment, sweeping over two resources simultaneously
function two_resource_experiment(bgc, supply, ic, sim; resource1 = :om, resource2 = :no3, values1, values2, output_dir = "experiments")
    # make a container for each condition and the file it is saved in
    results = []

    # iterate over sweep values for the first resource
    for value1 in values1
        for value2 in values2

            # change supply of the first resource
            new_resource1 = merge(getproperty(supply, resource1), (total = value1,))

            # change supply of the second resource
            new_resource2 = merge(getproperty(supply, resource2), (total = value2,))

            # update the supply with the new resources
            new_supply = merge(supply, NamedTuple{(resource1,)}((new_resource1,)))
            new_supply = merge(new_supply, NamedTuple{(resource2,)}((new_resource2,)))

            # define output file for this condition
            output_file = joinpath(output_dir, "$(resource1)_$(value1)_$(resource2)_$(value2).jld2")

            # run the simulation
            run_sim(bgc, new_supply, ic, sim, output_file)

            # save the simlation conditions and file output
            record = (
                resource1 = resource1,
                value1 = value1,
                resource2 = resource2,
                value2 = value2,
                output_file = output_file   
            )

            # store the result
            push!(results, record)
            
        end
    end

    return results
end

# sweep over depth profile for one resource
function one_param_experiment(bgc, supply, ic, sim, values; parameter=:K_bio, output_dir="bgc_param_sweep")
    mkpath(output_dir)

    results = []

    for value in values

        # Check that the parameter exists in bgc
        if !hasproperty(bgc, parameter)
            error("Parameter $parameter does not exist in bgc.")
        end

        # Update the parameter in the biogeochemical settings
        new_bgc = merge(bgc, NamedTuple{(parameter,)}((value,)))

        # Output file
        value_string = string(value)
        output_file = joinpath(
            output_dir,
            "bgc_$(parameter)_$(value_string).jld2"
        )

        # Message to track the current parameter value being tested
        println("Running with $parameter = $value")

        # Run the simulation with the updated biogeochemical settings
        run_sim(new_bgc, supply, ic, sim, output_file)

        # Log the parameter and value tested as well as the associated output file
        push!(results, (
            parameter=parameter,
            value=value,
            output_file=output_file
        ))

        # plot profiles of the end state of the simulation
        profile_dir = joinpath(output_dir, "profiles")
        mkpath(profile_dir)
        f1 = plot_biomass_profiles(output_file; savefile="$(profile_dir)/$(parameter)_$(value)_biomass_profile.png")
        f2 = plot_resource_profiles(output_file; savefile="$(profile_dir)/$(parameter)_$(value)_resource_profile.png")

        # plot convergence of biomass over time
        convergence_dir = joinpath(output_dir, "convergence")
        mkpath(convergence_dir)
        f3 = plot_biomass_convergence(output_file; savefile="$(convergence_dir)/$(parameter)_$(value)_biomass_convergence.png")
    end

    return results
end

# sweep over parameters of profiles
function run_profile_sweep(bgc, supply, ic, sim, values; resource=:om, parameter=:k, output_dir="profile_sweep",
                           profile_kwargs=NamedTuple(), normalize=true)

    mkpath(output_dir)

    results = []

    for value in values

        # Get the current resource settings
        resource_settings = getproperty(supply, resource)

        # Update the selected profile parameter
        kwargs = merge(profile_kwargs, NamedTuple{(parameter,)}((value,)))

        # Create the new profile function
        new_profile = (z; extra_kwargs...) -> resource_settings.profile(z; merge(kwargs, (; extra_kwargs...))...)

        # Update the resource settings
        new_resource_settings = merge(resource_settings, (profile=new_profile,))

        # Update the overall supply configuration
        new_supply = merge(supply, NamedTuple{(resource,)}((new_resource_settings,)))

        # Output file
        output_file = joinpath(
            output_dir,
            "$(resource)_$(parameter)_$(value).jld2"
        )

        println("Running $resource with $parameter = $value")

        run_sim(bgc, new_supply, ic, sim, output_file; normalize_source = normalize)

        push!(results, (
            resource=resource,
            parameter=parameter,
            value=value,
            output_file=output_file
        ))

        # plot profiles of the end state of the simulation
        profile_dir = joinpath(output_dir, "profiles")
        mkpath(profile_dir)
        f1 = plot_biomass_profiles(output_file; savefile="$(profile_dir)/$(parameter)_$(value)_biomass_profile.png")
        f2 = plot_resource_profiles(output_file; savefile="$(profile_dir)/$(parameter)_$(value)_resource_profile.png")

        # plot convergence of biomass over time
        convergence_dir = joinpath(output_dir, "convergence")
        mkpath(convergence_dir)
        f3 = plot_biomass_convergence(output_file; savefile="$(convergence_dir)/$(parameter)_$(value)_biomass_convergence.png")
    end

    return results
end