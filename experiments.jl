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
        mkpath("$(output_dir)/profiles")
        f1 = plot_biomass_profiles(output_file; savefile="$(output_dir)/profiles/$(resource)_$(value)_biomass_profile.png")
        f2 = plot_resource_profiles(output_file; savefile="$(output_dir)/profiles/$(resource)_$(value)_resource_profile.png")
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
function one_profile_experiment(bgc, supply, ic, sim; resource = :om, profiles, output_dir = "experiments")
    # make a container for each condition and the file it is saved in
    results = []

    # iterate over depth profiles
    for (i, profile) in enumerate(profiles)

        # change supply of selected resource
        new_resource = merge(getproperty(supply, resource), (profile = profile,))

        # update the supply with the new resource
        new_supply = merge(supply, NamedTuple{(resource,)}((new_resource,)))

        # define output file for this condition
        output_file = joinpath(output_dir, "$(resource)_depth_$(i).jld2")

        # run the simulation
        run_sim(bgc, new_supply, ic, sim, output_file)

        # store the result
        push!(results, output_file)
    end

    return results
end

# sweep over parameters of profiles
function run_profile_sweep(bgc, supply, ic, sim, values; resource=:om, parameter=:k, output_dir="profile_sweep",
                           profile_kwargs=NamedTuple())

    mkpath(output_dir)

    results = []

    for value in values

        # Get the current resource settings
        resource_settings = getproperty(supply, resource)

        # Update the selected profile parameter
        kwargs = merge(profile_kwargs, NamedTuple{(parameter,)}((value,)))

        # Create the new profile function
        new_profile = z -> resource_settings.profile(z; kwargs...)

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

        run_sim(bgc, new_supply, ic, sim, output_file)

        push!(results, (
            resource=resource,
            parameter=parameter,
            value=value,
            output_file=output_file
        ))
    end

    return results
end