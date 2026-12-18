# flat vertical profile
function flat(z)
    return 1
end

# decaying from surface
# scaled to Q, decay rate based on k
function surface_decay(z; k = 0.8, f0 = 0.0)
    return f0 + exp.(-k * z)
end

# decaying from sediment
# scaled to Q, decay rate based on k and max depth H
function sed_decay(z; k = 0.8, H = 15, f0 = 0.0)
    return f0 + exp.(-k * (H - z))
end

# localized source around a specific depth
# scaled to Q, width based on sig, centered at zs
function localized(z; zs = 7.5, sig = 1)
    return exp.(-0.5 * ((z - zs) / sig)^2)
end

# have a flat profile except for a peak in sediment at z = -15.0
function sed_hotspot(z; H=15, box_num=32, f=0.99)
    dz = H / box_num

    if z >= H - dz
        return f
    else
        return (1 - f) / (box_num - 1)
    end
end

# Return a normalized source profile so that integrated source across all depths
# is equal to specified total source Q by normalizing function using Riemann sum
function normalized_source(z, dz, Q, profile)

    # Evaluate the profile at every cell center
    f = profile.(z)

    # Normalize across the entire water column
    normalization = sum(f .* dz)

    # Convert the normalized areal supply to a volumetric supply
    # Q: umol / m^2 / day
    # result: umol / L / second
    source = (Q .* f ./ normalization) .* 1e-3 ./ 86400

    return source
end