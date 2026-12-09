import Pkg

using Oceananigans
using Oceananigans.Units
using Oceananigans.OutputWriters
using Oceananigans.Grids: znode
using CairoMakie


# flat vertical profile
function flat(z)
    return 1
end

# decaying from surface
# scaled to Q, decay rate based on k
function surface_decay(z, k = 0.8)
    return exp.(-k * z)
end

# decaying from sediment
# scaled to Q, decay rate based on k and max depth H
function sed_decay(z, k = 0.8, H = 15)
    return exp.(-k * (H - z))
end

# localized source around a specific depth
# scaled to Q, width based on sig, centered at zs
function localized(z, zs = 7.5, sig = 1)
    return exp.(-0.5 * ((z - zs) / sig)^2)
end

# have a flat profile except for a peak in sediment at z = -15.0
function sed_hotspot(z, box_num = 32, f = 0.5)
    if z == -15.0
        return f
    else
        return (1 - f) / (box_num - 1)
    end
end
# Return a normalized source profile so that integrated source across all depths
# is equal to specified total source Q by normalizing function using Riemann sum
function normalized_source(z, dz, Q, profile)
    f = profile.(z)

    # Normalize using the depth-integrated profile
    normalization = sum(f .* dz)

    # Scaled source amount for each depth
    source_per_L = Q .* f ./ normalization  # umol / L / d
    
    # Convert to m3 since dz in m
    source_per_m3 = 1e3 .* source_per_L  # umol / m3 / d

    return source_per_m3
end