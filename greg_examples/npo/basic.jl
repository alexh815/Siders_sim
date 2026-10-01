using Oceananigans
using Oceananigans.Units

# --- 1. Define the Custom BGC System (Sources and Sinks) ---

# Growth rate of phytoplankton (dependent on Nutrient concentration and light)
@inline function growth_rate(z, t, N, p)
    # Simple exponential light attenuation with depth z (z is negative)
    I = p.I0 * exp(p.k_w * z) 
    # Michaelis-Menten / Monod nutrient limitation
    nutrient_limitation = N / (N + p.K_N)
    return p.μ_max * nutrient_limitation * (I / p.I0)
end

# Nutrient Forcing: Sinks due to Phytoplankton growth
@inline function nutrient_forcing(x, y, z, t, fields, p)
    N = fields.N # Extract tracer fields
    P = fields.P
    μ = growth_rate(z, t, N, p)
    return - μ * P
end

# Phytoplankton Forcing: Source from growth, sink from mortality
@inline function phytoplankton_forcing(x, y, z, t, fields, p)
    N = fields.N
    P = fields.P
    μ = growth_rate(z, t, N, p)
    return μ * P - p.m * P
end


