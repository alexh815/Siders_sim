function competition_split!(du, u, p, t)
    o2, no3, om, Bae, Ban, Bfac = u
    o2_in, no3_in, om_in, Vmax_o2, Vmax_no3, Ko2, Kno3, Kom, Y_om_o2, Y_om_no3, max_f, penalty, d = p

    mm_om  = om  / (om  + Kom)
    mm_o2  = o2  / (o2  + Ko2)
    mm_no3 = no3 / (no3 + Kno3)

    ### Calculate resource uptake and growth for the timestep (used by all bugs)
    # separate resource uptake and biomass production/growth rate (Claude suggested)
    # Monod-style model needs only one yield linking substrate use to biomass to close the system -- use OM as primary yield that drives growth

    # Resource uptake calculation for OM using each pathway
    q_om_ae = Vmax_o2 * min(mm_om, mm_o2)
    q_om_an = Vmax_no3 * min(mm_om, mm_no3)

    # Calculate growth rates (yields only applied here, not in dynamical equations)
    u_ae = Y_om_o2 * q_om_ae
    u_an = Y_om_no3 * q_om_an

    # determine f (fraction of proteome devoted to each metabolism)
    # Set a limit on proteome split (max 80/20)
    # use clamp to avoid sharp discontinuities with solvers, and check to make sure not dividing by 0
    total_u = u_ae + u_an
    f = total_u > 0 ? clamp(u_ae / total_u, (1-max_f), max_f) : max_f

    # Rather than setting yields for O2 or NO3, consumption is in proportion to reaction stoichiometry
    r_o2 = 1.0           # suggested by Claude for CH2O + O2 --> CO2 + H2O
    r_no3 = 0.8          # suggested by Claude for denitrification (though no justification)

    
    ### Dynamical equations
    du[1] = do2 = d*(o2_in - o2) - r_o2 * q_om_ae * Bae - r_o2 * f * q_om_ae * Bfac
    du[2] = dno3 = d*(no3_in - no3) - r_no3 * q_om_an * Ban - r_no3 * (1-f) * q_om_an * Bfac
    du[3] = dom = d*(om_in - om) - q_om_ae * Bae - q_om_an * Ban - f* q_om_ae * Bfac - (1-f) * q_om_an * Bfac
    du[4] = dBae = (u_ae * Bae) - (d * Bae)
    du[5] = dBan = (u_an * Ban) - (d * Ban)
    du[6] = dBfac = f * u_ae * Bfac + (1-f) * u_an * Bfac - (d * Bfac)

end

function competition_switch!(du, u, p, t)
    o2, no3, om, Bae, Ban, Bfac = u
    o2_in, no3_in, om_in, Vmax_o2, Vmax_no3, Ko2, Kno3, Kom, Y_om_o2, Y_om_no3, max_f, penalty, d = p

    mm_om  = om  / (om  + Kom)
    mm_o2  = o2  / (o2  + Ko2)
    mm_no3 = no3 / (no3 + Kno3)

    ### Calculate resource uptake and growth for the timestep (used by all bugs)
    # separate resource uptake and biomass production/growth rate (Claude suggested)
    # Monod-style model needs only one yield linking substrate use to biomass to close the system -- use OM as primary yield that drives growth

    # Resource uptake calculation for OM using each pathway
    q_om_ae = Vmax_o2 * min(mm_om, mm_o2)
    q_om_an = Vmax_no3 * min(mm_om, mm_no3)

    # Calculate growth rates (yields only applied here, not in dynamical equations)
    u_ae = Y_om_o2 * q_om_ae
    u_an = Y_om_no3 * q_om_an

    # determine which metabolism the organism is using in the timestep based on what maximized growth rate
    # Note that this may result in a disconuity when u_ae = u_an, which may either slow down the solver or propogate some error
    o2_active = u_ae > u_an
    u_fac = o2_active ? u_ae : u_an

    # pick a penalty-- some cost to being able to switch metabolisms so that the facultative can never perform either as well as the specialists
    # set in params

    # Rather than setting yields for O2 or NO3, consumption is in proportion to reaction stoichiometry
    r_o2 = 1.0           # suggested by Claude for CH2O + O2 --> CO2 + H2O
    r_no3 = 0.8          # suggested by Claude for denitrification (though no justification)

    ### Dynamical equations
    du[1] = do2 = d*(o2_in - o2) - r_o2 * q_om_ae * Bae - (o2_active ? r_o2 * penalty * q_om_ae * Bfac : 0)
    du[2] = dno3 = d*(no3_in - no3) - r_no3 * q_om_an * Ban - (o2_active ? 0 : r_no3 * penalty * q_om_an * Bfac)
    du[3] = dom = d*(om_in - om) - q_om_ae * Bae - q_om_an * Ban - (o2_active ? penalty * q_om_ae * Bfac : penalty * q_om_an * Bfac)
    du[4] = dBae = (u_ae * Bae) - (d * Bae)
    du[5] = dBan = (u_an * Ban) - (d * Ban)
    du[6] = dBfac = (penalty * u_fac * Bfac) - (d * Bfac)

end