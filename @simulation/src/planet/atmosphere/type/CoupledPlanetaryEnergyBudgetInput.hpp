#pragma once

namespace derivean::simulation::planet {

// Shared global energy budget terms [J] for exact 5-term (vacuum) and 7-term + outgassing
// (atmosphere-active) conservation closure across CPU initialization and GPU readback diagnostics.
struct CoupledPlanetaryEnergyBudgetInput {
    bool atmosphereEnabled = false;
    bool interiorEnergyCoupled = false;

    double surfaceThermalEnergyJoules = 0.0;
    double initialSurfaceThermalEnergyJoules = 0.0;
    double lowerAtmosphereThermalEnergyJoules = 0.0;
    double initialLowerAtmosphereThermalEnergyJoules = 0.0;
    double upperAtmosphereThermalEnergyJoules = 0.0;
    double initialUpperAtmosphereThermalEnergyJoules = 0.0;

    double mantleEnergyDeltaJoules = 0.0;
    double initialMantleThermalEnergyJoules = 0.0;

    double totalRadiatedEnergyJoules = 0.0;
    double totalAbsorbedSolarEnergyJoules = 0.0;
    double totalRadiogenicEnergyJoules = 0.0;
    double totalOutgassedAtmosphereEnergyJoules = 0.0;

    // Issue #384: Atmospheric kinetic energy K = sum_i A_i (|P_1|^2/(2 m_1) + |P_2|^2/(2 m_2)) [J],
    // hydrostatic surface geopotential energy sum_i A_i (m_1 + m_2) * Phi_surface [J]
    // (Suarez & Takacs 1995 §3.2 eq. 23; Berrisford et al. 2011 §4.4 eq. 9),
    // outgassed surface geopotential energy [J], and moving-surface boundary lifting work [J]
    // (identically zero on stationary topography).
    double atmosphereKineticEnergyJoules = 0.0;
    double initialAtmosphereKineticEnergyJoules = 0.0;
    double atmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double initialAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules = 0.0;
    double totalAtmosphereSurfaceGeopotentialWorkJoules = 0.0;
};

} // namespace derivean::simulation::planet
