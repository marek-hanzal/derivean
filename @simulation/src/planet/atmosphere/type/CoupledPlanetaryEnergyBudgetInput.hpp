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

    // Issue #384: Atmospheric kinetic energy K = sum_i A_i (|P_1|^2/(2 m_1) + |P_2|^2/(2 m_2)) [J].
    double atmosphereKineticEnergyJoules = 0.0;
    double initialAtmosphereKineticEnergyJoules = 0.0;
};

} // namespace derivean::simulation::planet
