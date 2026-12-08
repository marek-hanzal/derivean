#include "cooling-telemetry/fn/BuildCoolingDiagnostics.hpp"

namespace derivean::application::ui {

simulation::planet::PlanetDiagnostics buildCoolingDiagnostics(
    const simulation::radiativeCooling::RadiativeCoolingState& coolingState,
    double initialEnergyJoulesPerSquareMeter,
    double radiatingAreaSquareMeters
) noexcept {
    simulation::planet::PlanetDiagnostics diagnostics{};
    diagnostics.meanTemperatureKelvin = coolingState.temperatureKelvin;
    diagnostics.totalThermalEnergyJoules =
        coolingState.storedEnergyJoulesPerSquareMeter * radiatingAreaSquareMeters;
    diagnostics.totalRadiatedEnergyJoules =
        coolingState.emittedEnergyJoulesPerSquareMeter * radiatingAreaSquareMeters;
    diagnostics.instantaneousRadiatedPowerWatts =
        coolingState.radiativeFluxWattsPerSquareMeter * radiatingAreaSquareMeters;
    diagnostics.relativeEnergyBudgetDrift = (coolingState.storedEnergyJoulesPerSquareMeter +
        coolingState.emittedEnergyJoulesPerSquareMeter - initialEnergyJoulesPerSquareMeter) /
        initialEnergyJoulesPerSquareMeter;
    return diagnostics;
}

} // namespace derivean::application::ui
