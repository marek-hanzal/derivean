#include "cooling-telemetry/fn/BuildCoolingDiagnostics.hpp"

namespace derivean::application::ui {

simulation::planet::PlanetDiagnostics buildCoolingDiagnostics(
    const simulation::radialCooling::RadialCoolingState& coolingState,
    double initialEnergyJoulesPerSquareMeter,
    double radiatingAreaSquareMeters
) noexcept {
    simulation::planet::PlanetDiagnostics diagnostics{};
    diagnostics.meanTemperatureKelvin = coolingState.interior.meanTemperatureKelvin;
    diagnostics.totalThermalEnergyJoules =
        coolingState.surface.storedEnergyJoulesPerSquareMeter * radiatingAreaSquareMeters;
    diagnostics.totalRadiatedEnergyJoules =
        coolingState.surface.emittedEnergyJoulesPerSquareMeter * radiatingAreaSquareMeters;
    diagnostics.instantaneousRadiatedPowerWatts =
        coolingState.surface.radiativeFluxWattsPerSquareMeter * radiatingAreaSquareMeters;
    diagnostics.relativeEnergyBudgetDrift = (coolingState.surface.emittedEnergyJoulesPerSquareMeter -
        coolingState.interiorEnergyLossJoulesPerSquareMeter) /
        initialEnergyJoulesPerSquareMeter;
    return diagnostics;
}

} // namespace derivean::application::ui
