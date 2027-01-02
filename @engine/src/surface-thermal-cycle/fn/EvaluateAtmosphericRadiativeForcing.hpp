#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "atmosphere-state/fn/AtmosphericRayleighOptics.hpp"
#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"
#include "surface-thermal-cycle/fn/InternalThermalHarmonicHelpers.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceThermalCycle {

// Derived clear-sky shortwave transmittance, cloud cover fraction, and atmospheric moisture supply extracted directly
// from committed PlanetAtmosphereState without depending on @render.
struct AtmosphericRadiativeForcing {
    double cloudCoverFraction = 0.0;
    double surfaceSolarTransmittance = 1.0;
    double atmosphericMoistureSupplyFraction = 0.0;
};

// Evaluates cloud cover, clear-sky surface solar transmittance, and atmospheric moisture supply strictly from
// PlanetAtmosphereState and surface gravity (exact clear vacuum = {0, 1, 0} when pressure <= 0).
[[nodiscard]] inline AtmosphericRadiativeForcing evaluateAtmosphericRadiativeForcing(
    const simulation::atmosphereState::PlanetAtmosphereState& atmosphere, double surfaceGravityMetersPerSecondSquared,
    bool atmosphereActive) noexcept {
    using namespace simulation::atmosphereState;
    using simulation::math::evaluateSmoothStep;
    const double totalPressure =
        atmosphereActive ? std::max(0.0, detail::sanitizeFiniteDouble(atmosphere.surfacePressurePascals)) : 0.0;
    if (!(totalPressure > 0.0)) {
        return AtmosphericRadiativeForcing{};
    }
    const double pressureScale = totalPressure / standardAtmospherePascals;
    const double waterPartialPressure =
        std::max(0.0, detail::sanitizeFiniteDouble(atmosphere.waterVaporPartialPressurePascals));
    const double waterFraction = std::clamp(waterPartialPressure / totalPressure, 0.0, 1.0);
    const double carbonDioxideFraction = std::clamp(
        std::max(0.0, detail::sanitizeFiniteDouble(atmosphere.carbonDioxidePartialPressurePascals)) / totalPressure,
        0.0, 1.0);
    const double nitrogenFraction = std::clamp(
        std::max(0.0, detail::sanitizeFiniteDouble(atmosphere.nitrogenPartialPressurePascals)) / totalPressure, 0.0,
        1.0);
    const double oxygenFraction = std::clamp(
        std::max(0.0, detail::sanitizeFiniteDouble(atmosphere.oxygenPartialPressurePascals)) / totalPressure, 0.0, 1.0);
    const double silicateFraction = std::clamp(
        std::max(0.0, detail::sanitizeFiniteDouble(atmosphere.silicateVaporPartialPressurePascals)) / totalPressure,
        0.0, 1.0);
    const double steamSaturation = detail::sanitizeUnitDouble(atmosphere.steamSaturationFraction);
    const double silicateCondensate = detail::sanitizeUnitDouble(atmosphere.silicateCondensateFraction);
    const double denseSteamBoost = std::clamp(std::log1p(waterPartialPressure / 2'000.0) / 6.0, 0.0, 1.0);
    const double waterCloudCoverage =
        steamSaturation * evaluateSmoothStep(0.0, 0.25 * standardAtmospherePascals, totalPressure) *
        evaluateSmoothStep(0.0, 250.0, waterPartialPressure) * (0.38 + 0.54 * denseSteamBoost);
    const double totalCloudCoverage = std::clamp(std::max(waterCloudCoverage, 0.82 * silicateCondensate), 0.0, 0.96);

    const double rayleighMultiplier = computeRayleighColumnMultiplier(
        totalPressure, std::max(detail::sanitizeFiniteDouble(surfaceGravityMetersPerSecondSquared, 9.80665), 0.05),
        std::max(detail::sanitizeFiniteDouble(atmosphere.meanMolarMassKilogramsPerMole, 0.02897), 1.0e-3),
        nitrogenFraction, carbonDioxideFraction, waterFraction, silicateFraction, oxygenFraction);
    const double visibleRayleighOpticalDepth = 0.11340 * rayleighMultiplier;
    const double aerosolOpticalDepth =
        steamSaturation * (0.045 + 0.50 * denseSteamBoost) * std::min(1.0, pressureScale * 0.65) +
        1.40 * silicateCondensate;
    const double clearSkyTransmittance =
        std::clamp(std::exp(-(0.55 * visibleRayleighOpticalDepth + 0.75 * aerosolOpticalDepth)), 0.02, 1.0);
    const double moistureSupply =
        std::clamp(evaluateSmoothStep(0.0, referenceAtmosphericPressureActivationUpperPascals, totalPressure) *
                       std::max(evaluateSmoothStep(50.0, 600.0, waterPartialPressure), 0.75 * steamSaturation),
                   0.0, 1.0);
    return AtmosphericRadiativeForcing{
        .cloudCoverFraction = totalCloudCoverage,
        .surfaceSolarTransmittance = clearSkyTransmittance,
        .atmosphericMoistureSupplyFraction = moistureSupply,
    };
}

} // namespace derivean::engine::surfaceThermalCycle
