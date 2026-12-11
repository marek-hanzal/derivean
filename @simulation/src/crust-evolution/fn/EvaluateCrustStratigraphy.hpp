#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/schema/CrustCellState.hpp"
#include "crust-evolution/schema/CrustColumnStratigraphy.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

// Decompose a cell's conserved crustal column into pressure-partitioned metamorphic sublayers
// (sediment -> buoyant felsic -> densified deep felsic past 1.6 GPa -> shallow basalt ->
// garnet-granulite/eclogitized basalt past 0.70 GPa) plus its sub-crustal thermal mantle lithosphere
// (Green & Ringwood 1967; Molnar & Lyon-Caen 1988; Cloos 1993; Stein & Stein 1992).
[[nodiscard]] inline CrustColumnStratigraphy evaluateCrustColumnStratigraphy(
    const CrustCellState& cell, double mantlePotentialTemperatureKelvin, double surfaceTemperatureKelvin,
    double continentalThermalLithosphereThicknessMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    CrustColumnStratigraphy stratigraphy{};
    const double referenceDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    const double sedimentMass = sanitizeNonNegativeFinite(cell.sedimentMassPerSquareMeter);
    const double felsicMass = sanitizeNonNegativeFinite(cell.continentalFelsicMassPerSquareMeter);
    const double basaltMass = sanitizeNonNegativeFinite(cell.oceanicBasaltMassPerSquareMeter);

    double buoyantFelsicMass = felsicMass;
    double shallowBasaltMass = basaltMass;
    if (std::isfinite(surfaceGravityMetersPerSecondSquared) && surfaceGravityMetersPerSecondSquared > 0.0) {
        const double deepFelsicPressureColumn =
            deepLowerCrustDelaminationPressurePascals / surfaceGravityMetersPerSecondSquared;
        if (std::isfinite(deepFelsicPressureColumn)) {
            buoyantFelsicMass = std::min(felsicMass, std::max(0.0, deepFelsicPressureColumn - sedimentMass));
        }
        const double shallowBasaltPressureColumn =
            garnetGranuliteTransitionPressurePascals / surfaceGravityMetersPerSecondSquared;
        if (std::isfinite(shallowBasaltPressureColumn)) {
            shallowBasaltMass =
                std::min(basaltMass, std::max(0.0, shallowBasaltPressureColumn - (sedimentMass + felsicMass)));
        }
    }
    const double densifiedFelsicMass = felsicMass - buoyantFelsicMass;
    const double densifiedBasaltMass = basaltMass - shallowBasaltMass;

    stratigraphy.sedimentMassPerSquareMeter = sedimentMass;
    stratigraphy.buoyantFelsicMassPerSquareMeter = buoyantFelsicMass;
    stratigraphy.densifiedFelsicMassPerSquareMeter = densifiedFelsicMass;
    stratigraphy.shallowBasaltMassPerSquareMeter = shallowBasaltMass;
    stratigraphy.densifiedBasaltMassPerSquareMeter = densifiedBasaltMass;
    stratigraphy.totalCrustMassPerSquareMeter = sedimentMass + felsicMass + basaltMass;

    stratigraphy.sedimentThicknessMeters = sedimentMass / sedimentDensityKilogramsPerCubicMeter;
    stratigraphy.buoyantFelsicThicknessMeters = buoyantFelsicMass / continentalFelsicDensityKilogramsPerCubicMeter;
    stratigraphy.densifiedFelsicThicknessMeters = densifiedFelsicMass / referenceDensity;
    stratigraphy.shallowBasaltThicknessMeters = shallowBasaltMass / oceanicBasaltDensityKilogramsPerCubicMeter;
    stratigraphy.densifiedBasaltThicknessMeters = densifiedBasaltMass / subductedEclogiteDensityKilogramsPerCubicMeter;
    stratigraphy.effectiveCrustThicknessMeters =
        stratigraphy.sedimentThicknessMeters + stratigraphy.buoyantFelsicThicknessMeters +
        stratigraphy.densifiedFelsicThicknessMeters + stratigraphy.shallowBasaltThicknessMeters +
        stratigraphy.densifiedBasaltThicknessMeters;

    const double oceanicThermalThickness =
        computeOceanicThermalLithosphereThicknessMeters(sanitizeNonNegativeFinite(cell.plateThermalAgeSeconds));
    const double felsicThickness =
        stratigraphy.buoyantFelsicThicknessMeters + stratigraphy.densifiedFelsicThicknessMeters;
    const double continentalWeight =
        std::clamp(felsicThickness / continentalClassificationMinimumThicknessMeters, 0.0, 1.0);
    const double sanitizedContinentalLithosphere = (std::isfinite(continentalThermalLithosphereThicknessMeters) &&
                                                    continentalThermalLithosphereThicknessMeters > 0.0)
                                                       ? continentalThermalLithosphereThicknessMeters
                                                       : 0.0;
    stratigraphy.totalLithosphereThicknessMeters =
        std::lerp(oceanicThermalThickness, sanitizedContinentalLithosphere, continentalWeight);
    stratigraphy.subCrustMantleThicknessMeters =
        std::max(0.0, stratigraphy.totalLithosphereThicknessMeters - stratigraphy.effectiveCrustThicknessMeters);

    const double temperatureDropKelvin =
        (std::isfinite(mantlePotentialTemperatureKelvin) && std::isfinite(surfaceTemperatureKelvin))
            ? std::max(0.0, mantlePotentialTemperatureKelvin - surfaceTemperatureKelvin)
            : 0.0;
    stratigraphy.subCrustTemperatureDropKelvin =
        stratigraphy.totalLithosphereThicknessMeters > 0.0
            ? (temperatureDropKelvin *
               (stratigraphy.subCrustMantleThicknessMeters / stratigraphy.totalLithosphereThicknessMeters))
            : 0.0;
    return stratigraphy;
}

} // namespace derivean::simulation::crustEvolution
