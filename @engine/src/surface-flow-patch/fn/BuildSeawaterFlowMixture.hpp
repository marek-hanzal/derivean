#pragma once

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-flow/schema/SurfaceFlowMixtureProperties.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "thermodynamics/constant/HydrousMaterialEquationOfState.hpp"

#include <algorithm>

namespace derivean::engine::surfaceFlowPatch {

// Single-owner physical seawater mixture properties drawn strictly from credited waterEquationOfState (Wagner & Pruss
// 2002; Feistel & Wagner 2006) and columnHydrosphere constants (Millero 1978 / TEOS-10; Perovich 1996).
[[nodiscard]] inline simulation::surfaceFlow::SurfaceFlowMixtureProperties buildSeawaterSurfaceFlowMixture(
    double surfaceEmissivity, double surfaceAlbedo) noexcept {
    const auto& water = simulation::thermodynamics::waterEquationOfState;
    return simulation::surfaceFlow::SurfaceFlowMixtureProperties{
        .densityKilogramsPerCubicMeter = simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter,
        .specificHeatCapacityJoulesPerKilogramKelvin = water.specificHeatCapacityJoulesPerKilogramKelvin,
        .latentHeatOfFusionJoulesPerKilogram = simulation::columnHydrosphere::waterLatentHeatOfFusionJoulesPerKilogram,
        .firstMeltSolidusTemperatureKelvin = simulation::columnHydrosphere::seaIceSeawaterFreezingPointKelvin,
        .massWeightedSolidusTemperatureKelvin = simulation::columnHydrosphere::seaIceSeawaterFreezingPointKelvin,
        .liquidusTemperatureKelvin = simulation::columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin,
        .liquidViscosityPascalSeconds = water.liquidViscosityPascalSeconds,
        .solidReferenceViscosityPascalSeconds = water.solidReferenceViscosityPascalSeconds,
        .meltPercolationThreshold = water.meltPercolationThreshold,
        .thermalConductivityWattsPerMeterKelvin = water.thermalConductivityWattsPerMeterKelvin,
        .surfaceEmissivity = surfaceEmissivity,
        .surfaceAlbedo = surfaceAlbedo,
    };
}

// Normalizes a dry coastal cell on a Water tile so incoming seawater run-up inherits seawater equation-of-state and
// rheology instead of dry crustal basalt properties (preserving dry bed elevation, dry rock albedo, and dry skin).
inline void applySeawaterFluidPropertiesToDryWaterTileCell(
    simulation::surfaceFlow::SurfaceFlowCellState& cellInOut,
    const simulation::surfaceFlow::SurfaceFlowMixtureProperties& seawaterMixture,
    double seawaterTemperatureKelvin) noexcept {
    const double safeWaterTemperatureKelvin =
        std::max(seawaterTemperatureKelvin, simulation::columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin);
    cellInOut.temperatureKelvin = safeWaterTemperatureKelvin;
    cellInOut.densityKilogramsPerCubicMeter = seawaterMixture.densityKilogramsPerCubicMeter;
    cellInOut.liquidMassFraction = 0.0;
    cellInOut.specificHeatCapacityJoulesPerKilogramKelvin = seawaterMixture.specificHeatCapacityJoulesPerKilogramKelvin;
    cellInOut.latentHeatOfFusionJoulesPerKilogram = seawaterMixture.latentHeatOfFusionJoulesPerKilogram;
    cellInOut.solidusTemperatureKelvin = seawaterMixture.firstMeltSolidusTemperatureKelvin;
    cellInOut.liquidusTemperatureKelvin = seawaterMixture.liquidusTemperatureKelvin;
    cellInOut.liquidViscosityPascalSeconds = seawaterMixture.liquidViscosityPascalSeconds;
    cellInOut.solidReferenceViscosityPascalSeconds = seawaterMixture.solidReferenceViscosityPascalSeconds;
    cellInOut.meltPercolationThreshold = seawaterMixture.meltPercolationThreshold;
    cellInOut.thermalConductivityWattsPerMeterKelvin = seawaterMixture.thermalConductivityWattsPerMeterKelvin;
    cellInOut.surfaceEmissivity = seawaterMixture.surfaceEmissivity;
    cellInOut.surfaceAlbedo = seawaterMixture.surfaceAlbedo;
    cellInOut.substrateTemperatureKelvin = safeWaterTemperatureKelvin;
    cellInOut.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
    cellInOut.boundaryTemperatureKelvin = safeWaterTemperatureKelvin;
}

} // namespace derivean::engine::surfaceFlowPatch
