#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::surfaceFlowPatch {

AuthoritativeFlowColumnData readAuthoritativeFlowColumnData(const planetRun::Snapshot& planetSnapshot,
                                                            std::uint32_t columnIndex) noexcept {
    AuthoritativeFlowColumnData columnData{};
    const auto* columns = planetSnapshot.columns();
    if (columns == nullptr || !columns->grid || columnIndex >= columns->columnCount()) {
        return columnData;
    }

    const double gravityMagnitude = columns->parameters.surfaceGravityMetersPerSecondSquared;
    if (!std::isfinite(gravityMagnitude) || !(gravityMagnitude > 0.0)) {
        return columnData;
    }

    const auto& basalt = simulation::thermodynamics::basaltEquationOfState;
    const auto surfaceProperties = surfaceExplorer::readSurfaceColumnProperties(planetSnapshot, columnIndex);
    const double crustThicknessMeters =
        std::max(1.0, columns->basaltThicknessMeters[columnIndex] + columns->felsicThicknessMeters[columnIndex]);
    const double liquidFraction = std::clamp(columns->surfaceLiquidFraction[columnIndex], 0.0, 1.0);
    const double availableLiquidDepth =
        liquidFraction > basalt.meltPercolationThreshold ? (crustThicknessMeters * liquidFraction) : 0.0;

    columnData.elevationMeters = columns->elevationMeters[columnIndex];
    columnData.temperatureKelvin = columns->crustTemperatureKelvin[columnIndex];
    columnData.surfaceSkinTemperatureKelvin = columns->surfaceTemperatureKelvin[columnIndex];
    columnData.pressurePascals = 0.0;
    columnData.ironFraction = 0.0;
    columnData.liquidMassFraction = liquidFraction;
    columnData.availableLiquidDepthMeters = availableLiquidDepth;
    columnData.shellThicknessMeters = crustThicknessMeters;
    columnData.gravityMetersPerSecondSquared = gravityMagnitude;
    columnData.substrateTemperatureKelvin = columns->mantleTemperatureKelvin[columnIndex];
    columnData.substrateConductanceWattsPerSquareMeterKelvin =
        basalt.thermalConductivityWattsPerMeterKelvin / std::max(columns->lithosphereThicknessMeters[columnIndex], 1.0);
    columnData.thermalExpansivityPerKelvin = basalt.thermalExpansionCoefficientPerKelvin;
    columnData.globalTangentVelocityMetersPerSecond = {0.0, 0.0, 0.0};
    columnData.matteAlbedoRgb = surfaceProperties.matteAlbedoRgb;

    auto& mixture = columnData.mixture;
    mixture.totalMassKilograms = columns->basaltMassKilograms[columnIndex] + columns->felsicMassKilograms[columnIndex];
    mixture.liquidMassKilograms = mixture.totalMassKilograms * liquidFraction;
    mixture.densityKilogramsPerCubicMeter = surfaceProperties.densityKilogramsPerCubicMeter;
    mixture.specificHeatCapacityJoulesPerKilogramKelvin = basalt.specificHeatCapacityJoulesPerKilogramKelvin;
    mixture.latentHeatOfFusionJoulesPerKilogram = basalt.latentHeatOfFusionJoulesPerKilogram;
    mixture.firstMeltSolidusTemperatureKelvin = basalt.solidus.referenceTemperatureKelvin;
    mixture.massWeightedSolidusTemperatureKelvin = basalt.solidus.referenceTemperatureKelvin;
    mixture.liquidusTemperatureKelvin = basalt.liquidus->referenceTemperatureKelvin;
    mixture.liquidViscosityPascalSeconds = basalt.liquidViscosityPascalSeconds;
    mixture.solidReferenceViscosityPascalSeconds = basalt.solidReferenceViscosityPascalSeconds;
    mixture.meltPercolationThreshold = basalt.meltPercolationThreshold;
    mixture.thermalConductivityWattsPerMeterKelvin = basalt.thermalConductivityWattsPerMeterKelvin;
    mixture.surfaceEmissivity = surfaceProperties.surfaceThermalEmissivity;
    mixture.surfaceAlbedo = basalt.surfaceBondAlbedo;
    columnData.valid = true;
    return columnData;
}

} // namespace derivean::engine::surfaceFlowPatch
