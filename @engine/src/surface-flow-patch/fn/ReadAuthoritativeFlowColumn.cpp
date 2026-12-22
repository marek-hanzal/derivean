#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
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
    const auto& felsic = simulation::thermodynamics::felsicEquationOfState;
    const auto surfaceProperties = surfaceExplorer::readSurfaceColumnProperties(planetSnapshot, columnIndex);
    const auto bulkCrust = simulation::planetColumns::computeColumnCrustBulkProperties(*columns, columnIndex);
    const double crustThicknessMeters = std::max(1.0, bulkCrust.totalThicknessMeters);
    const double silicateLiquidFraction = std::clamp(columns->surfaceLiquidFraction[columnIndex], 0.0, 1.0);
    const double silicateLiquidMassKilograms = bulkCrust.silicateMassKilograms * silicateLiquidFraction;
    const double bulkLiquidMassFraction =
        bulkCrust.totalMassKilograms > 0.0
            ? std::clamp(silicateLiquidMassKilograms / bulkCrust.totalMassKilograms, 0.0, 1.0)
            : 0.0;
    const double cellAreaSquareMeters = std::max(columns->grid->cellAreasSquareMeters[columnIndex], 1.0);
    const double silicateVolumeCubicMeters = (columns->basaltMassKilograms[columnIndex] /
                                              simulation::planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) +
                                             (columns->felsicMassKilograms[columnIndex] /
                                              simulation::planetColumns::referenceFelsicDensityKilogramsPerCubicMeter);
    const double silicateThicknessMeters = silicateVolumeCubicMeters / cellAreaSquareMeters;
    const double silicateDensityKilogramsPerCubicMeter =
        silicateVolumeCubicMeters > 0.0 ? (bulkCrust.silicateMassKilograms / silicateVolumeCubicMeters)
                                        : simulation::planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const auto crustPhase = simulation::planetColumns::computeCrustPhaseProperties(bulkCrust.felsicMassFraction,
                                                                                   bulkCrust.ironMassFraction);
    const double availableLiquidDepth = silicateLiquidFraction > basalt.meltPercolationThreshold
                                            ? (silicateThicknessMeters * silicateLiquidFraction)
                                            : 0.0;
    const bool atmosphereActive = columns->parameters.enableAtmosphere &&
                                  std::isfinite(columns->atmosphere.surfacePressurePascals) &&
                                  columns->atmosphere.surfacePressurePascals > 0.0;
    const double bareSurfaceBondAlbedo = (1.0 - bulkCrust.felsicSilicateFraction) * basalt.surfaceBondAlbedo +
                                         bulkCrust.felsicSilicateFraction * felsic.surfaceBondAlbedo;
    const double effectiveSurfaceBondAlbedo =
        (atmosphereActive && std::isfinite(columns->atmosphere.effectiveBondAlbedo))
            ? std::clamp(columns->atmosphere.effectiveBondAlbedo, 0.0, 1.0)
            : bareSurfaceBondAlbedo;
    const double greenhouseBlanketingFactor =
        (atmosphereActive && std::isfinite(columns->atmosphere.greenhouseBlanketingFactor))
            ? std::max(columns->atmosphere.greenhouseBlanketingFactor, 1.0)
            : 1.0;

    columnData.elevationMeters = columns->elevationMeters[columnIndex];
    columnData.temperatureKelvin = columns->crustTemperatureKelvin[columnIndex];
    columnData.surfaceSkinTemperatureKelvin = columns->surfaceTemperatureKelvin[columnIndex];
    columnData.pressurePascals = surfaceProperties.pressureGigapascals * 1.0e9;
    columnData.greenhouseBlanketingFactor = greenhouseBlanketingFactor;
    columnData.ironFraction = surfaceProperties.ironFraction;
    columnData.liquidMassFraction = bulkLiquidMassFraction;
    columnData.availableLiquidDepthMeters = availableLiquidDepth;
    columnData.shellThicknessMeters = crustThicknessMeters;
    columnData.gravityMetersPerSecondSquared = gravityMagnitude;
    columnData.substrateTemperatureKelvin = columns->mantleTemperatureKelvin[columnIndex];
    columnData.substrateConductanceWattsPerSquareMeterKelvin =
        basalt.thermalConductivityWattsPerMeterKelvin / std::max(columns->lithosphereThicknessMeters[columnIndex], 1.0);
    columnData.thermalExpansivityPerKelvin = basalt.thermalExpansionCoefficientPerKelvin;
    columnData.globalTangentVelocityMetersPerSecond = {0.0, 0.0, 0.0};
    columnData.matteAlbedoRgb = surfaceProperties.matteAlbedoRgb;

    // Mobile surface-flow mass, liquid inventory, and density track the percolating silicate phase, while specific
    // heat, latent heat, and solidus/liquidus temperatures inherit the full bulk crustPhase (including
    // ironMassFraction) so local thermal evolution stays consistent with the authoritative PlanetColumns enthalpy law.
    auto& mixture = columnData.mixture;
    mixture.totalMassKilograms = bulkCrust.silicateMassKilograms;
    mixture.liquidMassKilograms = silicateLiquidMassKilograms;
    mixture.densityKilogramsPerCubicMeter = silicateDensityKilogramsPerCubicMeter;
    mixture.specificHeatCapacityJoulesPerKilogramKelvin = crustPhase.specificHeatJoulesPerKilogramKelvin;
    mixture.latentHeatOfFusionJoulesPerKilogram = crustPhase.latentHeatJoulesPerKilogram;
    mixture.firstMeltSolidusTemperatureKelvin = crustPhase.solidusTemperatureKelvin;
    mixture.massWeightedSolidusTemperatureKelvin = crustPhase.solidusTemperatureKelvin;
    mixture.liquidusTemperatureKelvin = crustPhase.liquidusTemperatureKelvin;
    mixture.liquidViscosityPascalSeconds = basalt.liquidViscosityPascalSeconds;
    mixture.solidReferenceViscosityPascalSeconds = basalt.solidReferenceViscosityPascalSeconds;
    mixture.meltPercolationThreshold = basalt.meltPercolationThreshold;
    mixture.thermalConductivityWattsPerMeterKelvin = basalt.thermalConductivityWattsPerMeterKelvin;
    mixture.surfaceEmissivity = surfaceProperties.surfaceThermalEmissivity;
    mixture.surfaceAlbedo = effectiveSurfaceBondAlbedo;
    columnData.valid = true;
    return columnData;
}

} // namespace derivean::engine::surfaceFlowPatch
