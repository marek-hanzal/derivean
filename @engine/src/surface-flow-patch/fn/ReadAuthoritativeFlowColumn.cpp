#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/BuildSeawaterFlowMixture.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/HydrousMaterialEquationOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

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
    const auto& iron = simulation::thermodynamics::ironEquationOfState;
    const auto surfaceProperties = surfaceExplorer::readSurfaceColumnProperties(planetSnapshot, columnIndex);
    const auto bulkCrust = simulation::planetColumns::computeColumnCrustBulkProperties(*columns, columnIndex);
    const double crustThicknessMeters = std::max(1.0, bulkCrust.totalThicknessMeters);
    const double effectiveSurfaceLiquidFraction =
        bulkCrust.totalMassKilograms > 0.0
            ? surfaceExplorer::readColumnEffectiveSurfaceLiquidFraction(*columns, columnIndex)
            : 0.0;
    const double surfaceLiquidMassKilograms = bulkCrust.totalMassKilograms * effectiveSurfaceLiquidFraction;
    const double felsicMassFraction = bulkCrust.felsicMassFraction;
    const double ironMassFraction = bulkCrust.ironMassFraction;
    const double basaltMassFraction = std::max(0.0, 1.0 - felsicMassFraction - ironMassFraction);
    const auto crustPhase =
        simulation::planetColumns::computeCrustPhaseProperties(felsicMassFraction, ironMassFraction);
    const double cellAreaSquareMeters = columns->grid->cellAreasSquareMeters[columnIndex];
    const double totalWaterMassKilograms = std::max(0.0, columns->waterMassKilograms[columnIndex]);
    const double surfaceIceMassKilograms =
        columnIndex < columns->surfaceIceMassKilograms.size()
            ? std::clamp(columns->surfaceIceMassKilograms[columnIndex], 0.0, totalWaterMassKilograms)
            : 0.0;
    const double unfrozenLiquidWaterMassKilograms = std::max(0.0, totalWaterMassKilograms - surfaceIceMassKilograms);
    const double waterColumnMassPerMeter =
        cellAreaSquareMeters * simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const double availableWaterDepthMeters = (waterColumnMassPerMeter > 0.0 && totalWaterMassKilograms > 0.0)
                                                 ? (totalWaterMassKilograms / waterColumnMassPerMeter)
                                                 : 0.0;
    const double unfrozenLiquidWaterDepthMeters =
        (waterColumnMassPerMeter > 0.0 && unfrozenLiquidWaterMassKilograms > 0.0)
            ? (unfrozenLiquidWaterMassKilograms / waterColumnMassPerMeter)
            : 0.0;
    // Require genuinely unfrozen liquid water beneath any floating sea-ice cover so columns frozen solid to bedrock
    // (surfaceIceMassKilograms == waterMassKilograms) never activate liquid ocean waves.
    const bool hasLiquidSurfaceWater =
        unfrozenLiquidWaterDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters;
    const double availableLiquidDepth = hasLiquidSurfaceWater
                                            ? availableWaterDepthMeters
                                            : (effectiveSurfaceLiquidFraction > basalt.meltPercolationThreshold
                                                   ? (bulkCrust.totalThicknessMeters * effectiveSurfaceLiquidFraction)
                                                   : 0.0);
    const bool atmosphereActive = columns->parameters.enableAtmosphere &&
                                  std::isfinite(columns->atmosphere.surfacePressurePascals) &&
                                  columns->atmosphere.surfacePressurePascals > 0.0;
    const double bareSurfaceBondAlbedo =
        std::clamp(basaltMassFraction * basalt.surfaceBondAlbedo + felsicMassFraction * felsic.surfaceBondAlbedo +
                       ironMassFraction * iron.surfaceBondAlbedo,
                   0.0, 1.0);
    double effectiveSurfaceBondAlbedo = bareSurfaceBondAlbedo;
    double atmosphericInfraredOpticalDepth = 0.0;
    if (atmosphereActive) {
        if (columns->atmosphere.totalAtmosphericGasMassKilograms() > 0.0) {
            const double atmosphereTemperatureKelvin =
                (std::isfinite(planetSnapshot.balance.meanSurfaceTemperatureKelvin) &&
                 planetSnapshot.balance.meanSurfaceTemperatureKelvin > 0.0)
                    ? planetSnapshot.balance.meanSurfaceTemperatureKelvin
                    : columns->surfaceTemperatureKelvin[columnIndex];
            const auto radiative = simulation::columnAtmosphere::evaluateAtmosphericRadiativeProperties(
                columns->atmosphere, gravityMagnitude, atmosphereTemperatureKelvin, bareSurfaceBondAlbedo,
                planetSnapshot.balance.waterMassKilograms);
            const double atmosphericShortwaveAlbedo = std::clamp(radiative.atmosphericShortwaveAlbedo, 0.0, 1.0);
            effectiveSurfaceBondAlbedo =
                std::clamp(1.0 - (1.0 - bareSurfaceBondAlbedo) * (1.0 - atmosphericShortwaveAlbedo),
                           bareSurfaceBondAlbedo, std::max(bareSurfaceBondAlbedo, 0.72));
            atmosphericInfraredOpticalDepth = (std::isfinite(columns->atmosphere.infraredOpticalDepth) &&
                                               columns->atmosphere.infraredOpticalDepth > 0.0)
                                                  ? columns->atmosphere.infraredOpticalDepth
                                                  : std::max(0.0, radiative.infraredOpticalDepth);
        } else {
            if (std::isfinite(columns->atmosphere.effectiveBondAlbedo)) {
                effectiveSurfaceBondAlbedo = std::clamp(columns->atmosphere.effectiveBondAlbedo, bareSurfaceBondAlbedo,
                                                        std::max(bareSurfaceBondAlbedo, 0.72));
            }
            if (std::isfinite(columns->atmosphere.infraredOpticalDepth)) {
                atmosphericInfraredOpticalDepth = std::max(0.0, columns->atmosphere.infraredOpticalDepth);
            }
        }
    }
    const double greenhouseBlanketingFactor =
        (atmosphereActive && std::isfinite(columns->atmosphere.greenhouseBlanketingFactor))
            ? std::max(columns->atmosphere.greenhouseBlanketingFactor, 1.0)
            : 1.0;
    const double radiatingSurfaceEmissivity =
        atmosphereActive ? computeAtmosphereTaperedSurfaceEmissivity(surfaceProperties.surfaceThermalEmissivity,
                                                                     atmosphericInfraredOpticalDepth)
                         : surfaceProperties.surfaceThermalEmissivity;

    if (hasLiquidSurfaceWater) {
        const auto& water = simulation::thermodynamics::waterEquationOfState;
        const double surfaceSkinKelvin = columns->surfaceTemperatureKelvin[columnIndex];
        const double liquidBulkKelvin =
            std::max(surfaceSkinKelvin, simulation::columnHydrosphere::seaIceFreezingOnsetTemperatureKelvin);
        const double waterEmissivity = atmosphereActive
                                           ? computeAtmosphereTaperedSurfaceEmissivity(water.surfaceThermalEmissivity,
                                                                                       atmosphericInfraredOpticalDepth)
                                           : water.surfaceThermalEmissivity;
        columnData.fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Water;
        columnData.elevationMeters = columns->elevationMeters[columnIndex] + availableWaterDepthMeters;
        columnData.temperatureKelvin = liquidBulkKelvin;
        columnData.surfaceSkinTemperatureKelvin = surfaceSkinKelvin;
        columnData.pressurePascals = surfaceProperties.pressureGigapascals * 1.0e9;
        columnData.greenhouseBlanketingFactor = greenhouseBlanketingFactor;
        columnData.ironFraction = 0.0;
        columnData.liquidMassFraction = 1.0;
        columnData.availableLiquidDepthMeters = availableWaterDepthMeters;
        columnData.shellThicknessMeters = availableWaterDepthMeters;
        columnData.gravityMetersPerSecondSquared = gravityMagnitude;
        columnData.substrateTemperatureKelvin = liquidBulkKelvin;
        columnData.substrateConductanceWattsPerSquareMeterKelvin = 0.0;
        columnData.thermalExpansivityPerKelvin = water.thermalExpansionCoefficientPerKelvin;
        columnData.globalTangentVelocityMetersPerSecond = {0.0, 0.0, 0.0};
        columnData.matteAlbedoRgb = surfaceProperties.matteAlbedoRgb;

        auto& mixture = columnData.mixture;
        mixture = buildSeawaterSurfaceFlowMixture(waterEmissivity, simulation::columnHydrosphere::openOceanBondAlbedo);
        mixture.totalMassKilograms = columns->waterMassKilograms[columnIndex];
        mixture.totalVolumeCubicMeters = cellAreaSquareMeters * availableWaterDepthMeters;
        mixture.liquidMassKilograms = mixture.totalMassKilograms;
        mixture.liquidVolumeCubicMeters = mixture.totalVolumeCubicMeters;
        columnData.valid = true;
        return columnData;
    }

    columnData.fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
    columnData.elevationMeters = columns->elevationMeters[columnIndex];
    columnData.temperatureKelvin = columns->crustTemperatureKelvin[columnIndex];
    columnData.surfaceSkinTemperatureKelvin = columns->surfaceTemperatureKelvin[columnIndex];
    columnData.pressurePascals = surfaceProperties.pressureGigapascals * 1.0e9;
    columnData.greenhouseBlanketingFactor = greenhouseBlanketingFactor;
    columnData.ironFraction = surfaceProperties.ironFraction;
    columnData.liquidMassFraction = effectiveSurfaceLiquidFraction;
    columnData.availableLiquidDepthMeters = availableLiquidDepth;
    columnData.shellThicknessMeters = crustThicknessMeters;
    columnData.gravityMetersPerSecondSquared = gravityMagnitude;
    columnData.substrateTemperatureKelvin = columns->mantleTemperatureKelvin[columnIndex];
    columnData.substrateConductanceWattsPerSquareMeterKelvin =
        basalt.thermalConductivityWattsPerMeterKelvin / std::max(columns->lithosphereThicknessMeters[columnIndex], 1.0);
    columnData.thermalExpansivityPerKelvin = basalt.thermalExpansionCoefficientPerKelvin;
    columnData.globalTangentVelocityMetersPerSecond = {0.0, 0.0, 0.0};
    columnData.matteAlbedoRgb = surfaceProperties.matteAlbedoRgb;

    // Bulk crustal mass, volume, liquid inventory, density, conductivity, and phase properties inherit the full bulk
    // crust (basalt + felsic + metallic iron) so local thermal and mobile-layer evolution match PlanetColumns enthalpy,
    // BuildAuthoritativeCrustalReliefData, and InterpolateAuthoritativeFlowColumn consistently.
    auto& mixture = columnData.mixture;
    mixture.totalMassKilograms = bulkCrust.totalMassKilograms;
    mixture.totalVolumeCubicMeters = bulkCrust.totalVolumeCubicMeters;
    mixture.liquidMassKilograms = surfaceLiquidMassKilograms;
    mixture.liquidVolumeCubicMeters = bulkCrust.totalVolumeCubicMeters * effectiveSurfaceLiquidFraction;
    mixture.densityKilogramsPerCubicMeter = bulkCrust.bulkDensityKilogramsPerCubicMeter;
    mixture.specificHeatCapacityJoulesPerKilogramKelvin = crustPhase.specificHeatJoulesPerKilogramKelvin;
    mixture.latentHeatOfFusionJoulesPerKilogram = crustPhase.latentHeatJoulesPerKilogram;
    mixture.firstMeltSolidusTemperatureKelvin = crustPhase.solidusTemperatureKelvin;
    mixture.massWeightedSolidusTemperatureKelvin = crustPhase.solidusTemperatureKelvin;
    mixture.liquidusTemperatureKelvin = crustPhase.liquidusTemperatureKelvin;
    mixture.liquidViscosityPascalSeconds = basalt.liquidViscosityPascalSeconds;
    mixture.solidReferenceViscosityPascalSeconds = basalt.solidReferenceViscosityPascalSeconds;
    mixture.meltPercolationThreshold = basalt.meltPercolationThreshold;
    mixture.thermalConductivityWattsPerMeterKelvin =
        basaltMassFraction * basalt.thermalConductivityWattsPerMeterKelvin +
        felsicMassFraction * felsic.thermalConductivityWattsPerMeterKelvin +
        ironMassFraction * iron.thermalConductivityWattsPerMeterKelvin;
    mixture.surfaceEmissivity = radiatingSurfaceEmissivity;
    mixture.surfaceAlbedo = effectiveSurfaceBondAlbedo;
    columnData.valid = true;
    return columnData;
}

} // namespace derivean::engine::surfaceFlowPatch
