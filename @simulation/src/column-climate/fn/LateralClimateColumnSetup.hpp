#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/LateralClimateSurfaceScan.hpp"
#include "column-climate/schema/LateralClimateHeatTransportInputs.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

struct LateralClimateColumnParameters {
    std::vector<double> effectiveRadiativeEmissivity;
    std::vector<double> absorbedSolarFluxWattsPerSquareMeter;
    std::vector<double> geothermalConductanceWattsPerSquareMeterKelvin;
    std::vector<double> crustTemperatureKelvin;
    std::vector<double> potentialTemperatureKelvin;
};

inline void prepareLateralClimateColumnParameters(
    const planetColumns::PlanetColumns& columns, const LateralClimateSurfaceScan& surfaceScan,
    const LateralClimateHeatTransportInputs& inputs, double specificHeatAirJoulesPerKilogramKelvin,
    std::span<const double> terrestrialSnowCoverFraction, std::vector<double>& localGreenhouseFactorOut,
    std::vector<double>& elevationLapseCoolingOut, LateralClimateColumnParameters& parametersOut,
    core::WorkQueue* workQueue) {
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const double baseGreenhouse = inputs.atmosphereActive ? std::max(inputs.baseGreenhouseBlanketingFactor, 1.0) : 1.0;
    const bool applyLapseRate = inputs.atmosphereActive && (baseGreenhouse > 1.0) &&
                                !columns.parameters.uniformInsolationControl &&
                                (columns.atmosphere.surfacePressurePascals > 0.0);
    const double lapseRateKelvinPerMeter =
        applyLapseRate
            ? evaluateAtmosphericEnvironmentalLapseRateKelvinPerMeter(
                  columns.parameters.surfaceGravityMetersPerSecondSquared, specificHeatAirJoulesPerKilogramKelvin,
                  columns.atmosphere.surfacePressurePascals, surfaceScan.surfaceLiquidWaterAreaFraction)
            : 0.0;
    const double referenceTemperature =
        std::max(inputs.meanSurfaceTemperatureKelvin, minimumReferenceTemperatureForLapseKelvin);

    localGreenhouseFactorOut.assign(cellCount, baseGreenhouse);
    elevationLapseCoolingOut.assign(cellCount, 0.0);
    parametersOut.effectiveRadiativeEmissivity.assign(cellCount, 0.94);
    parametersOut.absorbedSolarFluxWattsPerSquareMeter.assign(cellCount, 0.0);
    parametersOut.geothermalConductanceWattsPerSquareMeterKelvin.assign(cellCount, 0.0);
    parametersOut.crustTemperatureKelvin.assign(cellCount, 288.0);
    parametersOut.potentialTemperatureKelvin.assign(cellCount, 288.0);

    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    constexpr double cosmicBackground = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    constexpr double cosmicBackgroundFourth = cosmicBackground * cosmicBackground * cosmicBackground * cosmicBackground;
    const bool hasLatitudeFactors = inputs.latitudeInsolationFactors.size() == cellCount;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double heightAboveSeaLevel =
                    std::max(0.0, surfaceScan.surfaceBoundaryHeightMeters[index] - surfaceScan.seaLevelReferenceMeters);
                const double localGreenhouse =
                    applyLapseRate ? evaluateLocalGreenhouseFactor(baseGreenhouse, heightAboveSeaLevel,
                                                                   lapseRateKelvinPerMeter, referenceTemperature)
                                   : baseGreenhouse;
                const double lapseCooling =
                    applyLapseRate ? evaluateElevationLapseCoolingKelvin(baseGreenhouse, heightAboveSeaLevel,
                                                                         lapseRateKelvinPerMeter, referenceTemperature)
                                   : 0.0;
                localGreenhouseFactorOut[index] = localGreenhouse;
                elevationLapseCoolingOut[index] = lapseCooling;

                const auto bulk =
                    planetColumns::computeColumnCrustBulkProperties(columns, static_cast<std::uint32_t>(index));
                const double felsicFraction = bulk.felsicMassFraction;
                const double ironFraction = bulk.ironMassFraction;
                const double basaltFraction = std::max(0.0, 1.0 - felsicFraction - ironFraction);
                const double bareEmissivity =
                    basaltFraction * thermodynamics::basaltEquationOfState.surfaceThermalEmissivity +
                    felsicFraction * thermodynamics::felsicEquationOfState.surfaceThermalEmissivity +
                    ironFraction * thermodynamics::ironEquationOfState.surfaceThermalEmissivity;
                const double effectiveEmissivity = columnThermal::computeColumnEffectiveRadiativeEmissivity(
                    bareEmissivity, inputs.atmosphericInfraredOpticalDepth, localGreenhouse, inputs.atmosphereActive);

                const double snowCover =
                    index < terrestrialSnowCoverFraction.size() ? terrestrialSnowCoverFraction[index] : 0.0;
                const double bareBondAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedo(
                    basaltFraction, felsicFraction, ironFraction, surfaceScan.waterDepthMeters[index],
                    columns.surfaceIceFraction[index], columns.surfaceTemperatureKelvin[index], snowCover);
                const double rawLatitudeFactor = hasLatitudeFactors ? inputs.latitudeInsolationFactors[index] : 1.0;
                const double absorbedSolarFlux = columnThermal::computeColumnAbsorbedSolarFluxWattsPerSquareMeter(
                    inputs.solarConstantWattsPerSquareMeter, rawLatitudeFactor, bareBondAlbedo,
                    inputs.atmosphericShortwaveAlbedo, inputs.meanBareBondAlbedo, inputs.globalEffectiveBondAlbedo,
                    inputs.atmosphereActive);

                const double crustConductivity =
                    basaltFraction * thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin +
                    felsicFraction * thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin +
                    ironFraction * thermodynamics::ironEquationOfState.thermalConductivityWattsPerMeterKelvin;
                const double thermalLidMeters =
                    columns.lithosphereThicknessMeters[index] + columns.cratonicKeelThicknessMeters[index];
                const double crustThicknessMeters = std::max(1.0, bulk.totalThicknessMeters);
                const double crustHalfDepthMeters =
                    std::max(1.0, 0.5 * std::min(crustThicknessMeters, thermalLidMeters));
                const double climateGeothermalConductance =
                    std::min(crustConductivity / crustHalfDepthMeters,
                             climateBalanceMaximumGeothermalConductanceWattsPerSquareMeterKelvin);
                const double crustTemperature = std::max(columns.crustTemperatureKelvin[index], cosmicBackground);

                parametersOut.effectiveRadiativeEmissivity[index] = effectiveEmissivity;
                parametersOut.absorbedSolarFluxWattsPerSquareMeter[index] = absorbedSolarFlux;
                parametersOut.geothermalConductanceWattsPerSquareMeterKelvin[index] = climateGeothermalConductance;
                parametersOut.crustTemperatureKelvin[index] = crustTemperature;

                const double spaceFlux = effectiveEmissivity * stefanBoltzmann * cosmicBackgroundFourth;
                const double localEquilibriumTemperature =
                    std::max(cosmicBackground, columnThermal::solveSurfaceSkinTemperatureKelvin(
                                                   crustTemperature, climateGeothermalConductance,
                                                   absorbedSolarFlux + spaceFlux, effectiveEmissivity));
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[index];
                const double warmStartTemperature =
                    surfaceTemperature > climateBalanceMoltenOrHotSurfaceThresholdKelvin
                        ? localEquilibriumTemperature
                        : std::clamp(surfaceTemperature, 0.5 * localEquilibriumTemperature,
                                     1.5 * localEquilibriumTemperature);
                parametersOut.potentialTemperatureKelvin[index] =
                    std::max(cosmicBackground, warmStartTemperature) + lapseCooling;
            }
        });
}

} // namespace derivean::simulation::columnClimate::detail
