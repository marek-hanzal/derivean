// Cohesive lateral-climate column initialization and hot-cold sparse system setup (293 lines): fuses column radiative
// forcing, ocean-heat exchange coefficients, and initial Newton temperature guess in one parallel pass.
#pragma once

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EffectiveClimateGeothermalCoupling.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/HumidityRadiativeForcingHelpers.hpp"
#include "column-climate/fn/LateralClimateSurfaceScan.hpp"
#include "column-climate/schema/LateralClimateHeatTransportInputs.hpp"
#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

struct LateralClimateColumnParameters {
    std::vector<double> effectiveRadiativeEmissivity;
    std::vector<double> absorbedSolarFluxWattsPerSquareMeter;
    std::vector<double> cloudShortwaveFluxAnomalyWattsPerSquareMeter;
    std::vector<double> geothermalConductanceWattsPerSquareMeterKelvin;
    std::vector<double> crustTemperatureKelvin;
    std::vector<double> potentialTemperatureKelvin;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t) noexcept {
        scratchMemory::borrowPooledVector(effectiveRadiativeEmissivity, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(absorbedSolarFluxWattsPerSquareMeter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(cloudShortwaveFluxAnomalyWattsPerSquareMeter, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(geothermalConductanceWattsPerSquareMeterKelvin, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(crustTemperatureKelvin, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(potentialTemperatureKelvin, minimumColumnCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(effectiveRadiativeEmissivity);
        scratchMemory::returnPooledVector(absorbedSolarFluxWattsPerSquareMeter);
        scratchMemory::returnPooledVector(cloudShortwaveFluxAnomalyWattsPerSquareMeter);
        scratchMemory::returnPooledVector(geothermalConductanceWattsPerSquareMeterKelvin);
        scratchMemory::returnPooledVector(crustTemperatureKelvin);
        scratchMemory::returnPooledVector(potentialTemperatureKelvin);
    }
};

inline void prepareLateralClimateColumnParameters(
    const planetColumns::PlanetColumns& columns, const LateralClimateSurfaceScan& surfaceScan,
    const LateralClimateHeatTransportInputs& inputs, double specificHeatAirJoulesPerKilogramKelvin,
    std::span<const double> terrestrialSnowCoverFraction, std::span<const double> warmStartPotentialTemperatureKelvin,
    std::vector<double>& localGreenhouseFactorOut, std::vector<double>& elevationLapseCoolingOut,
    LateralClimateColumnParameters& parametersOut, core::WorkQueue* workQueue) {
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
    parametersOut.cloudShortwaveFluxAnomalyWattsPerSquareMeter.assign(cellCount, 0.0);
    parametersOut.geothermalConductanceWattsPerSquareMeterKelvin.assign(cellCount, 0.0);
    parametersOut.crustTemperatureKelvin.assign(cellCount, 288.0);
    parametersOut.potentialTemperatureKelvin.assign(cellCount, 288.0);

    HumidityRadiativeContrastState humidityContrast{};
    scratchMemory::ScopedPooledVector<double> centeredHumidityAnomalyScratch(cellCount);
    humidityContrast.centeredHumidityAnomaly.swap(centeredHumidityAnomalyScratch.get());

    struct ScopedHumidityAnomalyReturn final {
        std::vector<double>& activeBuffer;
        std::vector<double>& pooledBuffer;

        ~ScopedHumidityAnomalyReturn() noexcept {
            activeBuffer.swap(pooledBuffer);
        }
    };

    const ScopedHumidityAnomalyReturn humidityAnomalyReturn{humidityContrast.centeredHumidityAnomaly,
                                                            centeredHumidityAnomalyScratch.get()};
    prepareHumidityRadiativeContrastState(columns, surfaceScan, inputs.atmosphereActive, humidityContrast, workQueue);
    const bool applyCloudShortwaveAnomaly = humidityContrast.active && (inputs.solarConstantWattsPerSquareMeter > 0.0);

    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    constexpr double cosmicBackground = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    constexpr double cosmicBackgroundFourth = cosmicBackground * cosmicBackground * cosmicBackground * cosmicBackground;
    const bool hasLatitudeFactors = inputs.latitudeInsolationFactors.size() == cellCount;
    const bool hasWarmStart = warmStartPotentialTemperatureKelvin.size() == cellCount;

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double heightAboveSeaLevel =
                    std::max(0.0, surfaceScan.surfaceBoundaryHeightMeters[index] - surfaceScan.seaLevelReferenceMeters);
                const double baseLocalGreenhouse =
                    applyLapseRate ? evaluateLocalGreenhouseFactor(baseGreenhouse, heightAboveSeaLevel,
                                                                   lapseRateKelvinPerMeter, referenceTemperature)
                                   : baseGreenhouse;
                const double localGreenhouse =
                    humidityContrast.active
                        ? std::max(1.0, 1.0 + (baseLocalGreenhouse - 1.0) *
                                                  (1.0 + humidityGreenhouseBlanketingContrastFraction *
                                                             humidityContrast.radiativeCouplingWeight *
                                                             humidityContrast.centeredHumidityAnomaly[index]))
                        : baseLocalGreenhouse;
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
                const double vegetationCarbonDensity =
                    columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(columns, index);
                const double bareBondAlbedo = columnHydrosphere::computeColumnSurfaceBondAlbedo(
                    basaltFraction, felsicFraction, ironFraction, surfaceScan.waterDepthMeters[index],
                    columns.surfaceIceFraction[index], columns.surfaceTemperatureKelvin[index], snowCover,
                    vegetationCarbonDensity);
                const double rawLatitudeFactor = hasLatitudeFactors ? inputs.latitudeInsolationFactors[index] : 1.0;
                const double absorbedSolarFlux = columnThermal::computeColumnAbsorbedSolarFluxWattsPerSquareMeter(
                    inputs.solarConstantWattsPerSquareMeter, rawLatitudeFactor, bareBondAlbedo,
                    inputs.atmosphericShortwaveAlbedo, inputs.meanBareBondAlbedo, inputs.globalEffectiveBondAlbedo,
                    inputs.atmosphereActive);
                if (applyCloudShortwaveAnomaly) {
                    const double deltaCloudAlbedo = humidityCloudShortwaveAlbedoContrast *
                                                    humidityContrast.radiativeCouplingWeight *
                                                    humidityContrast.centeredHumidityAnomaly[index];
                    parametersOut.cloudShortwaveFluxAnomalyWattsPerSquareMeter[index] =
                        -0.25 * inputs.solarConstantWattsPerSquareMeter * rawLatitudeFactor * (1.0 - bareBondAlbedo) *
                        deltaCloudAlbedo;
                }

                const double crustConductivity =
                    basaltFraction * thermodynamics::basaltEquationOfState.thermalConductivityWattsPerMeterKelvin +
                    felsicFraction * thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin +
                    ironFraction * thermodynamics::ironEquationOfState.thermalConductivityWattsPerMeterKelvin;
                const auto lithosphereGeometry = planetColumns::computeColumnLithosphereGeometryForCrustThickness(
                    columns, static_cast<std::uint32_t>(index), bulk.totalThicknessMeters);
                const double cellArea = std::max(columns.grid->cellAreasSquareMeters[index], 1.0);
                const auto geothermalCoupling = evaluateEffectiveClimateGeothermalCoupling(
                    bulk, cellArea, lithosphereGeometry.thermalLithosphereThicknessMeters, crustConductivity,
                    columns.crustTemperatureKelvin[index], columns.mantleTemperatureKelvin[index],
                    inputs.thermalSubstepDurationSeconds);
                const double climateGeothermalConductance = geothermalCoupling.conductanceWattsPerSquareMeterKelvin;
                const double crustTemperature = geothermalCoupling.interiorTemperatureKelvin;

                parametersOut.effectiveRadiativeEmissivity[index] = effectiveEmissivity;
                parametersOut.absorbedSolarFluxWattsPerSquareMeter[index] = absorbedSolarFlux;
                parametersOut.geothermalConductanceWattsPerSquareMeterKelvin[index] = climateGeothermalConductance;
                parametersOut.crustTemperatureKelvin[index] = crustTemperature;

                if (hasWarmStart && std::isfinite(warmStartPotentialTemperatureKelvin[index]) &&
                    warmStartPotentialTemperatureKelvin[index] >= cosmicBackground + lapseCooling) {
                    parametersOut.potentialTemperatureKelvin[index] = warmStartPotentialTemperatureKelvin[index];
                } else {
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
            }
        });

    if (applyCloudShortwaveAnomaly) {
        removeAreaWeightedMeanFluxAnomaly(*columns.grid, parametersOut.cloudShortwaveFluxAnomalyWattsPerSquareMeter,
                                          workQueue);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    parametersOut.absorbedSolarFluxWattsPerSquareMeter[index] +=
                        parametersOut.cloudShortwaveFluxAnomalyWattsPerSquareMeter[index];
                }
            });
    }
}

// Applies one damped Newton update to potentialTemperatureKelvin keeping T_s >= cosmicBackground, returning max |dT|.
[[nodiscard]] inline double applyDampedClimateNewtonStep(
    std::size_t cellCount, std::size_t cellChunkSize, std::size_t cellChunkCount,
    std::span<const double> newtonStepKelvin, std::span<const double> elevationLapseCoolingKelvin,
    std::vector<double>& potentialTemperatureKelvin, planetColumns::DeterministicChunkBuffer<double>& chunkMaximumStep,
    planetColumns::DeterministicChunkBuffer<double>& chunkMinimumDamping, core::WorkQueue* workQueue) {
    constexpr double cosmicBackground = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    double* maximumStepPointer = chunkMaximumStep.data();
    double* minimumDampingPointer = chunkMinimumDamping.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximum = 0.0;
            double localDamping = 1.0;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double stepValue = newtonStepKelvin[index];
                localMaximum = std::max(localMaximum, std::abs(stepValue));
                if (stepValue < 0.0) {
                    const double currentTemperature =
                        potentialTemperatureKelvin[index] - elevationLapseCoolingKelvin[index];
                    if (currentTemperature > cosmicBackground + 1.0) {
                        const double allowedCooling =
                            lateralClimateMaximumRelativeCoolingStepFraction * (currentTemperature - cosmicBackground);
                        if (-stepValue > allowedCooling) {
                            localDamping = std::min(localDamping, allowedCooling / (-stepValue));
                        }
                    }
                }
            }
            maximumStepPointer[chunkIndex] = localMaximum;
            minimumDampingPointer[chunkIndex] = localDamping;
        });

    double maximumStep = 0.0;
    double dampingFactor = 1.0;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        maximumStep = std::max(maximumStep, maximumStepPointer[chunkIndex]);
        dampingFactor = std::min(dampingFactor, minimumDampingPointer[chunkIndex]);
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto backgroundVector = highway::Set(doubleTag, cosmicBackground);
            const auto dampingVector = highway::Set(doubleTag, dampingFactor);
            const double* stepData = newtonStepKelvin.data();
            const double* lapseData = elevationLapseCoolingKelvin.data();
            double* potentialData = potentialTemperatureKelvin.data();
            std::size_t index = beginIndex;
            for (; index + laneCount <= endIndex; index += laneCount) {
                const auto minimumPotential =
                    highway::Add(backgroundVector, highway::LoadU(doubleTag, lapseData + index));
                const auto updated = highway::MulAdd(dampingVector, highway::LoadU(doubleTag, stepData + index),
                                                     highway::LoadU(doubleTag, potentialData + index));
                highway::StoreU(highway::Max(minimumPotential, updated), doubleTag, potentialData + index);
            }
            for (; index < endIndex; ++index) {
                const double minimumPotential = cosmicBackground + lapseData[index];
                potentialData[index] =
                    std::max(minimumPotential, potentialData[index] + dampingFactor * stepData[index]);
            }
        });
    return maximumStep;
}

} // namespace derivean::simulation::columnClimate::detail
