#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

inline void buildWaterCondensationWeights(const planetColumns::PlanetColumns& columns,
                                          double preWaterPartialPressurePascals, double equilibriumTemperatureKelvin,
                                          std::vector<double>& weightsOut) {
    const std::uint32_t cellCount = columns.columnCount();
    weightsOut.assign(cellCount, 0.0);
    double totalWeight = 0.0;
    const double effectiveSaturationCeilingPascals =
        std::max(preWaterPartialPressurePascals,
                 computeWaterSaturationVaporPressurePascals(std::max(equilibriumTemperatureKelvin, 10.0)));
    if (effectiveSaturationCeilingPascals > 0.0) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
            if (surfaceTemperature >= waterCriticalPointTemperatureKelvin ||
                planetColumns::hasSurfaceAccessiblePercolatingMelt(surfaceTemperature,
                                                                   columns.surfaceLiquidFraction[cellIndex],
                                                                   columns.lithosphereThicknessMeters[cellIndex])) {
                continue;
            }
            const double localSaturation = computeWaterSaturationVaporPressurePascals(surfaceTemperature);
            if (localSaturation < effectiveSaturationCeilingPascals) {
                const double affinity =
                    std::clamp(1.0 - (localSaturation / effectiveSaturationCeilingPascals), 1.0e-6, 1.0);
                const double capacity =
                    computeColumnCrustThermalCapacity(columns, cellIndex).heatCapacityJoulesPerKelvin;
                const double weight = capacity * affinity;
                weightsOut[cellIndex] = weight;
                totalWeight += weight;
            }
        }
    }
    if (!(totalWeight > 0.0)) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
            if (surfaceTemperature < waterCriticalPointTemperatureKelvin &&
                surfaceTemperature <= equilibriumTemperatureKelvin &&
                !planetColumns::hasSurfaceAccessiblePercolatingMelt(surfaceTemperature,
                                                                    columns.surfaceLiquidFraction[cellIndex],
                                                                    columns.lithosphereThicknessMeters[cellIndex])) {
                const double capacity =
                    computeColumnCrustThermalCapacity(columns, cellIndex).heatCapacityJoulesPerKelvin;
                weightsOut[cellIndex] = capacity;
                totalWeight += capacity;
            }
        }
    }
    if (!(totalWeight > 0.0)) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (columns.surfaceTemperatureKelvin[cellIndex] < waterCriticalPointTemperatureKelvin) {
                weightsOut[cellIndex] =
                    computeColumnCrustThermalCapacity(columns, cellIndex).heatCapacityJoulesPerKelvin;
            }
        }
    }
}

inline double applyCondensedBufferEvaporationCooling(planetColumns::PlanetColumns& columns, double takenFromBuffer,
                                                     double equilibriumTemperatureKelvin,
                                                     std::vector<double>& bufferWeights, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    const double bufferLatentCooling =
        -takenFromBuffer * computeWaterLatentHeatOfVaporizationJoulesPerKilogram(equilibriumTemperatureKelvin);
    bufferWeights.assign(cellCount, 0.0);
    double bufferWeightSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0 || columns.surfaceIceMassKilograms[cellIndex] > 0.0) {
            const double capacity = computeColumnCrustThermalCapacity(columns, cellIndex).heatCapacityJoulesPerKelvin;
            bufferWeights[cellIndex] = capacity;
            bufferWeightSum += capacity;
        }
    }
    const double appliedBufferCooling =
        bufferWeightSum > 0.0
            ? transferWeightedCrustThermalEnergy(columns, bufferLatentCooling, bufferWeights, workQueue)
            : transferGlobalCrustThermalEnergy(columns, bufferLatentCooling, workQueue);
    columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedBufferCooling;
    return std::abs(bufferLatentCooling);
}

} // namespace derivean::simulation::columnAtmosphere::detail
