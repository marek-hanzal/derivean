#include "column-hydrosphere/fn/ResolveOceanBasalHeatFlux.hpp"

#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"

#include <cstdint>

namespace derivean::simulation::columnHydrosphere::detail {

std::span<const double> resolveOceanBasalHeatFluxForSeaIce(
    planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& cachedSurfaceWindField,
    double midpointElapsedSeconds, bool applyClimateWeatherCycle, std::vector<double>* oceanBasalHeatFluxCacheInOut,
    columnClimate::StepClimateTransferCache* stepClimateCache, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    bool hasSubFreezingOceanColumn = false;
    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0 &&
        !columns.parameters.uniformInsolationControl) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (columns.waterMassKilograms[cellIndex] > 0.0 &&
                (columns.surfaceTemperatureKelvin[cellIndex] < seaIceFreezingOnsetTemperatureKelvin ||
                 columns.surfaceIceMassKilograms[cellIndex] > 0.0)) {
                hasSubFreezingOceanColumn = true;
                break;
            }
        }
    }
    if (!hasSubFreezingOceanColumn) {
        return {};
    }

    if (!applyClimateWeatherCycle && oceanBasalHeatFluxCacheInOut != nullptr &&
        oceanBasalHeatFluxCacheInOut->size() == cellCount) {
        return *oceanBasalHeatFluxCacheInOut;
    }

    const double meanSurfaceTemperature =
        cachedSurfaceWindField.meanSurfaceTemperatureKelvin > 0.0
            ? cachedSurfaceWindField.meanSurfaceTemperatureKelvin
            : planetColumns::computeSolidAngleWeightedMean(grid.cellSolidAnglesSteradians,
                                                           columns.surfaceTemperatureKelvin, 288.0, workQueue);
    const auto currentOceanMask = columnClimate::computeActiveOceanMaskSignature(columns, meanSurfaceTemperature);
    const bool canReuseStepOcean = columnClimate::canReuseCachedOceanCirculation(
        stepClimateCache, cellCount, currentOceanMask, meanSurfaceTemperature,
        columns.atmosphere.surfacePressurePascals);
    thread_local scratchMemory::ManagedThreadLocalScratch<columnClimate::PlanetaryOceanCirculationField>
        computedOceanCirculationScratch{};
    const columnClimate::PlanetaryOceanCirculationField* activeOceanCirculation = nullptr;
    if (canReuseStepOcean) {
        activeOceanCirculation = &stepClimateCache->oceanCirculationField;
    } else {
        auto& targetOceanCirculation = (stepClimateCache != nullptr) ? stepClimateCache->oceanCirculationField
                                                                     : computedOceanCirculationScratch.get();
        const bool hasCachedStepWind = cachedSurfaceWindField.windSpeedTenMetersPerSecond.size() == cellCount;
        if (hasCachedStepWind) {
            columnClimate::evaluatePlanetaryOceanCirculationInto(columns, cachedSurfaceWindField,
                                                                 targetOceanCirculation, workQueue);
        } else {
            columnClimate::evaluatePlanetaryOceanCirculationInto(columns, targetOceanCirculation,
                                                                 midpointElapsedSeconds, workQueue);
        }
        activeOceanCirculation = &targetOceanCirculation;
        if (targetOceanCirculation.hasActiveOceanCirculation &&
            targetOceanCirculation.barotropicStreamfunctionCubicMetersPerSecond.size() == cellCount) {
            columnClimate::commitFloatWarmStartVector(
                targetOceanCirculation.barotropicStreamfunctionCubicMetersPerSecond,
                columns.oceanStreamfunctionWarmStartCubicMetersPerSecond, false);
        }
        if (stepClimateCache != nullptr) {
            const bool pairedWithCachedWind =
                applyClimateWeatherCycle && hasCachedStepWind && stepClimateCache->hasSurfaceWindField;
            columnClimate::recordCachedOceanCirculationMetadata(
                *stepClimateCache, currentOceanMask, meanSurfaceTemperature, columns.atmosphere.surfacePressurePascals,
                pairedWithCachedWind);
        }
    }

    thread_local scratchMemory::ManagedThreadLocalScratch<std::vector<double>> fallbackOceanBasalHeatFluxScratch{};
    std::vector<double>& targetBuffer = oceanBasalHeatFluxCacheInOut != nullptr
                                            ? *oceanBasalHeatFluxCacheInOut
                                            : fallbackOceanBasalHeatFluxScratch.get();
    if (activeOceanCirculation->hasActiveOceanCirculation &&
        activeOceanCirculation->oceanHeatConvergenceWattsPerSquareMeter.size() == cellCount) {
        targetBuffer.assign(cellCount, temperatePolarOceanHeatFluxWattsPerSquareMeter);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (activeOceanCirculation->activeOceanMask[cellIndex] != 0U) {
                targetBuffer[cellIndex] = columnClimate::computeOceanBasalHeatFluxWattsPerSquareMeter(
                    activeOceanCirculation->oceanHeatConvergenceWattsPerSquareMeter[cellIndex]);
            }
        }
        return targetBuffer;
    }
    targetBuffer.clear();
    return {};
}

} // namespace derivean::simulation::columnHydrosphere::detail
