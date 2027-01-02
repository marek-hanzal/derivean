#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"

#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-climate/fn/ClearClimateFields.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/OceanEkmanAndHeatTransport.hpp"
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/fn/StommelOceanOperatorCache.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalScratchRegistry.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::columnClimate {

void evaluatePlanetaryOceanCirculationInto(const planetColumns::PlanetColumns& columns,
                                           const TwoDimensionalSurfaceWindField& surfaceWindField,
                                           PlanetaryOceanCirculationField& field, core::WorkQueue* workQueue,
                                           double planetaryRotationRateRadiansPerSecond) {
    clearPlanetaryOceanCirculationField(field);
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    core::WorkQueue* activeWorkQueue =
        (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells) ? workQueue : nullptr;
    field.activeOceanMask.assign(cellCount, 0U);
    field.barotropicStreamfunctionCubicMetersPerSecond.assign(cellCount, 0.0);
    field.edgeVolumeFluxCubicMetersPerSecond.assign(grid.edges.size(), 0.0);
    field.oceanVelocityEastMetersPerSecond.assign(cellCount, 0.0);
    field.oceanVelocityNorthMetersPerSecond.assign(cellCount, 0.0);
    field.ekmanUpwellingVelocityMetersPerSecond.assign(cellCount, 0.0);
    field.oceanHeatConvergenceWattsPerSquareMeter.assign(cellCount, 0.0);

    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0) ||
        !(columns.atmosphere.meanMolarMassKilogramsPerMole > 0.0) ||
        surfaceWindField.windEastMetersPerSecond.size() != cellCount ||
        surfaceWindField.windNorthMetersPerSecond.size() != cellCount ||
        surfaceWindField.windSpeedTenMetersPerSecond.size() != cellCount ||
        !(surfaceWindField.surfaceAirDensityKilogramsPerCubicMeter > 0.0)) {
        return;
    }

    const double meanSurfaceTemperatureKelvin =
        surfaceWindField.meanSurfaceTemperatureKelvin > 0.0
            ? surfaceWindField.meanSurfaceTemperatureKelvin
            : std::max(planetColumns::computeSolidAngleWeightedMean(
                           grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, activeWorkQueue),
                       10.0);
    const double boilingThresholdKelvin =
        columnHydrosphere::detail::computeEffectiveLocalBoilingThresholdKelvin(columns, meanSurfaceTemperatureKelvin);

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint32_t> chunkActiveOceanCounts(cellChunkCount, 0U);
    std::uint32_t* activeCountPointer = chunkActiveOceanCounts.data();
    scratchMemory::ScopedPooledVector<double> waterDepthScratch(cellCount);
    scratchMemory::ScopedPooledVector<core::Vector3Double> surfaceWindStressScratch(cellCount);
    auto& waterDepthMeters = waterDepthScratch.get();
    auto& surfaceWindStressPascals = surfaceWindStressScratch.get();
    waterDepthMeters.assign(cellCount, 0.0);
    surfaceWindStressPascals.assign(cellCount, core::Vector3Double{});

    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, activeWorkQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint32_t localActiveCount = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 0.0);
                const double depth = (area > 0.0 && columns.waterMassKilograms[index] > 0.0)
                                         ? (columns.waterMassKilograms[index] / (area * waterDensity))
                                         : 0.0;
                waterDepthMeters[index] = depth;
                if (depth <= minimumActiveOceanDepthMeters ||
                    columnHydrosphere::detail::isColumnMoltenOrSupercritical(columns, index) ||
                    (boilingThresholdKelvin > 0.0 &&
                     columns.surfaceTemperatureKelvin[index] > boilingThresholdKelvin)) {
                    continue;
                }
                field.activeOceanMask[index] = 1U;
                ++localActiveCount;

                const double windSpeed = surfaceWindField.windSpeedTenMetersPerSecond[index];
                const double seaIceCover = index < columns.surfaceIceFraction.size()
                                               ? std::clamp(columns.surfaceIceFraction[index], 0.0, 1.0)
                                               : 0.0;
                const double openOceanFraction = 1.0 - seaIceCover;
                if (windSpeed > 0.0 && openOceanFraction > 0.0) {
                    const double localAirDensity =
                        columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(
                            columns.atmosphere.surfacePressurePascals, columns.atmosphere.meanMolarMassKilogramsPerMole,
                            std::max(columns.surfaceTemperatureKelvin[index], 10.0));
                    const double dragCoefficient =
                        columnHydrosphere::evaluateLargePondOpenOceanDragCoefficient(windSpeed);
                    const double stressFactor = localAirDensity * dragCoefficient * windSpeed * openOceanFraction;
                    surfaceWindStressPascals[index] = core::addVectors(
                        core::scaleVector(grid.cellEastTangents[index],
                                          stressFactor * surfaceWindField.windEastMetersPerSecond[index]),
                        core::scaleVector(grid.cellNorthTangents[index],
                                          stressFactor * surfaceWindField.windNorthMetersPerSecond[index]));
                }
            }
            activeCountPointer[chunkIndex] = localActiveCount;
        });

    std::uint32_t totalActiveOceanCells = 0U;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        totalActiveOceanCells += activeCountPointer[chunkIndex];
    }
    if (totalActiveOceanCells < minimumActiveOceanCellCount ||
        !(std::abs(planetaryRotationRateRadiansPerSecond) > 0.0)) {
        return;
    }

    const auto dualTopology = acquireVoronoiDualEdgeTopology(grid);
    thread_local scratchMemory::ManagedThreadLocalScratch<detail::CachedStommelOceanOperator>
        threadLocalStommelOperatorScratch{};
    auto& threadLocalStommelOperator = threadLocalStommelOperatorScratch.get();
    detail::assembleStommelOceanSystemAndMultigrid(grid, *dualTopology, field.activeOceanMask, surfaceWindStressPascals,
                                                   planetaryRotationRateRadiansPerSecond, cellChunkSize,
                                                   activeWorkQueue, threadLocalStommelOperator);

    bool hasWarmStartStreamfunction = false;
    if (columns.oceanStreamfunctionWarmStartCubicMetersPerSecond.size() == cellCount) {
        const float* warmStartData = columns.oceanStreamfunctionWarmStartCubicMetersPerSecond.data();
        const std::uint8_t* activeMaskData = field.activeOceanMask.data();
        double* streamfunctionData = field.barotropicStreamfunctionCubicMetersPerSecond.data();
        planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkWarmFlags(cellChunkCount, 0U);
        std::uint8_t* warmFlagPointer = chunkWarmFlags.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, activeWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                std::uint8_t localWarm = 0U;
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    if (activeMaskData[index] != 0U) {
                        const float candidate = warmStartData[index];
                        if (std::isfinite(candidate) && candidate != 0.0F) {
                            streamfunctionData[index] = static_cast<double>(candidate);
                            localWarm = 1U;
                        }
                    }
                }
                warmFlagPointer[chunkIndex] = localWarm;
            });
        for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
            if (warmFlagPointer[chunkIndex] != 0U) {
                hasWarmStartStreamfunction = true;
                break;
            }
        }
    }

    static_cast<void>(solveSparseVoronoiLinearSystem(
        threadLocalStommelOperator.stommelSystem, field.barotropicStreamfunctionCubicMetersPerSecond,
        hasWarmStartStreamfunction, activeWorkQueue, stommelOceanSolverRelativeTolerance,
        sparseVoronoiSolverDefaultMaximumIterations,
        threadLocalStommelOperator.hasMultigrid ? &threadLocalStommelOperator.stommelMultigrid : nullptr));

    detail::populateOceanEdgeFluxesAndVelocities(grid, *dualTopology, waterDepthMeters, field, activeWorkQueue);
    detail::evaluateOceanEkmanUpwellingAndHeatConvergence(
        grid, columns, surfaceWindStressPascals, planetaryRotationRateRadiansPerSecond, field, activeWorkQueue);
    field.hasActiveOceanCirculation = true;
}

void evaluatePlanetaryOceanCirculationInto(const planetColumns::PlanetColumns& columns,
                                           PlanetaryOceanCirculationField& fieldOut, double elapsedSeconds,
                                           core::WorkQueue* workQueue, double planetaryRotationRateRadiansPerSecond) {
    thread_local scratchMemory::ManagedThreadLocalScratch<TwoDimensionalSurfaceWindField>
        threadLocalSurfaceWindFieldScratch{};
    auto& threadLocalSurfaceWindField = threadLocalSurfaceWindFieldScratch.get();
    evaluateTwoDimensionalSurfaceWindInto(columns, threadLocalSurfaceWindField, elapsedSeconds, workQueue, false,
                                          planetaryRotationRateRadiansPerSecond);
    evaluatePlanetaryOceanCirculationInto(columns, threadLocalSurfaceWindField, fieldOut, workQueue,
                                          planetaryRotationRateRadiansPerSecond);
}

PlanetaryOceanCirculationField evaluatePlanetaryOceanCirculation(const planetColumns::PlanetColumns& columns,
                                                                 const TwoDimensionalSurfaceWindField& surfaceWindField,
                                                                 core::WorkQueue* workQueue,
                                                                 double planetaryRotationRateRadiansPerSecond) {
    PlanetaryOceanCirculationField field{};
    evaluatePlanetaryOceanCirculationInto(columns, surfaceWindField, field, workQueue,
                                          planetaryRotationRateRadiansPerSecond);
    return field;
}

PlanetaryOceanCirculationField evaluatePlanetaryOceanCirculation(const planetColumns::PlanetColumns& columns,
                                                                 double elapsedSeconds, core::WorkQueue* workQueue,
                                                                 double planetaryRotationRateRadiansPerSecond) {
    PlanetaryOceanCirculationField field{};
    evaluatePlanetaryOceanCirculationInto(columns, field, elapsedSeconds, workQueue,
                                          planetaryRotationRateRadiansPerSecond);
    return field;
}

} // namespace derivean::simulation::columnClimate
