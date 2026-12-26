#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"

#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-climate/fn/BuildSparseVoronoiMultigrid.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/OceanEkmanAndHeatTransport.hpp"
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-hydrosphere/fn/EvaluateHydrologicBoilingMask.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::columnClimate {

PlanetaryOceanCirculationField evaluatePlanetaryOceanCirculation(const planetColumns::PlanetColumns& columns,
                                                                 const TwoDimensionalSurfaceWindField& surfaceWindField,
                                                                 core::WorkQueue* workQueue,
                                                                 double planetaryRotationRateRadiansPerSecond) {
    PlanetaryOceanCirculationField field{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return field;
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
        return field;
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
    thread_local std::vector<double> threadLocalWaterDepthMeters;
    thread_local std::vector<core::Vector3Double> threadLocalSurfaceWindStressPascals;
    auto& waterDepthMeters = threadLocalWaterDepthMeters;
    auto& surfaceWindStressPascals = threadLocalSurfaceWindStressPascals;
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
    if (totalActiveOceanCells < minimumActiveOceanCellCount) {
        return field;
    }

    const double absoluteRotationRate = std::abs(planetaryRotationRateRadiansPerSecond);
    if (!(absoluteRotationRate > 0.0)) {
        return field;
    }

    const auto dualTopology = acquireVoronoiDualEdgeTopology(grid);
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double meanGridSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double boundaryLayerWidthMeters =
        std::max(stommelMinimumBoundaryLayerWidthMeters, stommelGridSpacingBoundaryLayerFactor * meanGridSpacingMeters);
    const double stommelFrictionPerSecond =
        (2.0 * absoluteRotationRate / planetRadiusMeters) * boundaryLayerWidthMeters;
    const double aquaplanetRegularization =
        (stommelAquaplanetRegularizationRatio * stommelFrictionPerSecond) / (planetRadiusMeters * planetRadiusMeters);

    thread_local SparseVoronoiLinearSystem threadLocalStommelSystem{};
    auto& stommelSystem = threadLocalStommelSystem;
    stommelSystem.rows.resize(cellCount);
    stommelSystem.rightHandSide.assign(cellCount, 0.0);

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, activeWorkQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                auto& row = stommelSystem.rows[index];
                if (field.activeOceanMask[index] == 0U) {
                    row.diagonalWeight = 1.0;
                    row.neighborCount = 0U;
                    stommelSystem.rightHandSide[index] = 0.0;
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                double diagonalSum = aquaplanetRegularization * cellArea;
                double windStressCurlIntegral = 0.0;
                std::uint8_t activeSlotCount = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                    const std::int8_t incidentSign = grid.cellIncidentEdgeSigns[index][slot];
                    const auto& edge = grid.edges[edgeIndex];
                    const auto& dualEdge = dualTopology->edges[edgeIndex];
                    const std::uint32_t neighborIndex =
                        (edge.firstCellIndex == index) ? edge.secondCellIndex : edge.firstCellIndex;
                    const bool neighborActive = field.activeOceanMask[neighborIndex] != 0U;

                    const double diffusionConductance =
                        stommelFrictionPerSecond * dualEdge.edgeLengthOverCenterDistance;
                    const double rossbyFlux = static_cast<double>(incidentSign) * 2.0 *
                                              planetaryRotationRateRadiansPerSecond *
                                              dualEdge.deltaSineLatitudeStartMinusEnd;
                    const double absoluteRossby = std::abs(rossbyFlux);
                    const double upwindBlend =
                        (absoluteRossby > 1.0e-30 && diffusionConductance < 0.65 * absoluteRossby)
                            ? std::clamp(1.0 - (1.5 * diffusionConductance) / absoluteRossby, 0.0, 1.0)
                            : 0.0;

                    diagonalSum += diffusionConductance + 0.5 * rossbyFlux + 0.5 * upwindBlend * absoluteRossby;
                    if (neighborActive) {
                        row.neighborCellIndices[activeSlotCount] = neighborIndex;
                        row.offDiagonalWeights[activeSlotCount] =
                            -diffusionConductance + 0.5 * rossbyFlux - 0.5 * upwindBlend * absoluteRossby;
                        ++activeSlotCount;
                    }

                    const core::Vector3Double faceStress =
                        neighborActive ? core::scaleVector(core::addVectors(surfaceWindStressPascals[index],
                                                                            surfaceWindStressPascals[neighborIndex]),
                                                           0.5)
                                       : surfaceWindStressPascals[index];
                    const double edgeLengthMeters = edge.edgeArcRadians * planetRadiusMeters;
                    windStressCurlIntegral +=
                        static_cast<double>(incidentSign) *
                        core::computeDotProduct(faceStress, dualEdge.counterClockwiseUnitTangent) * edgeLengthMeters;
                }
                row.neighborCount = activeSlotCount;
                row.diagonalWeight = diagonalSum;
                stommelSystem.rightHandSide[index] =
                    -windStressCurlIntegral / referenceSeawaterDensityKilogramsPerCubicMeter;
            }
        });

    bool hasWarmStartStreamfunction = false;
    if (columns.oceanStreamfunctionWarmStartSquareMetersPerSecond.size() == cellCount) {
        const float* warmStartData = columns.oceanStreamfunctionWarmStartSquareMetersPerSecond.data();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (field.activeOceanMask[cellIndex] != 0U) {
                const float candidate = warmStartData[cellIndex];
                if (std::isfinite(candidate) && candidate != 0.0F) {
                    field.barotropicStreamfunctionCubicMetersPerSecond[cellIndex] = static_cast<double>(candidate);
                    hasWarmStartStreamfunction = true;
                }
            }
        }
    }

    thread_local SparseVoronoiMultigridHierarchy threadLocalStommelMultigrid{};
    const bool hasMultigrid =
        buildSparseVoronoiMultigridHierarchy(stommelSystem, grid.subdivisionLevel, threadLocalStommelMultigrid, 1.0);
    static_cast<void>(solveSparseVoronoiLinearSystem(
        stommelSystem, field.barotropicStreamfunctionCubicMetersPerSecond, hasWarmStartStreamfunction, activeWorkQueue,
        stommelOceanSolverRelativeTolerance, sparseVoronoiSolverDefaultMaximumIterations,
        hasMultigrid ? &threadLocalStommelMultigrid : nullptr));

    detail::populateOceanEdgeFluxesAndVelocities(grid, *dualTopology, waterDepthMeters, field, activeWorkQueue);
    detail::evaluateOceanEkmanUpwellingAndHeatConvergence(
        grid, columns, surfaceWindStressPascals, planetaryRotationRateRadiansPerSecond, field, activeWorkQueue);
    field.hasActiveOceanCirculation = true;
    return field;
}

PlanetaryOceanCirculationField evaluatePlanetaryOceanCirculation(const planetColumns::PlanetColumns& columns,
                                                                 double elapsedSeconds, core::WorkQueue* workQueue,
                                                                 double planetaryRotationRateRadiansPerSecond) {
    const auto surfaceWindField = evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds, workQueue, false,
                                                                    planetaryRotationRateRadiansPerSecond);
    return evaluatePlanetaryOceanCirculation(columns, surfaceWindField, workQueue,
                                             planetaryRotationRateRadiansPerSecond);
}

} // namespace derivean::simulation::columnClimate
