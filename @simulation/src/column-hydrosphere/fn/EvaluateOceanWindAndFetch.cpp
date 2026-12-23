#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"

#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/EvaluatePlanetaryOceanSurfaceWind.hpp"
#include "column-hydrosphere/fn/PropagateMarginalIceZoneSwell.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

constexpr std::size_t maximumUpwindFetchWalkSteps = 48U;

[[nodiscard]] double traceUpwindOceanFetchMeters(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                 std::span<const std::uint8_t> openWaterMask, std::uint32_t startCell,
                                                 core::Vector3Double upwindDirectionUnit,
                                                 double characteristicCellSpacingMeters) noexcept {
    if (startCell >= grid.totalCellCount || openWaterMask[startCell] == 0U) {
        return 0.0;
    }
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    // Parallel-transport the upwind tangent along the great circle so long fetches stay accurate on small worlds.
    const core::Vector3Double greatCircleNormal =
        core::normalizeVector(core::computeCrossProduct(grid.cellDirections[startCell], upwindDirectionUnit));
    const bool hasValidGreatCircle = core::computeVectorLength(greatCircleNormal) > 1.0e-9;
    std::array<std::uint32_t, maximumUpwindFetchWalkSteps> visitedCells{};
    std::size_t visitedCount = 0U;
    std::uint32_t currentCell = startCell;
    double accumulatedFetchMeters = 0.0;

    for (std::size_t stepIndex = 0U; stepIndex < maximumUpwindFetchWalkSteps; ++stepIndex) {
        visitedCells[visitedCount++] = currentCell;
        const core::Vector3Double& currentDirection = grid.cellDirections[currentCell];
        const core::Vector3Double localUpwindUnit =
            hasValidGreatCircle ? core::normalizeVector(core::computeCrossProduct(greatCircleNormal, currentDirection))
                                : upwindDirectionUnit;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[currentCell];
        std::uint32_t bestNeighbor = grid.totalCellCount;
        double bestAlignment = 0.25;
        double bestStepMeters = 0.0;

        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = grid.cellNeighborIndices[currentCell][slot];
            if (neighborIndex >= grid.totalCellCount) {
                continue;
            }
            const core::Vector3Double chord =
                core::subtractVectors(grid.cellDirections[neighborIndex], currentDirection);
            const double chordLength = core::computeVectorLength(chord);
            if (!(chordLength > 1.0e-12)) {
                continue;
            }
            const double alignment = core::computeDotProduct(chord, localUpwindUnit) / chordLength;
            if (alignment > bestAlignment) {
                bestAlignment = alignment;
                bestNeighbor = neighborIndex;
                bestStepMeters = 2.0 * planetRadiusMeters * std::asin(std::clamp(0.5 * chordLength, 0.0, 1.0));
            }
        }
        if (bestNeighbor >= grid.totalCellCount) {
            accumulatedFetchMeters += 0.35 * characteristicCellSpacingMeters;
            break;
        }
        if (openWaterMask[bestNeighbor] == 0U) {
            accumulatedFetchMeters += 0.35 * bestStepMeters;
            break;
        }
        bool alreadyVisited = false;
        for (std::size_t checkIndex = 0U; checkIndex < visitedCount; ++checkIndex) {
            if (visitedCells[checkIndex] == bestNeighbor) {
                alreadyVisited = true;
                break;
            }
        }
        if (alreadyVisited) {
            break;
        }
        accumulatedFetchMeters = std::min(accumulatedFetchMeters + bestStepMeters, maximumPlanetaryWaveFetchMeters);
        if (accumulatedFetchMeters >= maximumPlanetaryWaveFetchMeters) {
            break;
        }
        currentCell = bestNeighbor;
    }
    return std::clamp(accumulatedFetchMeters, 0.0, maximumPlanetaryWaveFetchMeters);
}

} // namespace

PlanetaryOceanWindWaveField evaluatePlanetaryOceanWindAndFetch(const planetColumns::PlanetColumns& columns,
                                                               double elapsedSeconds, core::WorkQueue* workQueue) {
    PlanetaryOceanWindWaveField field{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return field;
    }
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    field.surfaceGravityMetersPerSecondSquared = gravity;
    const std::uint32_t cellCount = columns.columnCount();
    field.columnSamples.resize(cellCount);
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0) ||
        !(columns.atmosphere.meanMolarMassKilogramsPerMole > 0.0)) {
        return field;
    }

    const auto& grid = *columns.grid;
    world::CompensatedSum temperatureAreaSum{};
    world::CompensatedSum totalAreaSum{};
    std::vector<std::uint8_t> openWaterMask(cellCount, 0U);
    bool anyOpenWater = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
        world::accumulate(temperatureAreaSum, area * columns.surfaceTemperatureKelvin[cellIndex]);
        world::accumulate(totalAreaSum, area);
        const double waterDepthMeters = (area > 0.0 && columns.waterMassKilograms[cellIndex] > 0.0)
                                            ? (columns.waterMassKilograms[cellIndex] /
                                               (area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                                            : 0.0;
        const double iceFraction = cellIndex < columns.surfaceIceFraction.size()
                                       ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
                                       : 0.0;
        if (waterDepthMeters > minimumOceanWaveWaterDepthMeters && iceFraction < packIceWindFetchBlockingFraction) {
            openWaterMask[cellIndex] = 1U;
            anyOpenWater = true;
        }
    }
    if (!anyOpenWater) {
        return field;
    }

    const double meanTemperatureKelvin =
        std::max(world::combined(temperatureAreaSum) / std::max(world::combined(totalAreaSum), 1.0), 10.0);
    const auto aeolianRegime =
        columnAeolian::evaluatePlanetaryAeolianRegime(columns, elapsedSeconds, meanTemperatureKelvin);
    const double referenceOceanWindSpeed = solveLargePondOpenOceanWindSpeedMetersPerSecond(
        aeolianRegime.characteristicWindFrictionVelocityMetersPerSecond);
    if (!(aeolianRegime.surfaceAirDensityKilogramsPerCubicMeter > 0.0) || !(referenceOceanWindSpeed > 1.0e-4)) {
        return field;
    }

    field.airDensityKilogramsPerCubicMeter = aeolianRegime.surfaceAirDensityKilogramsPerCubicMeter;
    field.airToWaterDensityRatio =
        aeolianRegime.surfaceAirDensityKilogramsPerCubicMeter / earthReferenceSeawaterDensityKilogramsPerCubicMeter;
    const double characteristicSpacingMeters =
        std::max(grid.planetRadiusMeters, 1.0) * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkWavePresence(chunkCount);

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localHasWaves = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (openWaterMask[index] == 0U) {
                    continue;
                }
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(index);
                const core::Vector3Double windVector = detail::computeSurfaceWindVectorMetersPerSecond(
                    grid, columns, columnIndex, referenceOceanWindSpeed);
                const double windSpeed = core::computeVectorLength(windVector);
                if (!(windSpeed > 1.0e-4)) {
                    continue;
                }
                const core::Vector3Double downwindUnit = core::scaleVector(windVector, 1.0 / windSpeed);
                const double fetchMeters =
                    traceUpwindOceanFetchMeters(grid, openWaterMask, columnIndex, core::scaleVector(downwindUnit, -1.0),
                                                characteristicSpacingMeters);
                const double localAirDensity = columnAeolian::computeAtmosphericSurfaceDensityKilogramsPerCubicMeter(
                    columns.atmosphere.surfacePressurePascals, columns.atmosphere.meanMolarMassKilogramsPerMole,
                    std::max(columns.surfaceTemperatureKelvin[columnIndex], 10.0));
                const double equivalentWindSpeed = computeLorenzHayesEquivalentWindSpeedMetersPerSecond(
                    windSpeed, localAirDensity, earthReferenceSeawaterDensityKilogramsPerCubicMeter);

                double significantHeightMeters = 0.0;
                double peakPeriodSeconds = 0.0;
                double peakWavelengthMeters = 0.0;
                evaluateJonswapSeaState(equivalentWindSpeed, fetchMeters, gravity, significantHeightMeters,
                                        peakPeriodSeconds, peakWavelengthMeters);
                const double iceFraction = columnIndex < columns.surfaceIceFraction.size()
                                               ? std::clamp(columns.surfaceIceFraction[columnIndex], 0.0, 1.0)
                                               : 0.0;
                significantHeightMeters *=
                    1.0 - math::evaluateSmoothStep(packIceWindWaveDampingStartFraction,
                                                   packIceWindFetchBlockingFraction, iceFraction);

                field.columnSamples[columnIndex] = ColumnOceanWindWaveSample{
                    .windSpeedTenMetersPerSecond = static_cast<float>(windSpeed),
                    .equivalentEarthWindSpeedMetersPerSecond = static_cast<float>(equivalentWindSpeed),
                    .fetchMeters = static_cast<float>(fetchMeters),
                    .significantWaveHeightMeters = static_cast<float>(significantHeightMeters),
                    .peakWavePeriodSeconds = static_cast<float>(peakPeriodSeconds),
                    .peakWavelengthMeters = static_cast<float>(peakWavelengthMeters),
                    .dominantWaveDirectionX = static_cast<float>(downwindUnit.coordinateX),
                    .dominantWaveDirectionY = static_cast<float>(downwindUnit.coordinateY),
                    .dominantWaveDirectionZ = static_cast<float>(downwindUnit.coordinateZ),
                };
                if (significantHeightMeters > 1.0e-3) {
                    localHasWaves = 1U;
                }
            }
            chunkWavePresence.data()[chunkIndex] = localHasWaves;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkWavePresence.data()[chunkIndex] != 0U) {
            field.hasAnyWindWaves = true;
            break;
        }
    }
    if (field.hasAnyWindWaves) {
        propagateMarginalIceZoneSwell(grid, columns, openWaterMask, field);
    }
    return field;
}

} // namespace derivean::simulation::columnHydrosphere
