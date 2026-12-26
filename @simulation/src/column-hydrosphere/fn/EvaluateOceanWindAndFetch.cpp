#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"

#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateJonswapSeaStateLaws.hpp"
#include "column-hydrosphere/fn/PropagateMarginalIceZoneSwell.hpp"
#include "column-hydrosphere/fn/TraceUpwindOceanFetch.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

[[nodiscard]] PlanetaryOceanWindWaveField evaluateOceanWindAndFetchInternal(
    const planetColumns::PlanetColumns& columns,
    const columnClimate::TwoDimensionalSurfaceWindField* precomputedSurfaceWindField, double elapsedSeconds,
    bool coastalBoundaryOnly, core::WorkQueue* workQueue) {
    PlanetaryOceanWindWaveField field{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return field;
    }
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    field.surfaceGravityMetersPerSecondSquared = gravity;
    const std::uint32_t cellCount = columns.columnCount();
    if (!coastalBoundaryOnly) {
        field.columnSamples.resize(cellCount);
    }
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0) ||
        !(columns.atmosphere.meanMolarMassKilogramsPerMole > 0.0)) {
        return field;
    }

    const auto& grid = *columns.grid;
    std::vector<std::uint8_t> openWaterMask(cellCount, 0U);
    bool anyOpenWater = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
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

    const std::uint8_t* evaluationMaskPointer = openWaterMask.data();
    std::vector<std::uint8_t> coastalOpenWaterMask;
    if (coastalBoundaryOnly) {
        coastalOpenWaterMask.assign(cellCount, 0U);
        bool anyCoastalOpenWater = false;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (openWaterMask[cellIndex] == 0U) {
                continue;
            }
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
                if (neighborIndex < cellCount && !(columns.waterMassKilograms[neighborIndex] > 0.0)) {
                    coastalOpenWaterMask[cellIndex] = 1U;
                    anyCoastalOpenWater = true;
                    break;
                }
            }
        }
        if (!anyCoastalOpenWater) {
            return field;
        }
        evaluationMaskPointer = coastalOpenWaterMask.data();
        field.columnSamples.resize(cellCount);
    }

    columnClimate::TwoDimensionalSurfaceWindField computedSurfaceWindField{};
    const columnClimate::TwoDimensionalSurfaceWindField* activeWindFieldPointer = precomputedSurfaceWindField;
    if (activeWindFieldPointer == nullptr) {
        computedSurfaceWindField =
            columnClimate::evaluateTwoDimensionalSurfaceWind(columns, elapsedSeconds, workQueue, false);
        activeWindFieldPointer = &computedSurfaceWindField;
    }
    const auto& surfaceWindField = *activeWindFieldPointer;
    if (surfaceWindField.windEastMetersPerSecond.size() != cellCount ||
        surfaceWindField.windNorthMetersPerSecond.size() != cellCount ||
        surfaceWindField.windSpeedTenMetersPerSecond.size() != cellCount ||
        !(surfaceWindField.surfaceAirDensityKilogramsPerCubicMeter > 0.0) ||
        !(surfaceWindField.referenceOceanWindSpeedMetersPerSecond > 1.0e-4)) {
        return field;
    }

    field.airDensityKilogramsPerCubicMeter = surfaceWindField.surfaceAirDensityKilogramsPerCubicMeter;
    field.airToWaterDensityRatio =
        surfaceWindField.surfaceAirDensityKilogramsPerCubicMeter / earthReferenceSeawaterDensityKilogramsPerCubicMeter;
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
                if (evaluationMaskPointer[index] == 0U) {
                    continue;
                }
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(index);
                const double windSpeed = surfaceWindField.windSpeedTenMetersPerSecond[columnIndex];
                if (!(windSpeed > 1.0e-4)) {
                    continue;
                }
                const core::Vector3Double windVector =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[columnIndex],
                                                       surfaceWindField.windEastMetersPerSecond[columnIndex]),
                                     core::scaleVector(grid.cellNorthTangents[columnIndex],
                                                       surfaceWindField.windNorthMetersPerSecond[columnIndex]));
                const core::Vector3Double downwindUnit = core::scaleVector(windVector, 1.0 / windSpeed);
                const double fetchMeters = detail::traceUpwindOceanFetchMeters(grid, openWaterMask, columnIndex,
                                                                               core::scaleVector(downwindUnit, -1.0),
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
    if (!coastalBoundaryOnly && field.hasAnyWindWaves) {
        propagateMarginalIceZoneSwell(grid, columns, openWaterMask, field);
    }
    return field;
}

} // namespace

PlanetaryOceanWindWaveField evaluatePlanetaryOceanWindAndFetch(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue) {
    return evaluateOceanWindAndFetchInternal(columns, &surfaceWindField, 0.0, false, workQueue);
}

PlanetaryOceanWindWaveField evaluatePlanetaryOceanWindAndFetch(const planetColumns::PlanetColumns& columns,
                                                               double elapsedSeconds, core::WorkQueue* workQueue) {
    return evaluateOceanWindAndFetchInternal(columns, nullptr, elapsedSeconds, false, workQueue);
}

PlanetaryOceanWindWaveField evaluateCoastalOceanWindAndFetch(
    const planetColumns::PlanetColumns& columns, const columnClimate::TwoDimensionalSurfaceWindField& surfaceWindField,
    core::WorkQueue* workQueue) {
    return evaluateOceanWindAndFetchInternal(columns, &surfaceWindField, 0.0, true, workQueue);
}

PlanetaryOceanWindWaveField evaluateCoastalOceanWindAndFetch(const planetColumns::PlanetColumns& columns,
                                                             double elapsedSeconds, core::WorkQueue* workQueue) {
    return evaluateOceanWindAndFetchInternal(columns, nullptr, elapsedSeconds, true, workQueue);
}

} // namespace derivean::simulation::columnHydrosphere
