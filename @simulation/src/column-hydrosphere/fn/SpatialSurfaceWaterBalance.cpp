#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>

namespace derivean::simulation::columnHydrosphere {
namespace {

[[nodiscard]] double sumPositiveColumnRange(std::span<const double> values, std::size_t beginIndex,
                                            std::size_t endIndex) noexcept {
    world::CompensatedSum localSum{};
    for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
        const double columnMass = values[columnIndex];
        if (columnMass > 0.0) {
            world::accumulate(localSum, columnMass);
        }
    }
    return world::combined(localSum);
}

[[nodiscard]] double sumPositiveColumnMassSingleThread(std::span<const double> values) noexcept {
    const std::size_t cellCount = values.size();
    if (cellCount == 0U) {
        return 0.0;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    world::CompensatedSum totalMass{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const std::size_t beginIndex = chunkIndex * chunkSize;
        world::accumulate(totalMass,
                          sumPositiveColumnRange(values, beginIndex, std::min(cellCount, beginIndex + chunkSize)));
    }
    return world::combined(totalMass);
}

[[nodiscard]] double sumPositiveColumnMassParallel(std::span<const double> values, core::WorkQueue* workQueue) {
    if (workQueue == nullptr) {
        return sumPositiveColumnMassSingleThread(values);
    }
    const std::size_t cellCount = values.size();
    if (cellCount == 0U) {
        return 0.0;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkSumsBuffer(chunkCount, 0.0);
    double* chunkSums = chunkSumsBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            chunkSums[chunkIndex] = sumPositiveColumnRange(values, beginIndex, endIndex);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkSums, chunkCount));
}

} // namespace

double sumSpatialSurfaceWaterMassKilograms(const planetColumns::PlanetColumns& columns) noexcept {
    return sumPositiveColumnMassSingleThread(columns.waterMassKilograms);
}

double sumSpatialSurfaceWaterMassKilograms(const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    return sumPositiveColumnMassParallel(columns.waterMassKilograms, workQueue);
}

double sumSpatialSurfaceIceMassKilograms(const planetColumns::PlanetColumns& columns) noexcept {
    return sumPositiveColumnMassSingleThread(columns.surfaceIceMassKilograms);
}

double sumSpatialSurfaceIceMassKilograms(const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    return sumPositiveColumnMassParallel(columns.surfaceIceMassKilograms, workQueue);
}

double sumSpatialContinentalIceMassKilograms(const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue) {
    const std::size_t cellCount = columns.columnCount();
    if (cellCount == 0U || columns.waterMassKilograms.size() != cellCount ||
        columns.surfaceIceMassKilograms.size() != cellCount) {
        return 0.0;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkSumsBuffer(chunkCount, 0.0);
    double* chunkSums = chunkSumsBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if (!(columns.waterMassKilograms[columnIndex] > 0.0) &&
                    columns.surfaceIceMassKilograms[columnIndex] > 0.0) {
                    world::accumulate(localSum, columns.surfaceIceMassKilograms[columnIndex]);
                }
            }
            chunkSums[chunkIndex] = world::combined(localSum);
        });
    return planetColumns::sumDeterministicChunkTotals(chunkSumsBuffer.span());
}

double sumTotalSpatialSurfaceWaterEquivalentMassKilograms(const planetColumns::PlanetColumns& columns,
                                                          core::WorkQueue* workQueue) {
    const std::size_t cellCount = columns.columnCount();
    if (cellCount == 0U || columns.waterMassKilograms.size() != cellCount) {
        return 0.0;
    }
    const bool hasIce = columns.surfaceIceMassKilograms.size() == cellCount;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkSumsBuffer(chunkCount, 0.0);
    double* chunkSums = chunkSumsBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double waterMass = columns.waterMassKilograms[columnIndex];
                if (waterMass > 0.0) {
                    world::accumulate(localSum, waterMass);
                } else if (hasIce && columns.surfaceIceMassKilograms[columnIndex] > 0.0) {
                    world::accumulate(localSum, columns.surfaceIceMassKilograms[columnIndex]);
                }
            }
            chunkSums[chunkIndex] = world::combined(localSum);
        });
    return planetColumns::sumDeterministicChunkTotals(chunkSumsBuffer.span());
}

void buildBasinRoutingBedrockElevations(const planetColumns::PlanetColumns& columns,
                                        std::vector<double>& routingBedrockElevationsOut,
                                        bool applyCoupledWaterLoadIsostasy, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        routingBedrockElevationsOut.clear();
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor = waterDensity / planetColumns::referenceMantleDensityKilogramsPerCubicMeter;

    routingBedrockElevationsOut.assign(cellCount, 0.0);
    double* routingBedrockElevationData = routingBedrockElevationsOut.data();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double waterMass = columns.waterMassKilograms[columnIndex];
                if (waterMass > 0.0) {
                    const double currentWaterDepth = waterMass / (area * waterDensity);
                    routingBedrockElevationData[columnIndex] =
                        columns.elevationMeters[columnIndex] +
                        (applyCoupledWaterLoadIsostasy ? (waterLoadFactor * currentWaterDepth) : 0.0);
                } else {
                    // Archimedes flotation surface for grounded continental ice sheets: liquid water cannot invade a
                    // GIA-depressed subglacial basin until sea level exceeds z_bed + m_ice / (A * rho_w).
                    const double groundedIceDraftMeters =
                        std::max(0.0, columns.surfaceIceMassKilograms[columnIndex]) / (area * waterDensity);
                    routingBedrockElevationData[columnIndex] =
                        columns.elevationMeters[columnIndex] + groundedIceDraftMeters;
                }
            }
        });
}

void reconstructUnloadedBedrockElevations(const planetColumns::PlanetColumns& columns,
                                          std::vector<double>& unloadedBedrockElevationsOut,
                                          core::WorkQueue* workQueue) {
    buildBasinRoutingBedrockElevations(columns, unloadedBedrockElevationsOut, true, workQueue);
}

double computeWaterBoilingPointKelvin(double surfacePressurePascals) noexcept {
    if (!std::isfinite(surfacePressurePascals) || !(surfacePressurePascals > 0.0)) {
        return 0.0;
    }
    if (surfacePressurePascals >= columnAtmosphere::waterCriticalPointPressurePascals) {
        return columnAtmosphere::waterCriticalPointTemperatureKelvin;
    }
    constexpr double minimumPhaseTemperatureKelvin = 110.0;
    const double minimumSaturationPressure =
        columnAtmosphere::computeWaterSaturationVaporPressurePascals(minimumPhaseTemperatureKelvin);
    if (surfacePressurePascals <= minimumSaturationPressure) {
        return minimumPhaseTemperatureKelvin;
    }
    double lowerTemperatureKelvin = minimumPhaseTemperatureKelvin;
    double upperTemperatureKelvin = columnAtmosphere::waterCriticalPointTemperatureKelvin;
    for (int iteration = 0; iteration < 52; ++iteration) {
        const double midpointTemperatureKelvin = 0.5 * (lowerTemperatureKelvin + upperTemperatureKelvin);
        if (columnAtmosphere::computeWaterSaturationVaporPressurePascals(midpointTemperatureKelvin) >=
            surfacePressurePascals) {
            upperTemperatureKelvin = midpointTemperatureKelvin;
        } else {
            lowerTemperatureKelvin = midpointTemperatureKelvin;
        }
        if ((upperTemperatureKelvin - lowerTemperatureKelvin) <= 1.0e-9) {
            break;
        }
    }
    return 0.5 * (lowerTemperatureKelvin + upperTemperatureKelvin);
}

} // namespace derivean::simulation::columnHydrosphere
