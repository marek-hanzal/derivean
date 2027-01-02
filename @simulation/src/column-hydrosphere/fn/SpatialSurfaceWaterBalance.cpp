#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationChebyshevTables.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"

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

double computeWaterBoilingPointKelvin(double surfacePressurePascals) noexcept {
    if (!std::isfinite(surfacePressurePascals) || !(surfacePressurePascals > 0.0)) {
        return 0.0;
    }
    if (surfacePressurePascals >= columnAtmosphere::waterCriticalPointPressurePascals) {
        return columnAtmosphere::waterCriticalPointTemperatureKelvin;
    }
    constexpr double minimumPhaseTemperatureKelvin = columnAtmosphere::detail::waterBoilingMinimumTemperatureKelvin;
    if (surfacePressurePascals <= columnAtmosphere::detail::waterMinimumSaturationPressurePascals) {
        return minimumPhaseTemperatureKelvin;
    }
    if (surfacePressurePascals >= columnAtmosphere::detail::waterTriplePointIceSaturationPressurePascals &&
        surfacePressurePascals <= columnAtmosphere::detail::waterTriplePointLiquidSaturationPressurePascals) {
        return columnAtmosphere::waterTriplePointTemperatureKelvin;
    }

    const bool useLiquidBranch =
        surfacePressurePascals > columnAtmosphere::detail::waterTriplePointLiquidSaturationPressurePascals;
    const double targetLogPressure = thermodynamics::evaluateChebyshevNaturalLogarithm(surfacePressurePascals);
    double lowerTemperatureKelvin =
        useLiquidBranch ? columnAtmosphere::waterTriplePointTemperatureKelvin : minimumPhaseTemperatureKelvin;
    double upperTemperatureKelvin = useLiquidBranch ? columnAtmosphere::waterCriticalPointTemperatureKelvin
                                                    : columnAtmosphere::waterTriplePointTemperatureKelvin;

    // 2-panel consteval Chebyshev seed (256 B: ice < 8e-8 K, liquid < 2.4e-5 K) + safeguarded Newton (< 1e-11 K).
    const double rawSeedKelvin =
        useLiquidBranch
            ? thermodynamics::evaluateChebyshevPolynomial(
                  columnAtmosphere::detail::waterLiquidBoilingChebyshev,
                  std::sqrt(std::max(0.0, columnAtmosphere::detail::waterCriticalLogPressure - targetLogPressure)))
            : thermodynamics::evaluateChebyshevPolynomial(columnAtmosphere::detail::waterIceBoilingChebyshev,
                                                          targetLogPressure);
    const double bracketMargin = 1.0e-9 * (upperTemperatureKelvin - lowerTemperatureKelvin);
    double candidateTemperatureKelvin =
        std::clamp(rawSeedKelvin, lowerTemperatureKelvin + bracketMargin, upperTemperatureKelvin - bracketMargin);

    for (int iteration = 0; iteration < 32; ++iteration) {
        const auto sample = columnAtmosphere::evaluateWaterLogSaturationPressureAndDerivative(
            candidateTemperatureKelvin, useLiquidBranch);
        const double residual = sample.logPressure - targetLogPressure;
        if (residual >= 0.0) {
            upperTemperatureKelvin = candidateTemperatureKelvin;
        } else {
            lowerTemperatureKelvin = candidateTemperatureKelvin;
        }
        if (sample.derivativePerKelvin > 1.0e-12) {
            const double stepKelvin = residual / sample.derivativePerKelvin;
            const double nextTemperatureKelvin = candidateTemperatureKelvin - stepKelvin;
            const double clampedNextKelvin =
                std::clamp(nextTemperatureKelvin, lowerTemperatureKelvin, upperTemperatureKelvin);
            // Away from the 1 K critical-point neighborhood where d^2(ln P)/dT^2 grows as (T_c - T)^(-1/2), a step <=
            // 1e-5 K on iteration 0 mathematically guarantees quadratic post-step error < 1e-11 K.
            const bool awayFromCriticalPoint =
                (columnAtmosphere::waterCriticalPointTemperatureKelvin - candidateTemperatureKelvin) > 1.0;
            if (std::abs(stepKelvin) <= 1.0e-10 ||
                (iteration == 0 && awayFromCriticalPoint && std::abs(stepKelvin) <= 1.0e-5 &&
                 nextTemperatureKelvin > lowerTemperatureKelvin && nextTemperatureKelvin < upperTemperatureKelvin)) {
                return clampedNextKelvin;
            }
            if (nextTemperatureKelvin > lowerTemperatureKelvin && nextTemperatureKelvin < upperTemperatureKelvin) {
                candidateTemperatureKelvin = nextTemperatureKelvin;
                continue;
            }
        }
        if ((upperTemperatureKelvin - lowerTemperatureKelvin) <= 1.0e-10) {
            return 0.5 * (lowerTemperatureKelvin + upperTemperatureKelvin);
        }
        candidateTemperatureKelvin = 0.5 * (lowerTemperatureKelvin + upperTemperatureKelvin);
    }
    return 0.5 * (lowerTemperatureKelvin + upperTemperatureKelvin);
}

} // namespace derivean::simulation::columnHydrosphere
