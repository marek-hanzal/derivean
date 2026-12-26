#include "column-hydrosphere/fn/EvaluateColumnSeaIce.hpp"

#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateColumnSeaIceInternal.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnHydrosphere {
namespace {

struct SeaIceCommitTotals {
    std::uint32_t iceCoveredColumnCount = 0U;
    double iceMassKilograms = 0.0;
    double iceCoveredAreaSquareMeters = 0.0;
    double totalAreaSquareMeters = 0.0;
    double maximumIceThicknessMeters = 0.0;
};

} // namespace

ColumnSeaIceEvaluationResult evaluateColumnSeaIce(planetColumns::PlanetColumns& columns,
                                                  double previousTotalSurfaceIceMassKilograms,
                                                  core::WorkQueue* workQueue,
                                                  std::span<const double> oceanBasalHeatFluxWattsPerSquareMeter,
                                                  double durationSeconds) {
    ColumnSeaIceEvaluationResult result{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return result;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

    // 1. Solve and transfer conservative Feistel & Wagner (2006) fusion latent heat BEFORE committing per-column sea
    //    ice so committed ice fields always agree strictly with the post-transfer surfaceTemperatureKelvin.
    if (columns.parameters.enableAtmosphere) {
        const double desiredEnergyIntoCrust = detail::solveCoupledSeaIceFusionEnergyIntoCrust(
            columns, previousTotalSurfaceIceMassKilograms, chunkSize, chunkCount, workQueue,
            oceanBasalHeatFluxWattsPerSquareMeter, durationSeconds);
        if (std::abs(desiredEnergyIntoCrust) > 1.0) {
            const double actualEnergyIntoCrust =
                columnAtmosphere::transferGlobalCrustThermalEnergy(columns, desiredEnergyIntoCrust, workQueue);
            columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules -= actualEnergyIntoCrust;
            result.fusionLatentEnergyIntoCrustJoules = actualEnergyIntoCrust;
        }
    }

    // 2. Commit authoritative Maykut & Untersteiner (1971) sea-ice mass and fractional cover from post-transfer state.
    const double meanSurfaceTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, workQueue);
    const double temperateOceanCirculation = math::evaluateSmoothStep(245.0, 275.0, meanSurfaceTemperature);

    const bool hasPerColumnOceanBasalHeatFlux = oceanBasalHeatFluxWattsPerSquareMeter.size() == cellCount;

    planetColumns::DeterministicChunkBuffer<SeaIceCommitTotals> chunkTotalsBuffer(chunkCount);
    SeaIceCommitTotals* chunkTotals = chunkTotalsBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint32_t localIceColumns = 0U;
            world::CompensatedSum localIceMass{};
            world::CompensatedSum localIceArea{};
            world::CompensatedSum localTotalArea{};
            double localMaximumThickness = 0.0;
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 0.0);
                world::accumulate(localTotalArea, area);
                const bool molten =
                    columns.surfaceLiquidFraction[columnIndex] > planetColumns::crustMeltPercolationThreshold;
                const double localOceanHeatFlux = hasPerColumnOceanBasalHeatFlux
                                                      ? oceanBasalHeatFluxWattsPerSquareMeter[columnIndex]
                                                      : temperatePolarOceanHeatFluxWattsPerSquareMeter;
                const auto sample = detail::evaluateColumnSeaIceOverDuration(
                    std::max(0.0, columns.waterMassKilograms[columnIndex]), area, molten,
                    columns.surfaceTemperatureKelvin[columnIndex],
                    columns.basalHeatFluxWattsPerSquareMeter[columnIndex], temperateOceanCirculation,
                    localOceanHeatFlux, columns.surfaceIceMassKilograms[columnIndex],
                    columns.surfaceIceFraction[columnIndex], durationSeconds);
                columns.surfaceIceMassKilograms[columnIndex] = sample.iceMassKilograms;
                columns.surfaceIceFraction[columnIndex] = sample.iceFraction;
                if (sample.iceMassKilograms > 0.0) {
                    ++localIceColumns;
                    world::accumulate(localIceMass, sample.iceMassKilograms);
                    world::accumulate(localIceArea, area * sample.iceFraction);
                    localMaximumThickness = std::max(
                        localMaximumThickness, sample.iceMassKilograms / (area * seaIceDensityKilogramsPerCubicMeter));
                }
            }
            chunkTotals[chunkIndex] = SeaIceCommitTotals{
                .iceCoveredColumnCount = localIceColumns,
                .iceMassKilograms = world::combined(localIceMass),
                .iceCoveredAreaSquareMeters = world::combined(localIceArea),
                .totalAreaSquareMeters = world::combined(localTotalArea),
                .maximumIceThicknessMeters = localMaximumThickness,
            };
        });

    world::CompensatedSum totalIceMassSum{};
    world::CompensatedSum totalIceAreaSum{};
    world::CompensatedSum totalAreaSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        result.iceCoveredColumnCount += chunkTotals[chunkIndex].iceCoveredColumnCount;
        world::accumulate(totalIceMassSum, chunkTotals[chunkIndex].iceMassKilograms);
        world::accumulate(totalIceAreaSum, chunkTotals[chunkIndex].iceCoveredAreaSquareMeters);
        world::accumulate(totalAreaSum, chunkTotals[chunkIndex].totalAreaSquareMeters);
        result.maximumSeaIceThicknessMeters =
            std::max(result.maximumSeaIceThicknessMeters, chunkTotals[chunkIndex].maximumIceThicknessMeters);
    }
    result.totalSeaIceMassKilograms = world::combined(totalIceMassSum);
    const double totalArea = world::combined(totalAreaSum);
    result.seaIceAreaFraction =
        totalArea > 0.0 ? std::clamp(world::combined(totalIceAreaSum) / totalArea, 0.0, 1.0) : 0.0;
    return result;
}

} // namespace derivean::simulation::columnHydrosphere
