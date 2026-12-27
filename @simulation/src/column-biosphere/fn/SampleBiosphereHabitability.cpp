#include "column-biosphere/fn/SampleBiosphereHabitability.hpp"

#include "column-biosphere/constant/ColumnBiosphereConstants.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnBiosphere {
namespace {

struct HabitabilityChunkTotals {
    double totalSolidAngle = 0.0;
    double totalInsolationSolidAngle = 0.0;
    double habitableOceanInsolationSolidAngle = 0.0;
    double oceanSolidAngle = 0.0;
    double subaerialLandSolidAngle = 0.0;
};

} // namespace

BiosphereHabitabilitySummary sampleBiosphereHabitability(const planetColumns::PlanetColumns& columns,
                                                         core::WorkQueue* workQueue) {
    BiosphereHabitabilitySummary summary{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return summary;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<HabitabilityChunkTotals> chunkBuffer(chunkCount);
    HabitabilityChunkTotals* chunkTotals = chunkBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum solidAngleSum{};
            world::CompensatedSum insolationSum{};
            world::CompensatedSum habitableOceanSum{};
            world::CompensatedSum oceanSolidAngleSum{};
            world::CompensatedSum subaerialLandSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                const double area = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double surfaceTemperatureKelvin = columns.surfaceTemperatureKelvin[columnIndex];
                const double liquidCrustFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                    surfaceTemperatureKelvin, columns.surfaceLiquidFraction[columnIndex],
                    columns.lithosphereThicknessMeters[columnIndex]);
                const double waterDepthMeters =
                    columns.waterMassKilograms[columnIndex] > 0.0
                        ? (columns.waterMassKilograms[columnIndex] /
                           (area * planetColumns::referenceWaterDensityKilogramsPerCubicMeter))
                        : 0.0;
                const double iceFraction = std::clamp(columns.surfaceIceFraction[columnIndex], 0.0, 1.0);
                const double insolationFactor = columns.parameters.uniformInsolationControl
                                                    ? 1.0
                                                    : columnThermal::annualMeanLatitudeInsolationFactor(
                                                          grid.cellDirections[columnIndex].coordinateY);
                const double insolationWeight = solidAngle * insolationFactor;

                const double solidCrustGate =
                    1.0 - math::evaluateSmoothStep(0.0, moltenCrustCutoffLiquidFraction, liquidCrustFraction);
                const double oceanPresence =
                    math::evaluateSmoothStep(0.0, liquidOceanPresenceDepthMeters, waterDepthMeters);
                const double phototrophicThermalWindow =
                    math::evaluateSmoothStep(phototrophicColdLowerKelvin, phototrophicColdUpperKelvin,
                                             surfaceTemperatureKelvin) *
                    (1.0 - math::evaluateSmoothStep(phototrophicHotLowerKelvin, phototrophicHotUpperKelvin,
                                                    surfaceTemperatureKelvin));
                const double habitableOceanWeight =
                    oceanPresence * (1.0 - iceFraction) * phototrophicThermalWindow * solidCrustGate;

                const double subaerialFraction = 1.0 - oceanPresence;
                const double temperateLandGate =
                    math::evaluateSmoothStep(oxidativeLandFreezingLowerKelvin, oxidativeLandFreezingUpperKelvin,
                                             surfaceTemperatureKelvin) *
                    (1.0 - math::evaluateSmoothStep(hotCrustLandCutoffLowerKelvin, hotCrustLandCutoffUpperKelvin,
                                                    surfaceTemperatureKelvin)) *
                    solidCrustGate;
                const double exposedLandWeight = subaerialFraction * temperateLandGate;

                world::accumulate(solidAngleSum, solidAngle);
                world::accumulate(insolationSum, insolationWeight);
                world::accumulate(habitableOceanSum, insolationWeight * habitableOceanWeight);
                world::accumulate(oceanSolidAngleSum, solidAngle * oceanPresence * solidCrustGate);
                world::accumulate(subaerialLandSum, solidAngle * exposedLandWeight);
            }
            chunkTotals[chunkIndex] = HabitabilityChunkTotals{
                .totalSolidAngle = world::combined(solidAngleSum),
                .totalInsolationSolidAngle = world::combined(insolationSum),
                .habitableOceanInsolationSolidAngle = world::combined(habitableOceanSum),
                .oceanSolidAngle = world::combined(oceanSolidAngleSum),
                .subaerialLandSolidAngle = world::combined(subaerialLandSum),
            };
        });

    world::CompensatedSum globalSolidAngle{};
    world::CompensatedSum globalInsolation{};
    world::CompensatedSum globalHabitableOcean{};
    world::CompensatedSum globalOceanSolidAngle{};
    world::CompensatedSum globalSubaerialLand{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(globalSolidAngle, chunkTotals[chunkIndex].totalSolidAngle);
        world::accumulate(globalInsolation, chunkTotals[chunkIndex].totalInsolationSolidAngle);
        world::accumulate(globalHabitableOcean, chunkTotals[chunkIndex].habitableOceanInsolationSolidAngle);
        world::accumulate(globalOceanSolidAngle, chunkTotals[chunkIndex].oceanSolidAngle);
        world::accumulate(globalSubaerialLand, chunkTotals[chunkIndex].subaerialLandSolidAngle);
    }

    const double totalSolidAngle = world::combined(globalSolidAngle);
    const double totalInsolation = world::combined(globalInsolation);
    summary.habitableSunlitOceanFraction =
        totalInsolation > 0.0 ? std::clamp(world::combined(globalHabitableOcean) / totalInsolation, 0.0, 1.0) : 0.0;
    summary.oceanAreaFraction =
        totalSolidAngle > 0.0 ? std::clamp(world::combined(globalOceanSolidAngle) / totalSolidAngle, 0.0, 1.0) : 0.0;
    summary.subaerialLandFraction =
        totalSolidAngle > 0.0 ? std::clamp(world::combined(globalSubaerialLand) / totalSolidAngle, 0.0, 1.0) : 0.0;
    return summary;
}

} // namespace derivean::simulation::columnBiosphere
