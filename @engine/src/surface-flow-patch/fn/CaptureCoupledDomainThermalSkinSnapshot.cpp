#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/InlineCellThermodynamics.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::size_t snapshotParallelRowStripsPerTile = 4U;

struct StripVolumeAccumulators {
    double mobileVolumeCubicMeters = 0.0;
    double totalVolumeCubicMeters = 0.0;
};

} // namespace

void captureCoupledDomainThermalSkinSnapshot(const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
                                             const simulation::surfaceFlow::SurfaceFlowState& coupledState,
                                             std::span<const double> coupledSkinTemperaturesKelvin,
                                             const CoupledSurfaceFlowDomainLayout& layout,
                                             const simulation::surfaceFlow::SurfaceFlowConfiguration& configuration,
                                             PreStepThermalSkinSnapshot& snapshotOut,
                                             std::span<TileVolumeTotals> initialTileTotalsOut,
                                             core::WorkQueue* workQueue) {
    const std::size_t cellCount = coupledState.cells.size();
    const std::size_t tileCount = std::min(layout.tileKeys.size(), initialTileTotalsOut.size());
    const std::uint32_t side = layout.gridSideCells;
    snapshotOut.surfaceElevationsMeters.resize(cellCount);
    snapshotOut.mobileVolumesCubicMeters.resize(cellCount);
    snapshotOut.densitiesKilogramsPerCubicMeter.resize(cellCount);
    snapshotOut.skinEnergyAnomaliesJoules.resize(cellCount);

    const std::size_t stripsPerTile = side >= snapshotParallelRowStripsPerTile ? snapshotParallelRowStripsPerTile : 1U;
    const std::size_t totalStrips = tileCount * stripsPerTile;
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto stripTotals = frameArena::makeFilledArenaVector<StripVolumeAccumulators>(scratchArena, totalStrips);

    const auto captureStrip = [&](std::size_t stripTaskIndex) noexcept {
        const std::size_t tileIndex = stripTaskIndex / stripsPerTile;
        const std::size_t stripIndex = stripTaskIndex % stripsPerTile;
        const std::uint32_t beginRow = static_cast<std::uint32_t>((stripIndex * side) / stripsPerTile);
        const std::uint32_t endRow = static_cast<std::uint32_t>(((stripIndex + 1U) * side) / stripsPerTile);
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::size_t beginLocal = static_cast<std::size_t>(beginRow) * side;
        const std::size_t endLocal = static_cast<std::size_t>(endRow) * side;

        world::CompensatedSum mobileVolumeSum{};
        world::CompensatedSum totalVolumeSum{};
        for (std::size_t localIndex = beginLocal; localIndex < endLocal; ++localIndex) {
            const std::size_t globalIndex = cellOffset + localIndex;
            const auto& cell = coupledState.cells[globalIndex];
            const double area = coupledGraph.cellAreasSquareMeters[globalIndex];
            const double mobileVolume = cell.mobileDepthMeters * area;
            world::accumulate(mobileVolumeSum, mobileVolume);
            world::accumulate(totalVolumeSum, (cell.mobileDepthMeters + cell.accretedBedThicknessMeters) * area);

            snapshotOut.surfaceElevationsMeters[globalIndex] = cell.bedElevationMeters + cell.mobileDepthMeters;
            snapshotOut.mobileVolumesCubicMeters[globalIndex] = mobileVolume;
            snapshotOut.densitiesKilogramsPerCubicMeter[globalIndex] = cell.densityKilogramsPerCubicMeter;
            if (cell.mobileDepthMeters > configuration.wettingThresholdMeters &&
                globalIndex < coupledSkinTemperaturesKelvin.size()) {
                const double skinThickness = computeRadiativeSkinThicknessMetersInline(cell.mobileDepthMeters);
                const double skinMass = cell.densityKilogramsPerCubicMeter * skinThickness * area;
                const double bulkSpecificEnergy = computeCellSpecificInternalEnergyInline(cell, cell.temperatureKelvin);
                const double skinSpecificEnergy =
                    computeCellSpecificInternalEnergyInline(cell, coupledSkinTemperaturesKelvin[globalIndex]);
                snapshotOut.skinEnergyAnomaliesJoules[globalIndex] =
                    skinMass * (skinSpecificEnergy - bulkSpecificEnergy);
            } else {
                snapshotOut.skinEnergyAnomaliesJoules[globalIndex] = 0.0;
            }
        }
        stripTotals[stripTaskIndex] = StripVolumeAccumulators{
            .mobileVolumeCubicMeters = world::combined(mobileVolumeSum),
            .totalVolumeCubicMeters = world::combined(totalVolumeSum),
        };
    };

    if (workQueue == nullptr || totalStrips <= 1U) {
        for (std::size_t stripTaskIndex = 0U; stripTaskIndex < totalStrips; ++stripTaskIndex) {
            captureStrip(stripTaskIndex);
        }
    } else {
        workQueue->runBatch(totalStrips, captureStrip);
    }

    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        world::CompensatedSum tileMobileSum{};
        world::CompensatedSum tileTotalSum{};
        for (std::size_t stripIndex = 0U; stripIndex < stripsPerTile; ++stripIndex) {
            const auto& strip = stripTotals[tileIndex * stripsPerTile + stripIndex];
            world::accumulate(tileMobileSum, strip.mobileVolumeCubicMeters);
            world::accumulate(tileTotalSum, strip.totalVolumeCubicMeters);
        }
        initialTileTotalsOut[tileIndex] = TileVolumeTotals{
            .mobileVolumeCubicMeters = world::combined(tileMobileSum),
            .totalVolumeCubicMeters = world::combined(tileTotalSum),
        };
    }
}

} // namespace derivean::engine::surfaceFlowPatch
