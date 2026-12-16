#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <vector>

namespace derivean::simulation::crustalSurface {

void refreshCrustalAiryElevations(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                  const SpeciesPropertyLookup& lookup,
                                  std::span<const double> upperMantleDensityKilogramsPerCubicMeter,
                                  std::span<const double> dynamicTopographyMeters, CrustalSurfaceState& stateInOut,
                                  core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    std::vector<double> rawAiryElevations(cellCount, 0.0);
    std::array<std::vector<std::uint32_t>, crustalStratigraphyLayerCount> layerSlotLookups{};
    for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        populateLayerMultiSpeciesSlotLookup(stateInOut.layerMultiSpeciesInventories[layerIndex], cellCount,
                                            layerSlotLookups[layerIndex], workQueue);
    }

    constexpr std::size_t chunkSize = 2048U;
    const auto dispatchCells = [&](auto&& callback) {
        if (workQueue != nullptr && cellCount >= 2U * chunkSize) {
            const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize;
            workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * chunkSize;
                const std::size_t end = std::min(begin + chunkSize, static_cast<std::size_t>(cellCount));
                callback(begin, end);
            });
        } else {
            callback(0U, static_cast<std::size_t>(cellCount));
        }
    };

    dispatchCells([&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto cellId = static_cast<std::uint32_t>(cellIndex);
            const double mantleDensity = std::max(upperMantleDensityKilogramsPerCubicMeter[cellIndex], 1.0);
            double airyElevationMeters = 0.0;
            for (std::uint32_t layerIndex = lowerCrustLayerIndex; layerIndex < crustalStratigraphyLayerCount;
                 ++layerIndex) {
                const double thickness =
                    std::max(static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][cellId]), 0.0);
                if (!(thickness > 0.0)) {
                    continue;
                }
                const auto& slotLookup = layerSlotLookups[layerIndex];
                const std::uint32_t slot = slotLookup.empty() ? invalidStratigraphyInventorySlot : slotLookup[cellId];
                const double layerDensity = computeLayerDensityKilogramsPerCubicMeterWithSlot(
                    stateInOut, lookup, layerIndex, cellId, slot, true);
                airyElevationMeters += ((mantleDensity - layerDensity) / mantleDensity) * thickness;
            }
            const double bakedImpactReliefMeters =
                cellId < stateInOut.impactCatalog.cellBakedImpactReliefMeters.size()
                    ? static_cast<double>(stateInOut.impactCatalog.cellBakedImpactReliefMeters[cellId])
                    : 0.0;
            rawAiryElevations[cellIndex] = airyElevationMeters + bakedImpactReliefMeters;
        }
    });

    for (auto& pendingCell : stateInOut.pendingMobileSurfaceFluid.cells) {
        if (pendingCell.cellIndex >= cellCount || !(pendingCell.thicknessMeters > 0.0)) {
            pendingCell.appliedAiryElevationOffsetMeters = 0.0;
            continue;
        }
        const double mantleDensity = std::max(upperMantleDensityKilogramsPerCubicMeter[pendingCell.cellIndex], 1.0);
        const double pendingAiryDelta =
            ((mantleDensity - pendingCell.fluidDensityKilogramsPerCubicMeter) / mantleDensity) *
            pendingCell.thicknessMeters;
        rawAiryElevations[pendingCell.cellIndex] += pendingAiryDelta;
        pendingCell.appliedAiryElevationOffsetMeters = pendingAiryDelta;
    }

    double airyAreaSum = 0.0;
    double solidAngleSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        airyAreaSum += solidAngle * rawAiryElevations[cellIndex];
        solidAngleSum += solidAngle;
    }
    const double meanAiryElevation = solidAngleSum > 0.0 ? (airyAreaSum / solidAngleSum) : 0.0;
    dispatchCells([&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            stateInOut.surfaceElevationMeters[cellIndex] = static_cast<float>(
                (rawAiryElevations[cellIndex] - meanAiryElevation) + dynamicTopographyMeters[cellIndex]);
        }
    });
}

} // namespace derivean::simulation::crustalSurface
