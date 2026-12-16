#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <vector>

namespace derivean::simulation::crustalSurface {

void refreshCrustalAiryElevations(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                  const SpeciesPropertyLookup& lookup,
                                  std::span<const double> upperMantleDensityKilogramsPerCubicMeter,
                                  std::span<const double> dynamicTopographyMeters, CrustalSurfaceState& stateInOut,
                                  core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    std::vector<double> rawAiryElevations(cellCount, 0.0);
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
            rawAiryElevations[cellIndex] =
                computeCellAiryElevationMeters(stateInOut, lookup, static_cast<std::uint32_t>(cellIndex),
                                               upperMantleDensityKilogramsPerCubicMeter[cellIndex]);
        }
    });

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
