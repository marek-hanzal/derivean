#include "crustal-surface/fn/SmoothVoronoiScalarField.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::crustalSurface {

void smoothVoronoiScalarFieldConservatively(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            std::vector<double>& valuesInOut, std::uint32_t passCount,
                                            double smoothingStrength, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double clampedStrength = std::clamp(smoothingStrength, 0.0, 0.85);
    if (passCount == 0U || !(clampedStrength > 0.0) || cellCount == 0U || valuesInOut.size() != cellCount) {
        return;
    }

    constexpr std::size_t smoothingChunkSize = 2048U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + smoothingChunkSize - 1U) / smoothingChunkSize);
    constexpr double inverseMaximumVoronoiNeighbors = 1.0 / 6.0;
    const double fluxCoefficient = clampedStrength * inverseMaximumVoronoiNeighbors;
    const auto& solidAngles = surfaceGrid.cellSolidAnglesSteradians;
    const auto& neighborCounts = surfaceGrid.cellPolygonVertexCounts;
    const auto& neighborIndices = surfaceGrid.cellNeighborIndices;

    std::vector<double> nextValues(cellCount, 0.0);
    for (std::uint32_t passIndex = 0U; passIndex < passCount; ++passIndex) {
        const auto smoothChunk = [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCell = chunkIndex * smoothingChunkSize;
            const std::size_t endCell = std::min(beginCell + smoothingChunkSize, static_cast<std::size_t>(cellCount));
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double cellSolidAngle = solidAngles[cellIndex];
                const double centerValue = valuesInOut[cellIndex];
                if (!(cellSolidAngle > 0.0)) {
                    nextValues[cellIndex] = centerValue;
                    continue;
                }
                const std::uint8_t neighborCount = std::min<std::uint8_t>(neighborCounts[cellIndex], 6U);
                double netFluxSolidAngleWeighted = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborCell = neighborIndices[cellIndex][slot];
                    const double symmetricWeight = std::min(cellSolidAngle, solidAngles[neighborCell]);
                    netFluxSolidAngleWeighted += symmetricWeight * (valuesInOut[neighborCell] - centerValue);
                }
                nextValues[cellIndex] = centerValue + (fluxCoefficient * netFluxSolidAngleWeighted) / cellSolidAngle;
            }
        };

        if (workQueue != nullptr && chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, smoothChunk);
        } else {
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                smoothChunk(chunkIndex);
            }
        }
        valuesInOut.swap(nextValues);
    }
}

} // namespace derivean::simulation::crustalSurface
