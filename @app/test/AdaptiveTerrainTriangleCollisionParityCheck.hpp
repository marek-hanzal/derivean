#pragma once

#include "AdaptiveTerrainReadbackSnapshot.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/BuildStaticMeshletIndexTable.hpp"
#include "gpu-meshlets/fn/QuantizeGpuTerrainMeshletVertex.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletQuantizationBounds.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletVertex.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::application::test {

struct AdaptiveTerrainTriangleCollisionParityMetrics {
    std::uint32_t activeLeafCount = 0U;
    std::uint32_t overlappingLeafCount = 0U;
    std::uint32_t coveredProbeCount = 0U;
    std::uint32_t totalProbeCount = 0U;
    double observerLeafEdgeMeters = 9999.0;
    double maximumElevationDeltaMeters = 999.0;
    double meanElevationDeltaMeters = 999.0;
    double maximumSignedDistanceAtTriangleMeters = 999.0;
    bool indirectCountersValid = false;
    bool allVerticesFinite = false;
};

[[nodiscard]] inline bool interpolateAdaptiveTriangleElevationMeters(const glm::vec3& position0,
                                                                     const glm::vec3& position1,
                                                                     const glm::vec3& position2, double probeEastMeters,
                                                                     double probeSouthMeters,
                                                                     double& elevationMetersOut) noexcept {
    const double east0 = static_cast<double>(position0.x);
    const double south0 = static_cast<double>(position0.z);
    const double east1 = static_cast<double>(position1.x);
    const double south1 = static_cast<double>(position1.z);
    const double east2 = static_cast<double>(position2.x);
    const double south2 = static_cast<double>(position2.z);
    const double denominator = (south1 - south2) * (east0 - east2) + (east2 - east1) * (south0 - south2);
    if (std::abs(denominator) < 1.0e-9) {
        return false;
    }
    const double weight0 =
        ((south1 - south2) * (probeEastMeters - east2) + (east2 - east1) * (probeSouthMeters - south2)) / denominator;
    const double weight1 =
        ((south2 - south0) * (probeEastMeters - east2) + (east0 - east2) * (probeSouthMeters - south2)) / denominator;
    const double weight2 = 1.0 - weight0 - weight1;
    constexpr double boundaryEpsilon = -1.0e-4;
    if (weight0 < boundaryEpsilon || weight1 < boundaryEpsilon || weight2 < boundaryEpsilon) {
        return false;
    }
    elevationMetersOut = weight0 * static_cast<double>(position0.y) + weight1 * static_cast<double>(position1.y) +
                         weight2 * static_cast<double>(position2.y);
    return std::isfinite(elevationMetersOut);
}

[[nodiscard]] inline bool findCollisionBubbleSurfaceElevationMeters(
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField& collisionField, double probeEastMeters,
    double probeSouthMeters, double& elevationMetersOut) noexcept {
    const double minimumElevationMeters = collisionField.originChartMeters.y + 0.5;
    const double maximumElevationMeters =
        collisionField.originChartMeters.y +
        static_cast<double>(collisionField.samplesY - 2U) * collisionField.voxelSpacingMeters;
    constexpr double verticalStepMeters = 0.25;
    const int stepCount = static_cast<int>(
        std::floor(std::max(maximumElevationMeters - minimumElevationMeters, 0.0) / verticalStepMeters));
    double previousElevationMeters = maximumElevationMeters;
    double previousSignedDistanceMeters = 1.0e6;
    bool hasPreviousSample = false;
    for (int stepIndex = 0; stepIndex <= stepCount; ++stepIndex) {
        const double sampleElevationMeters =
            maximumElevationMeters - static_cast<double>(stepIndex) * verticalStepMeters;
        const double sampledDistanceMeters =
            collisionField.sampleSignedDistanceMeters({probeEastMeters, sampleElevationMeters, probeSouthMeters});
        if (!std::isfinite(sampledDistanceMeters)) {
            continue;
        }
        if (hasPreviousSample && previousSignedDistanceMeters > 0.0 && sampledDistanceMeters <= 0.0) {
            const double crossingFraction =
                previousSignedDistanceMeters / std::max(previousSignedDistanceMeters - sampledDistanceMeters, 1.0e-6);
            elevationMetersOut =
                previousElevationMeters + crossingFraction * (sampleElevationMeters - previousElevationMeters);
            return std::isfinite(elevationMetersOut);
        }
        previousElevationMeters = sampleElevationMeters;
        previousSignedDistanceMeters = sampledDistanceMeters;
        hasPreviousSample = true;
    }
    return false;
}

[[nodiscard]] inline AdaptiveTerrainTriangleCollisionParityMetrics measureAdaptiveTerrainTriangleVsCollisionParity(
    render::device::GraphicsDevice& graphicsDevice,
    const render::adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveRenderer,
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField& collisionField, glm::dvec2 observerChartMeters) {
    AdaptiveTerrainTriangleCollisionParityMetrics metrics{};
    const AdaptiveTerrainReadbackSnapshot snapshot =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, adaptiveRenderer);
    SDL_GPUBuffer* patchVerticesBuffer = adaptiveRenderer.activePatchVerticesBuffer();
    SDL_GPUBuffer* patchBoundsBuffer = adaptiveRenderer.activePatchQuantizationBoundsBuffer();
    if (!snapshot.valid || patchVerticesBuffer == nullptr || patchBoundsBuffer == nullptr ||
        !collisionField.isReady()) {
        return metrics;
    }
    metrics.activeLeafCount = snapshot.activeLeafCount;
    metrics.indirectCountersValid = snapshot.counters[0U] == render::gpuMeshlets::gpuTerrainMeshletTotalIndexCount &&
                                    snapshot.counters[24U] == snapshot.activeLeafCount &&
                                    snapshot.counters[25U] == 1U && snapshot.counters[26U] == 1U;

    constexpr double probeHalfSpanMeters = 6.0;
    const double minimumProbeEast = observerChartMeters.x - probeHalfSpanMeters;
    const double maximumProbeEast = observerChartMeters.x + probeHalfSpanMeters;
    const double minimumProbeSouth = observerChartMeters.y - probeHalfSpanMeters;
    const double maximumProbeSouth = observerChartMeters.y + probeHalfSpanMeters;

    std::vector<std::uint32_t> overlappingLeafIndices;
    for (std::uint32_t leafIndex = 0U; leafIndex < snapshot.activeLeafCount; ++leafIndex) {
        const glm::vec4 node = snapshot.leafPatchNodes[leafIndex];
        const double nodeWest = static_cast<double>(node.x);
        const double nodeNorth = static_cast<double>(node.y);
        const double nodeEdge = static_cast<double>(node.z);
        if (observerChartMeters.x >= nodeWest && observerChartMeters.x <= nodeWest + nodeEdge &&
            observerChartMeters.y >= nodeNorth && observerChartMeters.y <= nodeNorth + nodeEdge) {
            metrics.observerLeafEdgeMeters = std::min(metrics.observerLeafEdgeMeters, nodeEdge);
        }
        if (nodeWest + nodeEdge >= minimumProbeEast - 0.5 && nodeWest <= maximumProbeEast + 0.5 &&
            nodeNorth + nodeEdge >= minimumProbeSouth - 0.5 && nodeNorth <= maximumProbeSouth + 0.5) {
            overlappingLeafIndices.push_back(leafIndex);
        }
    }
    metrics.overlappingLeafCount = static_cast<std::uint32_t>(overlappingLeafIndices.size());
    if (overlappingLeafIndices.empty()) {
        return metrics;
    }

    constexpr std::uint32_t surfaceVerticesPerPatch = render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount;
    constexpr std::uint32_t patchVertexBytes =
        surfaceVerticesPerPatch * static_cast<std::uint32_t>(sizeof(render::gpuMeshlets::GpuTerrainMeshletVertex));
    constexpr std::uint32_t boundsByteSize =
        static_cast<std::uint32_t>(sizeof(render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds));
    std::vector<render::gpuMeshlets::GpuTerrainMeshletVertex> overlappingVertices(
        static_cast<std::size_t>(overlappingLeafIndices.size()) * surfaceVerticesPerPatch);
    std::vector<render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds> overlappingBounds(
        overlappingLeafIndices.size());
    metrics.allVerticesFinite = true;
    for (std::size_t overlapSlot = 0U; overlapSlot < overlappingLeafIndices.size(); ++overlapSlot) {
        const std::uint32_t leafIndex = overlappingLeafIndices[overlapSlot];
        auto* destinationVertices = overlappingVertices.data() + overlapSlot * surfaceVerticesPerPatch;
        if (!downloadAdaptiveTerrainBufferRange(graphicsDevice.deviceHandle(), patchVerticesBuffer,
                                                leafIndex * patchVertexBytes, patchVertexBytes, destinationVertices) ||
            !downloadAdaptiveTerrainBufferRange(graphicsDevice.deviceHandle(), patchBoundsBuffer,
                                                leafIndex * boundsByteSize, boundsByteSize,
                                                &overlappingBounds[overlapSlot])) {
            metrics.allVerticesFinite = false;
            return metrics;
        }
        const auto& bounds = overlappingBounds[overlapSlot];
        if (!std::isfinite(bounds.originAndHorizontalEdgeMeters.x) ||
            !std::isfinite(bounds.originAndHorizontalEdgeMeters.y) ||
            !std::isfinite(bounds.originAndHorizontalEdgeMeters.z) ||
            !std::isfinite(bounds.originAndHorizontalEdgeMeters.w) ||
            !std::isfinite(bounds.elevationSpanSkirtAndMetadata.x) ||
            !std::isfinite(bounds.elevationSpanSkirtAndMetadata.y)) {
            metrics.allVerticesFinite = false;
        }
        for (std::uint32_t vertexIndex = 0U; vertexIndex < surfaceVerticesPerPatch; ++vertexIndex) {
            const glm::vec3 point = render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(
                destinationVertices[vertexIndex], bounds, false);
            const glm::vec3 normal =
                render::gpuMeshlets::unpackGpuTerrainMeshletChartNormal(destinationVertices[vertexIndex]);
            if (!std::isfinite(point.x) || !std::isfinite(point.y) || !std::isfinite(point.z) ||
                !std::isfinite(normal.x) || !std::isfinite(normal.y) || !std::isfinite(normal.z)) {
                metrics.allVerticesFinite = false;
            }
        }
    }

    const auto indexTable = render::gpuMeshlets::buildStaticMeshletIndexTable();
    constexpr std::uint32_t surfaceIndexCount = render::gpuMeshlets::gpuTerrainMeshletSurfaceTriangleCount * 3U;
    double elevationDeltaSumMeters = 0.0;
    metrics.maximumElevationDeltaMeters = 0.0;
    metrics.maximumSignedDistanceAtTriangleMeters = 0.0;
    for (int southStep = -3; southStep <= 3; ++southStep) {
        for (int eastStep = -3; eastStep <= 3; ++eastStep) {
            ++metrics.totalProbeCount;
            const double probeEastMeters = observerChartMeters.x + static_cast<double>(eastStep) * 2.0;
            const double probeSouthMeters = observerChartMeters.y + static_cast<double>(southStep) * 2.0;
            double triangleElevationMeters = 0.0;
            bool hitTriangle = false;
            for (std::size_t overlapSlot = 0U; overlapSlot < overlappingLeafIndices.size() && !hitTriangle;
                 ++overlapSlot) {
                const auto* patchVertices = overlappingVertices.data() + overlapSlot * surfaceVerticesPerPatch;
                const auto& bounds = overlappingBounds[overlapSlot];
                for (std::uint32_t indexOffset = 0U; indexOffset < surfaceIndexCount; indexOffset += 3U) {
                    const std::uint16_t index0 = indexTable[indexOffset + 0U];
                    const std::uint16_t index1 = indexTable[indexOffset + 1U];
                    const std::uint16_t index2 = indexTable[indexOffset + 2U];
                    if (index0 >= surfaceVerticesPerPatch || index1 >= surfaceVerticesPerPatch ||
                        index2 >= surfaceVerticesPerPatch) {
                        continue;
                    }
                    const glm::vec3 position0 =
                        render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(patchVertices[index0], bounds, false);
                    const glm::vec3 position1 =
                        render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(patchVertices[index1], bounds, false);
                    const glm::vec3 position2 =
                        render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(patchVertices[index2], bounds, false);
                    if (interpolateAdaptiveTriangleElevationMeters(position0, position1, position2, probeEastMeters,
                                                                   probeSouthMeters, triangleElevationMeters)) {
                        hitTriangle = true;
                        break;
                    }
                }
            }
            double collisionSurfaceMeters = 0.0;
            if (!hitTriangle || !findCollisionBubbleSurfaceElevationMeters(collisionField, probeEastMeters,
                                                                           probeSouthMeters, collisionSurfaceMeters)) {
                continue;
            }
            const double signedDistanceAtTriangle = std::abs(collisionField.sampleSignedDistanceMeters(
                {probeEastMeters, triangleElevationMeters, probeSouthMeters}));
            const double elevationDeltaMeters = std::abs(triangleElevationMeters - collisionSurfaceMeters);
            metrics.maximumElevationDeltaMeters = std::max(metrics.maximumElevationDeltaMeters, elevationDeltaMeters);
            metrics.maximumSignedDistanceAtTriangleMeters =
                std::max(metrics.maximumSignedDistanceAtTriangleMeters, signedDistanceAtTriangle);
            elevationDeltaSumMeters += elevationDeltaMeters;
            ++metrics.coveredProbeCount;
        }
    }
    if (metrics.coveredProbeCount > 0U) {
        metrics.meanElevationDeltaMeters = elevationDeltaSumMeters / static_cast<double>(metrics.coveredProbeCount);
    }
    return metrics;
}

} // namespace derivean::application::test
