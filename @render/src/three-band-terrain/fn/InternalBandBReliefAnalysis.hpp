#pragma once

#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "math/fn/Smoothstep.hpp"
#include "three-band-terrain/fn/BandBSampledNodeRecord.hpp"
#include "three-band-terrain/schema/BreaklineMeshletGpuVertex.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::render::world::detail {

// Evaluates finite-difference local slope magnitudes across the 17x17 Band B relief grid and updates bare bedrock
// exposure where steep relief emerges from macro, regional, or impact-crater morphology with minimal overburden.
inline void evaluateBandBGridSlopesAndBedrockExposure(std::span<const double> surfaceElevationsMeters,
                                                      std::span<BandBSampledNodeRecord> sampledNodes,
                                                      std::uint32_t gridSide, double nodeSpacingMeters,
                                                      double& maximumTileSlopeMagnitudeInOut) noexcept {
    for (std::uint32_t southIndex = 0U; southIndex < gridSide; ++southIndex) {
        const std::uint32_t northNeighbor = southIndex > 0U ? (southIndex - 1U) : 0U;
        const std::uint32_t southNeighbor = std::min(southIndex + 1U, gridSide - 1U);
        const double spanSouth = std::max(1.0, static_cast<double>(southNeighbor - northNeighbor)) * nodeSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const std::uint32_t westNeighbor = eastIndex > 0U ? (eastIndex - 1U) : 0U;
            const std::uint32_t eastNeighbor = std::min(eastIndex + 1U, gridSide - 1U);
            const double spanEast = std::max(1.0, static_cast<double>(eastNeighbor - westNeighbor)) * nodeSpacingMeters;
            const double gradientEast =
                (surfaceElevationsMeters[static_cast<std::size_t>(southIndex) * gridSide + eastNeighbor] -
                 surfaceElevationsMeters[static_cast<std::size_t>(southIndex) * gridSide + westNeighbor]) /
                spanEast;
            const double gradientSouth =
                (surfaceElevationsMeters[static_cast<std::size_t>(southNeighbor) * gridSide + eastIndex] -
                 surfaceElevationsMeters[static_cast<std::size_t>(northNeighbor) * gridSide + eastIndex]) /
                spanSouth;
            const double nodeSlopeMagnitude = std::hypot(gradientEast, gradientSouth);
            maximumTileSlopeMagnitudeInOut = std::max(maximumTileSlopeMagnitudeInOut, nodeSlopeMagnitude);
            BandBSampledNodeRecord& node = sampledNodes[static_cast<std::size_t>(southIndex) * gridSide + eastIndex];
            const float steepExposureFromRelief =
                static_cast<float>(simulation::math::evaluateSmoothStep(0.38, 0.72, nodeSlopeMagnitude)) *
                (1.0f - node.overburdenCoverFraction);
            node.bareBedrockExposure = std::max(node.bareBedrockExposure, steepExposureFromRelief);
        }
    }
}

inline void expandBandBTileCurvedBounds(double minimumEast, double maximumEast, double minimumSouth,
                                        double maximumSouth, double minimumElevation, double maximumElevation,
                                        double planetRadiusMeters, glm::vec3& minimumCurvedOut,
                                        glm::vec3& maximumCurvedOut) noexcept {
    minimumCurvedOut = glm::vec3{std::numeric_limits<float>::max()};
    maximumCurvedOut = glm::vec3{-std::numeric_limits<float>::max()};
    for (const double east : {minimumEast, 0.5 * (minimumEast + maximumEast), maximumEast}) {
        for (const double south : {minimumSouth, 0.5 * (minimumSouth + maximumSouth), maximumSouth}) {
            for (const double elevation : {minimumElevation, maximumElevation}) {
                const glm::dvec3 curved = engine::horizonEnvelopePyramid::projectChartPointGnomonicSphereMeters(
                    east, elevation, south, planetRadiusMeters);
                minimumCurvedOut = glm::min(minimumCurvedOut, glm::vec3(curved));
                maximumCurvedOut = glm::max(maximumCurvedOut, glm::vec3(curved));
            }
        }
    }
}

// Appends outward-facing CCW downward perimeter skirts along every open topological outer boundary edge of a Band B
// meshlet, sealing T-junction and geomorph elevation differences against Band C (65.5 km) and coastal static chunks
// without modifying interior shading normals.
inline void appendBandBPerimeterSkirts(std::vector<BreaklineMeshletGpuVertex>& verticesInOut,
                                       std::vector<std::uint16_t>& indicesInOut, std::uint32_t& rawIndexCountInOut,
                                       std::span<const std::uint8_t> boundaryEdgeMasks, double tileEdgeMeters) {
    if (verticesInOut.empty() || rawIndexCountInOut < 3U || boundaryEdgeMasks.size() != verticesInOut.size()) {
        return;
    }
    const auto packDirectedEdge = [](std::uint16_t first, std::uint16_t second) noexcept -> std::uint32_t {
        return (static_cast<std::uint32_t>(first) << 16U) | static_cast<std::uint32_t>(second);
    };
    std::unordered_set<std::uint32_t> directedEdges;
    directedEdges.reserve(static_cast<std::size_t>(rawIndexCountInOut));
    for (std::uint32_t offset = 0U; offset + 2U < rawIndexCountInOut; offset += 3U) {
        const std::uint16_t zero = indicesInOut[offset];
        const std::uint16_t one = indicesInOut[offset + 1U];
        const std::uint16_t two = indicesInOut[offset + 2U];
        directedEdges.insert(packDirectedEdge(zero, one));
        directedEdges.insert(packDirectedEdge(one, two));
        directedEdges.insert(packDirectedEdge(two, zero));
    }

    const float skirtDropMeters = std::clamp(0.08f * static_cast<float>(tileEdgeMeters) / 16.0f, 0.25f, 4.0f);
    double tileCenterEastMeters = 0.0;
    double tileCenterSouthMeters = 0.0;
    for (const BreaklineMeshletGpuVertex& vertex : verticesInOut) {
        tileCenterEastMeters += static_cast<double>(vertex.positionChartAndSteepShellWeight.x);
        tileCenterSouthMeters += static_cast<double>(vertex.positionChartAndSteepShellWeight.z);
    }
    const double inverseVertexCount = 1.0 / static_cast<double>(verticesInOut.size());
    tileCenterEastMeters *= inverseVertexCount;
    tileCenterSouthMeters *= inverseVertexCount;

    std::unordered_map<std::uint16_t, std::uint16_t> topToBottomVertex;
    const auto acquireBottomVertex = [&](std::uint16_t topIndex) -> std::uint16_t {
        if (const auto iterator = topToBottomVertex.find(topIndex); iterator != topToBottomVertex.end()) {
            return iterator->second;
        }
        if (verticesInOut.size() >= 65'535U) {
            return topIndex;
        }
        BreaklineMeshletGpuVertex skirtVertex = verticesInOut[topIndex];
        skirtVertex.positionChartAndSteepShellWeight.y -= skirtDropMeters;
        skirtVertex.positionChartAndSteepShellWeight.w = 0.0f;
        const auto bottomIndex = static_cast<std::uint16_t>(verticesInOut.size());
        verticesInOut.push_back(skirtVertex);
        topToBottomVertex.emplace(topIndex, bottomIndex);
        return bottomIndex;
    };

    indicesInOut.resize(static_cast<std::size_t>(rawIndexCountInOut));
    for (const std::uint32_t packedEdge : directedEdges) {
        const auto firstVertex = static_cast<std::uint16_t>(packedEdge >> 16U);
        const auto secondVertex = static_cast<std::uint16_t>(packedEdge & 0xFFFFU);
        if (boundaryEdgeMasks[firstVertex] == 0U || boundaryEdgeMasks[secondVertex] == 0U) {
            continue;
        }
        if (directedEdges.contains(packDirectedEdge(secondVertex, firstVertex))) {
            continue;
        }
        const std::uint16_t firstBottom = acquireBottomVertex(firstVertex);
        const std::uint16_t secondBottom = acquireBottomVertex(secondVertex);
        if (firstBottom == firstVertex || secondBottom == secondVertex) {
            continue;
        }
        const glm::vec4 firstPosition = verticesInOut[firstVertex].positionChartAndSteepShellWeight;
        const glm::vec4 secondPosition = verticesInOut[secondVertex].positionChartAndSteepShellWeight;
        const glm::dvec3 vertexZero{firstPosition.x, firstPosition.y, firstPosition.z};
        const glm::dvec3 vertexOne{firstPosition.x, firstPosition.y - static_cast<double>(skirtDropMeters),
                                   firstPosition.z};
        const glm::dvec3 vertexTwo{secondPosition.x, secondPosition.y, secondPosition.z};
        const glm::dvec3 candidateNormal = glm::cross(vertexOne - vertexZero, vertexTwo - vertexZero);
        const glm::dvec3 desiredOutward{0.5 * (firstPosition.x + secondPosition.x) - tileCenterEastMeters, 0.0,
                                        0.5 * (firstPosition.z + secondPosition.z) - tileCenterSouthMeters};
        if (glm::dot(candidateNormal, desiredOutward) >= 0.0) {
            indicesInOut.push_back(firstVertex);
            indicesInOut.push_back(firstBottom);
            indicesInOut.push_back(secondVertex);
            indicesInOut.push_back(secondVertex);
            indicesInOut.push_back(firstBottom);
            indicesInOut.push_back(secondBottom);
        } else {
            indicesInOut.push_back(firstVertex);
            indicesInOut.push_back(secondVertex);
            indicesInOut.push_back(firstBottom);
            indicesInOut.push_back(secondVertex);
            indicesInOut.push_back(secondBottom);
            indicesInOut.push_back(firstBottom);
        }
    }
    rawIndexCountInOut = static_cast<std::uint32_t>(indicesInOut.size());
    if ((indicesInOut.size() & 1U) != 0U) {
        indicesInOut.push_back(0U);
    }
}

} // namespace derivean::render::world::detail
