#pragma once

#include "archetype-instances/schema/ArchetypeInstanceMeshLibrary.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <map>
#include <numbers>
#include <utility>
#include <vector>

namespace derivean::render::archetypeInstances::detail {

struct FacetedRockMeshParameters {
    glm::vec3 aspectScale{1.0f, 0.80f, 0.90f};
    float embeddedBaseMeters = -0.18f;
    float radialIrregularity = 0.20f;
    float topCleavageFlatness = 0.0f;
    float beddingStepStrength = 0.0f;
    std::uint32_t shapeSeed = 1U;
};

struct RoundedCobbleMeshParameters {
    glm::vec3 aspectScale{1.0f, 0.62f, 0.85f};
    float embeddedBaseMeters = -0.22f;
    float harmonicAmplitude = 0.075f;
    float bottomFlattenThreshold = -0.35f;
    std::uint32_t shapeSeed = 2U;
};

[[nodiscard]] inline float evaluateDeterministicUnitFloat(std::uint32_t seedValue) noexcept {
    std::uint32_t state = seedValue * 747796405U + 2891336453U;
    const std::uint32_t word = ((state >> ((state >> 28U) + 4U)) ^ state) * 277803737U;
    const std::uint32_t hashed = (word >> 22U) ^ word;
    return static_cast<float>(hashed & 0x00FFFFFFU) / static_cast<float>(0x01000000U);
}

[[nodiscard]] inline float evaluateSmoothStepFloat(float edgeStart, float edgeEnd, float value) noexcept {
    const float span = edgeEnd - edgeStart;
    if (!(span > 0.0f)) {
        return value >= edgeEnd ? 1.0f : 0.0f;
    }
    const float normalized = std::clamp((value - edgeStart) / span, 0.0f, 1.0f);
    return normalized * normalized * (3.0f - 2.0f * normalized);
}

inline void buildUnitIcosahedronTopology(std::vector<glm::vec3>& verticesOut,
                                         std::vector<std::array<std::uint32_t, 3U>>& trianglesOut) {
    const float goldenRatio = 0.5f * (1.0f + std::sqrt(5.0f));
    const std::array<glm::vec3, 12U> rawVertices{{
        {-1.0f, goldenRatio, 0.0f},
        {1.0f, goldenRatio, 0.0f},
        {-1.0f, -goldenRatio, 0.0f},
        {1.0f, -goldenRatio, 0.0f},
        {0.0f, -1.0f, goldenRatio},
        {0.0f, 1.0f, goldenRatio},
        {0.0f, -1.0f, -goldenRatio},
        {0.0f, 1.0f, -goldenRatio},
        {goldenRatio, 0.0f, -1.0f},
        {goldenRatio, 0.0f, 1.0f},
        {-goldenRatio, 0.0f, -1.0f},
        {-goldenRatio, 0.0f, 1.0f},
    }};
    verticesOut.clear();
    verticesOut.reserve(rawVertices.size());
    for (const glm::vec3& rawVertex : rawVertices) {
        verticesOut.push_back(glm::normalize(rawVertex));
    }

    trianglesOut = {
        {0U, 11U, 5U},  {0U, 5U, 1U},  {0U, 1U, 7U},  {0U, 7U, 10U}, {0U, 10U, 11U}, {1U, 5U, 9U}, {5U, 11U, 4U},
        {11U, 10U, 2U}, {10U, 7U, 6U}, {7U, 1U, 8U},  {3U, 9U, 4U},  {3U, 4U, 2U},   {3U, 2U, 6U}, {3U, 6U, 8U},
        {3U, 8U, 9U},   {4U, 9U, 5U},  {2U, 4U, 11U}, {6U, 2U, 10U}, {8U, 6U, 7U},   {9U, 8U, 1U},
    };
    for (auto& triangle : trianglesOut) {
        const glm::vec3& vertexZero = verticesOut[triangle[0]];
        const glm::vec3& vertexOne = verticesOut[triangle[1]];
        const glm::vec3& vertexTwo = verticesOut[triangle[2]];
        const glm::vec3 faceCross = glm::cross(vertexOne - vertexZero, vertexTwo - vertexZero);
        const glm::vec3 faceCentroid = vertexZero + vertexOne + vertexTwo;
        if (glm::dot(faceCross, faceCentroid) < 0.0f) {
            std::swap(triangle[1], triangle[2]);
        }
    }
}

inline void subdivideUnitSphereTopologyOnce(std::vector<glm::vec3>& verticesInOut,
                                            std::vector<std::array<std::uint32_t, 3U>>& trianglesInOut) {
    std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> midpointCache;
    const auto resolveMidpointIndex = [&](std::uint32_t firstIndex, std::uint32_t secondIndex) -> std::uint32_t {
        const auto edgeKey =
            firstIndex < secondIndex ? std::pair{firstIndex, secondIndex} : std::pair{secondIndex, firstIndex};
        if (const auto iterator = midpointCache.find(edgeKey); iterator != midpointCache.end()) {
            return iterator->second;
        }
        const auto midpointIndex = static_cast<std::uint32_t>(verticesInOut.size());
        verticesInOut.push_back(glm::normalize(0.5f * (verticesInOut[firstIndex] + verticesInOut[secondIndex])));
        midpointCache.emplace(edgeKey, midpointIndex);
        return midpointIndex;
    };

    std::vector<std::array<std::uint32_t, 3U>> refinedTriangles;
    refinedTriangles.reserve(trianglesInOut.size() * 4U);
    for (const auto& triangle : trianglesInOut) {
        const std::uint32_t midpointZeroOne = resolveMidpointIndex(triangle[0], triangle[1]);
        const std::uint32_t midpointOneTwo = resolveMidpointIndex(triangle[1], triangle[2]);
        const std::uint32_t midpointTwoZero = resolveMidpointIndex(triangle[2], triangle[0]);
        refinedTriangles.push_back({triangle[0], midpointZeroOne, midpointTwoZero});
        refinedTriangles.push_back({triangle[1], midpointOneTwo, midpointZeroOne});
        refinedTriangles.push_back({triangle[2], midpointTwoZero, midpointOneTwo});
        refinedTriangles.push_back({midpointZeroOne, midpointOneTwo, midpointTwoZero});
    }
    trianglesInOut = std::move(refinedTriangles);
}

inline void normalizeAndSeatClosedMeshPositions(std::vector<glm::vec3>& positionsInOut, float embeddedBaseMeters,
                                                float& minimumVerticalOut, float& maximumVerticalOut) noexcept {
    glm::vec3 centroid{0.0f};
    for (const glm::vec3& position : positionsInOut) {
        centroid += position;
    }
    if (!positionsInOut.empty()) {
        centroid /= static_cast<float>(positionsInOut.size());
    }
    float maximumHorizontalRadius = 0.0f;
    for (glm::vec3& position : positionsInOut) {
        position -= centroid;
        maximumHorizontalRadius = std::max(maximumHorizontalRadius, std::hypot(position.x, position.z));
    }
    const float horizontalScale = maximumHorizontalRadius > 1.0e-4f ? (0.50f / maximumHorizontalRadius) : 1.0f;
    float minimumVertical = std::numeric_limits<float>::infinity();
    float maximumVertical = -std::numeric_limits<float>::infinity();
    for (glm::vec3& position : positionsInOut) {
        position *= horizontalScale;
        minimumVertical = std::min(minimumVertical, position.y);
        maximumVertical = std::max(maximumVertical, position.y);
    }
    const float verticalShift = embeddedBaseMeters - minimumVertical;
    for (glm::vec3& position : positionsInOut) {
        position.y += verticalShift;
    }
    minimumVerticalOut = embeddedBaseMeters;
    maximumVerticalOut = maximumVertical + verticalShift;
}

inline void appendLibraryVertex(ArchetypeInstanceMeshLibrary& libraryInOut, const glm::vec3& localPositionMeters,
                                const glm::vec3& localUnitNormal, float vertexHeightFraction,
                                float localAmbientOcclusion) {
    libraryInOut.packedVertexWords.emplace_back(localPositionMeters, std::clamp(vertexHeightFraction, 0.0f, 1.0f));
    libraryInOut.packedVertexWords.emplace_back(localUnitNormal, std::clamp(localAmbientOcclusion, 0.0f, 1.0f));
    ++libraryInOut.totalVertexCount;
}

inline ArchetypeInstanceMeshRange appendFacetedPolyhedronRockMesh(const FacetedRockMeshParameters& parameters,
                                                                  ArchetypeInstanceMeshLibrary& libraryInOut) {
    std::vector<glm::vec3> unitPositions;
    std::vector<std::array<std::uint32_t, 3U>> triangles;
    buildUnitIcosahedronTopology(unitPositions, triangles);

    std::vector<glm::vec3> sculptedPositions(unitPositions.size());
    for (std::size_t vertexIndex = 0U; vertexIndex < unitPositions.size(); ++vertexIndex) {
        const glm::vec3& direction = unitPositions[vertexIndex];
        const float randomRadius =
            evaluateDeterministicUnitFloat(parameters.shapeSeed ^ static_cast<std::uint32_t>(vertexIndex * 193U + 17U));
        const float radiusScale = 1.0f + parameters.radialIrregularity * (2.0f * randomRadius - 1.0f);
        glm::vec3 point = direction * radiusScale * parameters.aspectScale;
        if (parameters.topCleavageFlatness > 0.0f && point.y > 0.30f * parameters.aspectScale.y) {
            const float excessHeight = point.y - 0.30f * parameters.aspectScale.y;
            point.y -= excessHeight * parameters.topCleavageFlatness;
        }
        if (parameters.beddingStepStrength > 0.0f) {
            const float stepWave = std::sin(point.y * 9.0f + static_cast<float>(parameters.shapeSeed & 7U));
            point.x *= 1.0f + parameters.beddingStepStrength * stepWave;
            point.z *= 1.0f - parameters.beddingStepStrength * 0.7f * stepWave;
        }
        sculptedPositions[vertexIndex] = point;
    }

    float minimumVertical = parameters.embeddedBaseMeters;
    float maximumVertical = 0.5f;
    normalizeAndSeatClosedMeshPositions(sculptedPositions, parameters.embeddedBaseMeters, minimumVertical,
                                        maximumVertical);
    const float verticalSpan = std::max(maximumVertical - minimumVertical, 1.0e-4f);

    const std::uint32_t firstVertex = libraryInOut.totalVertexCount;
    const auto firstIndex = static_cast<std::uint32_t>(libraryInOut.triangleIndices.size());
    for (auto triangle : triangles) {
        const glm::vec3& positionZero = sculptedPositions[triangle[0]];
        glm::vec3 positionOne = sculptedPositions[triangle[1]];
        glm::vec3 positionTwo = sculptedPositions[triangle[2]];
        glm::vec3 faceCross = glm::cross(positionOne - positionZero, positionTwo - positionZero);
        const glm::vec3 faceCentroid = (positionZero + positionOne + positionTwo) * (1.0f / 3.0f);
        if (glm::dot(faceCross, faceCentroid - glm::vec3{0.0f, 0.5f * (minimumVertical + maximumVertical), 0.0f}) <
            0.0f) {
            std::swap(positionOne, positionTwo);
            faceCross = -faceCross;
        }
        const glm::vec3 faceNormal = glm::normalize(faceCross);
        const std::array<glm::vec3, 3U> facePositions{positionZero, positionOne, positionTwo};
        const std::uint32_t baseFaceVertex = libraryInOut.totalVertexCount;
        for (std::uint32_t cornerIndex = 0U; cornerIndex < 3U; ++cornerIndex) {
            const glm::vec3& cornerPosition = facePositions[cornerIndex];
            const float heightFraction = std::clamp((cornerPosition.y - minimumVertical) / verticalSpan, 0.0f, 1.0f);
            const float localAmbientOcclusion = 0.52f + 0.48f * evaluateSmoothStepFloat(0.0f, 0.55f, heightFraction);
            appendLibraryVertex(libraryInOut, cornerPosition, faceNormal, heightFraction, localAmbientOcclusion);
            libraryInOut.triangleIndices.push_back(static_cast<std::uint16_t>(baseFaceVertex + cornerIndex));
        }
    }

    const auto indexCount = static_cast<std::uint32_t>(libraryInOut.triangleIndices.size()) - firstIndex;
    libraryInOut.totalTriangleCount += indexCount / 3U;
    return ArchetypeInstanceMeshRange{
        .firstIndex = firstIndex,
        .indexCount = indexCount,
        .firstVertex = firstVertex,
        .vertexCount = libraryInOut.totalVertexCount - firstVertex,
    };
}

} // namespace derivean::render::archetypeInstances::detail
