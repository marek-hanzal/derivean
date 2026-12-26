#pragma once

#include "dual-contouring/fn/InternalRockCleavagePlanes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::surfaceClutter::detail {

struct GeodesicPolyhedronTemplate {
    std::vector<glm::dvec3> unitDirections;
    std::vector<std::uint32_t> triangleIndices;
};

struct ClutterCleavagePlane {
    glm::dvec3 unitNormal{0.0, 1.0, 0.0};
    double distanceOffset = 1.0;
};

[[nodiscard]] inline GeodesicPolyhedronTemplate subdivideUnitPolyhedron(
    const std::vector<glm::dvec3>& baseVertices, const std::vector<std::array<std::uint32_t, 3U>>& baseFaces,
    std::uint32_t subdivisionFrequency) {
    const std::uint32_t frequency = std::max(subdivisionFrequency, 1U);
    GeodesicPolyhedronTemplate output{};
    output.triangleIndices.reserve(baseFaces.size() * frequency * frequency * 3U);

    const auto findOrAppendDirection = [&](const glm::dvec3& candidateDirection) -> std::uint32_t {
        for (std::size_t existingIndex = 0U; existingIndex < output.unitDirections.size(); ++existingIndex) {
            if (glm::dot(output.unitDirections[existingIndex], candidateDirection) > 0.9999995) {
                return static_cast<std::uint32_t>(existingIndex);
            }
        }
        const auto assignedIndex = static_cast<std::uint32_t>(output.unitDirections.size());
        output.unitDirections.push_back(candidateDirection);
        return assignedIndex;
    };

    const std::uint32_t stride = frequency + 1U;
    std::vector<std::uint32_t> latticeIndices(static_cast<std::size_t>(stride) * static_cast<std::size_t>(stride), 0U);
    const auto latticeSlot = [stride](std::uint32_t row, std::uint32_t column) noexcept -> std::size_t {
        return static_cast<std::size_t>(row) * static_cast<std::size_t>(stride) + static_cast<std::size_t>(column);
    };

    for (const auto& face : baseFaces) {
        glm::dvec3 firstVertex = glm::normalize(baseVertices[face[0U]]);
        glm::dvec3 secondVertex = glm::normalize(baseVertices[face[1U]]);
        glm::dvec3 thirdVertex = glm::normalize(baseVertices[face[2U]]);
        if (glm::dot(glm::cross(secondVertex - firstVertex, thirdVertex - firstVertex),
                     firstVertex + secondVertex + thirdVertex) < 0.0) {
            std::swap(secondVertex, thirdVertex);
        }

        for (std::uint32_t row = 0U; row <= frequency; ++row) {
            for (std::uint32_t column = 0U; column <= frequency - row; ++column) {
                const double firstWeight =
                    static_cast<double>(frequency - row - column) / static_cast<double>(frequency);
                const double secondWeight = static_cast<double>(column) / static_cast<double>(frequency);
                const double thirdWeight = static_cast<double>(row) / static_cast<double>(frequency);
                const glm::dvec3 direction =
                    glm::normalize(firstWeight * firstVertex + secondWeight * secondVertex + thirdWeight * thirdVertex);
                latticeIndices[latticeSlot(row, column)] = findOrAppendDirection(direction);
            }
        }

        for (std::uint32_t row = 0U; row < frequency; ++row) {
            const std::uint32_t columnsInRow = frequency - row;
            for (std::uint32_t column = 0U; column < columnsInRow; ++column) {
                const std::uint32_t lowerLeft = latticeIndices[latticeSlot(row, column)];
                const std::uint32_t lowerRight = latticeIndices[latticeSlot(row, column + 1U)];
                const std::uint32_t upperLeft = latticeIndices[latticeSlot(row + 1U, column)];
                output.triangleIndices.push_back(lowerLeft);
                output.triangleIndices.push_back(lowerRight);
                output.triangleIndices.push_back(upperLeft);
                if (column + 1U < columnsInRow) {
                    const std::uint32_t upperRight = latticeIndices[latticeSlot(row + 1U, column + 1U)];
                    output.triangleIndices.push_back(lowerRight);
                    output.triangleIndices.push_back(upperRight);
                    output.triangleIndices.push_back(upperLeft);
                }
            }
        }
    }
    return output;
}

[[nodiscard]] inline GeodesicPolyhedronTemplate buildSubdividedIcosahedron(std::uint32_t subdivisionFrequency) {
    const double goldenRatio = 0.5 * (1.0 + std::sqrt(5.0));
    const std::vector<glm::dvec3> vertices{
        {-1.0, goldenRatio, 0.0}, {1.0, goldenRatio, 0.0}, {-1.0, -goldenRatio, 0.0}, {1.0, -goldenRatio, 0.0},
        {0.0, -1.0, goldenRatio}, {0.0, 1.0, goldenRatio}, {0.0, -1.0, -goldenRatio}, {0.0, 1.0, -goldenRatio},
        {goldenRatio, 0.0, -1.0}, {goldenRatio, 0.0, 1.0}, {-goldenRatio, 0.0, -1.0}, {-goldenRatio, 0.0, 1.0},
    };
    const std::vector<std::array<std::uint32_t, 3U>> faces{
        {0U, 11U, 5U},  {0U, 5U, 1U},  {0U, 1U, 7U},  {0U, 7U, 10U}, {0U, 10U, 11U}, {1U, 5U, 9U}, {5U, 11U, 4U},
        {11U, 10U, 2U}, {10U, 7U, 6U}, {7U, 1U, 8U},  {3U, 9U, 4U},  {3U, 4U, 2U},   {3U, 2U, 6U}, {3U, 6U, 8U},
        {3U, 8U, 9U},   {4U, 9U, 5U},  {2U, 4U, 11U}, {6U, 2U, 10U}, {8U, 6U, 7U},   {9U, 8U, 1U},
    };
    return subdivideUnitPolyhedron(vertices, faces, subdivisionFrequency);
}

[[nodiscard]] inline GeodesicPolyhedronTemplate buildSubdividedHexagonalBipyramid(std::uint32_t subdivisionFrequency) {
    std::vector<glm::dvec3> vertices;
    vertices.reserve(8U);
    vertices.emplace_back(0.0, 1.0, 0.0);
    vertices.emplace_back(0.0, -1.0, 0.0);
    for (std::uint32_t ringIndex = 0U; ringIndex < 6U; ++ringIndex) {
        const double azimuthRadians = (2.0 * std::numbers::pi * static_cast<double>(ringIndex)) / 6.0;
        vertices.emplace_back(std::cos(azimuthRadians), 0.0, std::sin(azimuthRadians));
    }
    std::vector<std::array<std::uint32_t, 3U>> faces;
    faces.reserve(12U);
    for (std::uint32_t ringIndex = 0U; ringIndex < 6U; ++ringIndex) {
        const std::uint32_t current = 2U + ringIndex;
        const std::uint32_t next = 2U + ((ringIndex + 1U) % 6U);
        faces.push_back({0U, next, current});
        faces.push_back({1U, current, next});
    }
    return subdivideUnitPolyhedron(vertices, faces, subdivisionFrequency);
}

[[nodiscard]] inline double intersectCleavagePlanesAlongDirection(const std::vector<ClutterCleavagePlane>& planes,
                                                                  const glm::dvec3& unitDirection) noexcept {
    double minimumRayDistance = 1.0e6;
    for (const ClutterCleavagePlane& plane : planes) {
        const double projection = glm::dot(plane.unitNormal, unitDirection);
        if (projection > 1.0e-4) {
            minimumRayDistance = std::min(minimumRayDistance, plane.distanceOffset / projection);
        }
    }
    return std::clamp(minimumRayDistance, 0.12, 2.5);
}

[[nodiscard]] inline std::vector<ClutterCleavagePlane> buildAngularRockCleavagePlanes(std::uint64_t& generatorState,
                                                                                      std::uint32_t interiorPlaneCount,
                                                                                      const glm::dvec3& triaxialAspect,
                                                                                      double restingUndersideFraction) {
    using namespace dualContouring::detail;
    std::vector<ClutterCleavagePlane> planes;
    planes.reserve(static_cast<std::size_t>(interiorPlaneCount) + 2U);

    // Gently tilted resting underside plane keeps angular talus blocks and scree clasts seated naturally.
    const glm::dvec3 undersideNormal = glm::normalize(glm::dvec3{
        sampleUniformRange(generatorState, -0.10, 0.10),
        -1.0,
        sampleUniformRange(generatorState, -0.10, 0.10),
    });
    planes.push_back(ClutterCleavagePlane{
        .unitNormal = undersideNormal,
        .distanceOffset = triaxialAspect.y * restingUndersideFraction,
    });

    const glm::dvec3 crownNormal = glm::normalize(glm::dvec3{
        sampleUniformRange(generatorState, -0.24, 0.24),
        1.0,
        sampleUniformRange(generatorState, -0.24, 0.24),
    });
    planes.push_back(ClutterCleavagePlane{
        .unitNormal = crownNormal,
        .distanceOffset = triaxialAspect.y * sampleUniformRange(generatorState, 0.88, 1.04),
    });

    const UnitQuaternion ringOrientation = sampleDeterministicRotation(generatorState);
    const double goldenAngleRadians = std::numbers::pi * (3.0 - std::sqrt(5.0));
    for (std::uint32_t planeIndex = 0U; planeIndex < interiorPlaneCount; ++planeIndex) {
        const double verticalCoordinate =
            1.0 - (2.0 * (static_cast<double>(planeIndex) + 0.5)) / static_cast<double>(interiorPlaneCount);
        const double horizontalRadius = std::sqrt(std::max(0.0, 1.0 - verticalCoordinate * verticalCoordinate));
        const double azimuthRadians = goldenAngleRadians * static_cast<double>(planeIndex);
        const glm::dvec3 baseDirection{
            std::cos(azimuthRadians) * horizontalRadius,
            verticalCoordinate,
            std::sin(azimuthRadians) * horizontalRadius,
        };
        const glm::dvec3 rotated = rotateByUnitQuaternion(ringOrientation, baseDirection);
        const glm::dvec3 jitter{
            sampleUniformRange(generatorState, -0.16, 0.16),
            sampleUniformRange(generatorState, -0.16, 0.16),
            sampleUniformRange(generatorState, -0.16, 0.16),
        };
        const glm::dvec3 unitNormal = glm::normalize(rotated + jitter);
        const glm::dvec3 scaledNormal{
            unitNormal.x * triaxialAspect.x,
            unitNormal.y * triaxialAspect.y,
            unitNormal.z * triaxialAspect.z,
        };
        planes.push_back(ClutterCleavagePlane{
            .unitNormal = unitNormal,
            .distanceOffset = glm::length(scaledNormal) * sampleUniformRange(generatorState, 0.84, 1.04),
        });
    }
    return planes;
}

} // namespace derivean::engine::surfaceClutter::detail
