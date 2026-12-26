#include "surface-clutter/fn/BuildSurfaceClutterArchetypeAtlas.hpp"

#include "dual-contouring/fn/ComputeCreasedMeshNormals.hpp"
#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/fn/InternalSurfaceClutterArchetypeShapes.hpp"
#include "surface-clutter/fn/InternalSurfaceClutterPrimitives.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceClutter {
namespace {

struct ArchetypeNormalizationFrame {
    glm::dvec3 centerOffset{0.0, 0.0, 0.0};
    double uniformScale = 1.0;
};

void assembleArchetypeGeometry(const detail::ArchetypeShapeDescriptor& descriptor, std::uint32_t levelOfDetailIndex,
                               std::vector<glm::dvec3>& sharedPositionsOut,
                               std::vector<std::uint32_t>& sharedIndicesOut) {
    sharedPositionsOut.clear();
    sharedIndicesOut.clear();
    if (descriptor.familyIndex < 3U) {
        constexpr std::array<std::uint32_t, surfaceClutterLevelOfDetailCount> frequencies{4U, 2U, 1U};
        const detail::GeodesicPolyhedronTemplate sphereTemplate =
            detail::buildSubdividedIcosahedron(frequencies[levelOfDetailIndex]);
        sharedPositionsOut.reserve(sphereTemplate.unitDirections.size());
        for (const glm::dvec3& unitDirection : sphereTemplate.unitDirections) {
            sharedPositionsOut.push_back(detail::evaluateSingleRockSurfacePoint(descriptor, unitDirection));
        }
        sharedIndicesOut = sphereTemplate.triangleIndices;
        return;
    }

    const detail::GeodesicPolyhedronTemplate clastTemplate =
        levelOfDetailIndex == 0U ? detail::buildSubdividedHexagonalBipyramid(2U)
                                 : (levelOfDetailIndex == 1U ? detail::buildSubdividedIcosahedron(1U)
                                                             : detail::buildSubdividedHexagonalBipyramid(1U));
    sharedPositionsOut.reserve(descriptor.clusterStones.size() * clastTemplate.unitDirections.size());
    sharedIndicesOut.reserve(descriptor.clusterStones.size() * clastTemplate.triangleIndices.size());

    constexpr double commonBasalFloorY = -0.30;
    for (const detail::ClusterStoneSpecification& stone : descriptor.clusterStones) {
        const auto vertexBase = static_cast<std::uint32_t>(sharedPositionsOut.size());
        double stoneMinimumY = std::numeric_limits<double>::infinity();
        std::vector<glm::dvec3> rotatedStonePositions;
        rotatedStonePositions.reserve(clastTemplate.unitDirections.size());
        for (const glm::dvec3& unitDirection : clastTemplate.unitDirections) {
            const double rayDistance = detail::intersectCleavagePlanesAlongDirection(stone.planes, unitDirection);
            const glm::dvec3 localPosition =
                dualContouring::detail::rotateByUnitQuaternion(stone.orientation, unitDirection * rayDistance) *
                stone.stoneScale;
            stoneMinimumY = std::min(stoneMinimumY, localPosition.y);
            rotatedStonePositions.push_back(localPosition);
        }
        const double verticalShift = (commonBasalFloorY - stone.verticalRootRecess) - stoneMinimumY;
        for (const glm::dvec3& localPosition : rotatedStonePositions) {
            sharedPositionsOut.push_back(stone.horizontalOffsetMeters +
                                         glm::dvec3{localPosition.x, localPosition.y + verticalShift, localPosition.z});
        }
        for (const std::uint32_t localIndex : clastTemplate.triangleIndices) {
            sharedIndicesOut.push_back(vertexBase + localIndex);
        }
    }
}

[[nodiscard]] ArchetypeNormalizationFrame computeNormalizationFrame(const std::vector<glm::dvec3>& positions,
                                                                    bool isMultiStoneCluster) noexcept {
    glm::dvec3 minimumCorner{std::numeric_limits<double>::infinity()};
    glm::dvec3 maximumCorner{-std::numeric_limits<double>::infinity()};
    for (const glm::dvec3& position : positions) {
        minimumCorner = glm::min(minimumCorner, position);
        maximumCorner = glm::max(maximumCorner, position);
    }
    const glm::dvec3 centerOffset = 0.5 * (minimumCorner + maximumCorner);
    double maximumHorizontalRadius = 1.0e-5;
    for (const glm::dvec3& position : positions) {
        const glm::dvec3 centered = position - centerOffset;
        maximumHorizontalRadius = std::max(maximumHorizontalRadius, std::hypot(centered.x, centered.z));
    }
    const double targetRadius = isMultiStoneCluster ? 0.95 : 1.0;
    return ArchetypeNormalizationFrame{
        .centerOffset = centerOffset,
        .uniformScale = targetRadius / maximumHorizontalRadius,
    };
}

} // namespace

SurfaceClutterArchetypeAtlas buildSurfaceClutterArchetypeAtlas() {
    SurfaceClutterArchetypeAtlas atlas{};
    atlas.vertices.reserve(6'200U);
    atlas.indices.reserve(20'000U);

    std::vector<glm::dvec3> sharedPositions;
    std::vector<std::uint32_t> sharedIndices;

    for (std::uint32_t archetypeIndex = 0U; archetypeIndex < surfaceClutterArchetypeCount; ++archetypeIndex) {
        const detail::ArchetypeShapeDescriptor descriptor = detail::buildArchetypeShapeDescriptor(archetypeIndex);
        const bool isMultiStoneCluster = descriptor.familyIndex == 3U;
        ArchetypeNormalizationFrame normalizationFrame{};

        for (std::uint32_t levelIndex = 0U; levelIndex < surfaceClutterLevelOfDetailCount; ++levelIndex) {
            assembleArchetypeGeometry(descriptor, levelIndex, sharedPositions, sharedIndices);
            if (levelIndex == 0U) {
                normalizationFrame = computeNormalizationFrame(sharedPositions, isMultiStoneCluster);
            }
            for (glm::dvec3& position : sharedPositions) {
                position = (position - normalizationFrame.centerOffset) * normalizationFrame.uniformScale;
            }

            const double effectiveCreaseSplitAngleDegrees =
                levelIndex == 2U ? 65.0 : descriptor.creaseSplitAngleDegrees;
            const dualContouring::DualContouringMesh creasedMesh = dualContouring::computeCreasedMeshNormals(
                sharedPositions, sharedIndices, effectiveCreaseSplitAngleDegrees);

            glm::vec3 minimumCorner{std::numeric_limits<float>::infinity()};
            glm::vec3 maximumCorner{-std::numeric_limits<float>::infinity()};
            float maximumRadius = 0.0f;
            for (const dualContouring::DualContouringVertex& vertex : creasedMesh.vertices) {
                minimumCorner = glm::min(minimumCorner, vertex.positionMeters);
                maximumCorner = glm::max(maximumCorner, vertex.positionMeters);
                maximumRadius = std::max(maximumRadius, glm::length(vertex.positionMeters));
            }
            const glm::vec3 halfExtents = glm::max(0.5f * (maximumCorner - minimumCorner), glm::vec3{0.05f});
            const float minimumElevationY = minimumCorner.y;
            const float contactBandHeight = std::max(1.25f * halfExtents.y, 1.0e-4f);

            const auto baseVertex = static_cast<std::uint32_t>(atlas.vertices.size());
            const auto firstIndex = static_cast<std::uint32_t>(atlas.indices.size());

            for (const dualContouring::DualContouringVertex& vertex : creasedMesh.vertices) {
                const float rawContact =
                    std::clamp((vertex.positionMeters.y - minimumElevationY) / contactBandHeight, 0.0f, 1.0f);
                const float smoothContact = rawContact * rawContact * (3.0f - 2.0f * rawContact);
                const float normalLength = glm::length(vertex.unitNormal);
                const glm::vec3 normalizedNormal = (std::isfinite(normalLength) && normalLength > 1.0e-6f)
                                                       ? (vertex.unitNormal / normalLength)
                                                       : glm::vec3{0.0f, 1.0f, 0.0f};
                atlas.vertices.push_back(SurfaceClutterArchetypeVertex{
                    .localPosition = vertex.positionMeters,
                    .localNormal = normalizedNormal,
                    .basalContactFactor = smoothContact,
                });
            }
            for (const std::uint32_t localIndex : creasedMesh.triangleIndices) {
                atlas.indices.push_back(static_cast<std::uint16_t>(localIndex));
            }

            atlas.slices[archetypeIndex][levelIndex] = SurfaceClutterArchetypeLevelSlice{
                .firstIndex = firstIndex,
                .indexCount = static_cast<std::uint32_t>(creasedMesh.triangleIndices.size()),
                .baseVertex = baseVertex,
                .boundingRadiusUnit = maximumRadius,
                .localHalfExtentsUnit = halfExtents,
            };
        }
    }
    return atlas;
}

const SurfaceClutterArchetypeAtlas& acquireSharedSurfaceClutterArchetypeAtlas() {
    static const SurfaceClutterArchetypeAtlas sharedAtlas = buildSurfaceClutterArchetypeAtlas();
    return sharedAtlas;
}

} // namespace derivean::engine::surfaceClutter
