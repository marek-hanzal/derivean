#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"

#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <utility>
#include <vector>

namespace derivean::engine::horizonEnvelopePyramid {

CurvedHorizonRingMesh buildCurvedHorizonRingMesh(const HorizonEnvelopePyramid& pyramid,
                                                 double innerSquareHalfExtentMeters, double outerSquareHalfExtentMeters,
                                                 std::uint32_t innerEdgeSubdivisions, std::uint32_t radialRingCount,
                                                 std::span<const double> innerBoundaryElevationsMeters,
                                                 std::span<const double> outerBoundaryElevationsMeters) {
    CurvedHorizonRingMesh ringMesh{};
    if (pyramid.levels.empty() || innerEdgeSubdivisions == 0U || radialRingCount == 0U ||
        !(innerSquareHalfExtentMeters > 0.0) || !(outerSquareHalfExtentMeters > innerSquareHalfExtentMeters)) {
        return ringMesh;
    }

    const std::uint32_t perimeterVertexCount = 4U * innerEdgeSubdivisions;
    const std::uint32_t totalRings = radialRingCount + 1U;
    const std::size_t totalVertices =
        static_cast<std::size_t>(totalRings) * static_cast<std::size_t>(perimeterVertexCount);
    const bool hasPinnedInnerBoundary = innerBoundaryElevationsMeters.size() == perimeterVertexCount;
    const bool hasPinnedOuterBoundary = outerBoundaryElevationsMeters.size() == perimeterVertexCount;

    ringMesh.vertexPositionsMeters.resize(totalVertices);
    ringMesh.uncurvedEnvelopeElevationsMeters.resize(totalVertices);
    ringMesh.innerBoundaryVertexCount = perimeterVertexCount;

    const double centerEast = pyramid.specification.centerOriginEastMeters;
    const double centerSouth = pyramid.specification.centerOriginSouthMeters;
    const double planetRadiusMeters = pyramid.specification.planetRadiusMeters;

    for (std::uint32_t ringIndex = 0U; ringIndex < totalRings; ++ringIndex) {
        const double ringFraction = static_cast<double>(ringIndex) / static_cast<double>(radialRingCount);
        const double ringHalfExtentMeters =
            innerSquareHalfExtentMeters *
            std::pow(outerSquareHalfExtentMeters / innerSquareHalfExtentMeters, ringFraction);

        for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterVertexCount; ++perimeterIndex) {
            const glm::dvec2 pointPlanform = evaluateHorizonSquarePerimeterPoint(
                centerEast, centerSouth, ringHalfExtentMeters, perimeterIndex, innerEdgeSubdivisions);
            const double offsetEastMeters = pointPlanform.x - centerEast;
            const double offsetSouthMeters = pointPlanform.y - centerSouth;
            const double radialDistanceMeters = std::hypot(offsetEastMeters, offsetSouthMeters);
            const double uncurvedElevationMeters =
                (ringIndex == 0U && hasPinnedInnerBoundary)
                    ? innerBoundaryElevationsMeters[perimeterIndex]
                    : ((ringIndex == radialRingCount && hasPinnedOuterBoundary)
                           ? outerBoundaryElevationsMeters[perimeterIndex]
                           : sampleRidgePreservingElevationMeters(pyramid, pointPlanform.x, pointPlanform.y,
                                                                  radialDistanceMeters));

            // Project onto the curved planet via the exact chart-origin gnomonic mapping shared with
            // VolumetricTerrain.vert.slang, BreaklineMeshlet.vert.slang, and SurfaceHeightfieldVertex.slang.
            const glm::dvec3 projectedPointMeters = projectChartPointGnomonicSphereMeters(
                pointPlanform.x, uncurvedElevationMeters, pointPlanform.y, planetRadiusMeters);
            const std::size_t vertexIndex =
                static_cast<std::size_t>(ringIndex) * static_cast<std::size_t>(perimeterVertexCount) + perimeterIndex;
            ringMesh.uncurvedEnvelopeElevationsMeters[vertexIndex] = static_cast<float>(uncurvedElevationMeters);
            ringMesh.vertexPositionsMeters[vertexIndex] =
                glm::vec3{static_cast<float>(projectedPointMeters.x), static_cast<float>(projectedPointMeters.y),
                          static_cast<float>(projectedPointMeters.z)};
        }
    }

    ringMesh.triangleIndices.reserve(static_cast<std::size_t>(radialRingCount) *
                                     static_cast<std::size_t>(perimeterVertexCount) * 6U);
    std::vector<glm::dvec3> normalAccumulators(totalVertices, glm::dvec3{0.0, 0.0, 0.0});

    for (std::uint32_t ringIndex = 0U; ringIndex < radialRingCount; ++ringIndex) {
        const std::uint32_t innerBase = ringIndex * perimeterVertexCount;
        const std::uint32_t outerBase = (ringIndex + 1U) * perimeterVertexCount;
        for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterVertexCount; ++perimeterIndex) {
            const std::uint32_t nextPerimeter = (perimeterIndex + 1U) % perimeterVertexCount;
            const std::uint32_t innerCurrent = innerBase + perimeterIndex;
            const std::uint32_t innerNext = innerBase + nextPerimeter;
            const std::uint32_t outerCurrent = outerBase + perimeterIndex;
            const std::uint32_t outerNext = outerBase + nextPerimeter;

            const auto appendOrientedTriangle = [&](std::uint32_t vertexZero, std::uint32_t vertexOne,
                                                    std::uint32_t vertexTwo) {
                const glm::dvec3 positionZero = glm::dvec3(ringMesh.vertexPositionsMeters[vertexZero]);
                const glm::dvec3 positionOne = glm::dvec3(ringMesh.vertexPositionsMeters[vertexOne]);
                const glm::dvec3 positionTwo = glm::dvec3(ringMesh.vertexPositionsMeters[vertexTwo]);
                glm::dvec3 faceNormal = glm::cross(positionOne - positionZero, positionTwo - positionZero);
                const glm::dvec3 centroidMeters = (positionZero + positionOne + positionTwo) / 3.0;
                const glm::dvec3 localRadialOutward = glm::normalize(
                    glm::dvec3{centroidMeters.x, centroidMeters.y + planetRadiusMeters, centroidMeters.z});
                if (glm::dot(faceNormal, localRadialOutward) < 0.0) {
                    std::swap(vertexOne, vertexTwo);
                    faceNormal = -faceNormal;
                }
                ringMesh.triangleIndices.push_back(vertexZero);
                ringMesh.triangleIndices.push_back(vertexOne);
                ringMesh.triangleIndices.push_back(vertexTwo);
                normalAccumulators[vertexZero] += faceNormal;
                normalAccumulators[vertexOne] += faceNormal;
                normalAccumulators[vertexTwo] += faceNormal;
            };

            appendOrientedTriangle(innerCurrent, outerCurrent, outerNext);
            appendOrientedTriangle(innerCurrent, outerNext, innerNext);
        }
    }

    ringMesh.vertexNormalsUnit.resize(totalVertices);
    for (std::size_t vertexIndex = 0U; vertexIndex < totalVertices; ++vertexIndex) {
        const double normalLength = glm::length(normalAccumulators[vertexIndex]);
        ringMesh.vertexNormalsUnit[vertexIndex] = normalLength > 1.0e-12
                                                      ? glm::vec3(normalAccumulators[vertexIndex] / normalLength)
                                                      : glm::vec3{0.0f, 1.0f, 0.0f};
    }

    return ringMesh;
}

} // namespace derivean::engine::horizonEnvelopePyramid
