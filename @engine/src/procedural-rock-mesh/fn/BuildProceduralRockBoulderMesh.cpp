#include "procedural-rock-mesh/fn/BuildProceduralRockBoulderMesh.hpp"

#include "procedural-rock-mesh/fn/InternalRockCleavagePlanes.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::proceduralRockMesh {
namespace {

[[nodiscard]] glm::vec2 computeTriplanarTextureCoordinates(glm::dvec3 positionMeters, glm::dvec3 unitNormal) noexcept {
    const double absoluteNormalX = std::abs(unitNormal.x);
    const double absoluteNormalY = std::abs(unitNormal.y);
    const double absoluteNormalZ = std::abs(unitNormal.z);
    if (absoluteNormalY >= absoluteNormalX && absoluteNormalY >= absoluteNormalZ) {
        return glm::vec2{static_cast<float>(positionMeters.x), static_cast<float>(positionMeters.z)};
    }
    if (absoluteNormalX >= absoluteNormalZ) {
        return glm::vec2{static_cast<float>(positionMeters.z), static_cast<float>(positionMeters.y)};
    }
    return glm::vec2{static_cast<float>(positionMeters.x), static_cast<float>(positionMeters.y)};
}

// Clips a convex polygon against a single half-space dot(unitNormal, point) <= offsetMeters (Sutherland-Hodgman 1974).
void clipPolygonByHalfSpace(const std::vector<glm::dvec3>& inputPolygon, const detail::CleavageHalfSpace& plane,
                            std::vector<glm::dvec3>& outputPolygon) {
    outputPolygon.clear();
    if (inputPolygon.size() < 3U) {
        return;
    }
    constexpr double planeToleranceMeters = 1.0e-7;
    const std::size_t vertexCount = inputPolygon.size();
    for (std::size_t index = 0U; index < vertexCount; ++index) {
        const glm::dvec3& currentPoint = inputPolygon[index];
        const glm::dvec3& nextPoint = inputPolygon[(index + 1U) % vertexCount];
        const double currentDistance = glm::dot(plane.unitNormal, currentPoint) - plane.offsetMeters;
        const double nextDistance = glm::dot(plane.unitNormal, nextPoint) - plane.offsetMeters;
        const bool currentInside = currentDistance <= planeToleranceMeters;
        const bool nextInside = nextDistance <= planeToleranceMeters;
        if (currentInside) {
            outputPolygon.push_back(currentPoint);
        }
        if (currentInside != nextInside) {
            const double denominator = currentDistance - nextDistance;
            const double fraction =
                std::abs(denominator) > 1.0e-12 ? std::clamp(currentDistance / denominator, 0.0, 1.0) : 0.5;
            outputPolygon.push_back(currentPoint + fraction * (nextPoint - currentPoint));
        }
    }
}

void centerAndNormalizeBoulderMesh(ProceduralRockMesh& mesh) noexcept {
    if (mesh.vertices.empty() || mesh.triangleIndices.size() < 3U) {
        return;
    }
    double sixTimesSignedVolume = 0.0;
    glm::dvec3 weightedCentroidAccumulator{0.0, 0.0, 0.0};
    const std::size_t triangleCount = mesh.triangleIndices.size() / 3U;
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const glm::dvec3 positionZero =
            glm::dvec3(mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 0U]].positionMeters);
        const glm::dvec3 positionOne =
            glm::dvec3(mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 1U]].positionMeters);
        const glm::dvec3 positionTwo =
            glm::dvec3(mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 2U]].positionMeters);
        const double signedTetrahedronTerm = glm::dot(positionZero, glm::cross(positionOne, positionTwo));
        sixTimesSignedVolume += signedTetrahedronTerm;
        weightedCentroidAccumulator += signedTetrahedronTerm * (positionZero + positionOne + positionTwo);
    }
    const double signedVolumeCubicMeters = sixTimesSignedVolume / 6.0;
    if (!(signedVolumeCubicMeters > 1.0e-12) || !std::isfinite(signedVolumeCubicMeters)) {
        return;
    }
    const glm::dvec3 volumeCentroidMeters = weightedCentroidAccumulator / (4.0 * sixTimesSignedVolume);
    const double equivalentSphereDiameterMeters = std::cbrt((6.0 * signedVolumeCubicMeters) / std::numbers::pi);
    const double inverseScaleFactor = 1.0 / equivalentSphereDiameterMeters;
    for (ProceduralRockVertex& vertex : mesh.vertices) {
        const glm::dvec3 normalizedPositionMeters =
            (glm::dvec3(vertex.positionMeters) - volumeCentroidMeters) * inverseScaleFactor;
        vertex.positionMeters =
            glm::vec3{static_cast<float>(normalizedPositionMeters.x), static_cast<float>(normalizedPositionMeters.y),
                      static_cast<float>(normalizedPositionMeters.z)};
        vertex.localTextureCoordinates *= static_cast<float>(inverseScaleFactor);
    }
}

} // namespace

ProceduralRockMesh buildProceduralRockBoulderMesh(std::uint32_t archetypeSeed) {
    constexpr double domainHalfExtentMeters = 1.0;
    constexpr double initialFaceQuadHalfSpanMeters = 4.0;
    const std::vector<detail::CleavageHalfSpace> planes =
        detail::buildSeededCleavagePlanes(archetypeSeed, domainHalfExtentMeters);

    ProceduralRockMesh boulderMesh{};
    std::vector<glm::dvec3> polygon;
    std::vector<glm::dvec3> clippedPolygon;

    for (std::size_t faceIndex = 0U; faceIndex < planes.size(); ++faceIndex) {
        const detail::CleavageHalfSpace& facePlane = planes[faceIndex];
        const glm::dvec3 referenceAxis =
            std::abs(facePlane.unitNormal.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
        const glm::dvec3 tangentAxisOne = glm::normalize(glm::cross(referenceAxis, facePlane.unitNormal));
        const glm::dvec3 tangentAxisTwo = glm::cross(facePlane.unitNormal, tangentAxisOne);
        const glm::dvec3 faceOrigin = facePlane.unitNormal * facePlane.offsetMeters;

        polygon = {
            faceOrigin - tangentAxisOne * initialFaceQuadHalfSpanMeters -
                tangentAxisTwo * initialFaceQuadHalfSpanMeters,
            faceOrigin + tangentAxisOne * initialFaceQuadHalfSpanMeters -
                tangentAxisTwo * initialFaceQuadHalfSpanMeters,
            faceOrigin + tangentAxisOne * initialFaceQuadHalfSpanMeters +
                tangentAxisTwo * initialFaceQuadHalfSpanMeters,
            faceOrigin - tangentAxisOne * initialFaceQuadHalfSpanMeters +
                tangentAxisTwo * initialFaceQuadHalfSpanMeters,
        };

        for (std::size_t clipIndex = 0U; clipIndex < planes.size(); ++clipIndex) {
            if (clipIndex == faceIndex) {
                continue;
            }
            clipPolygonByHalfSpace(polygon, planes[clipIndex], clippedPolygon);
            polygon.swap(clippedPolygon);
            if (polygon.size() < 3U) {
                break;
            }
        }
        if (polygon.size() < 3U) {
            continue;
        }

        // Deduplicate near-coincident clipped corners before emitting fan triangles.
        clippedPolygon.clear();
        for (const glm::dvec3& corner : polygon) {
            if (clippedPolygon.empty() || glm::length(corner - clippedPolygon.back()) > 1.0e-5) {
                clippedPolygon.push_back(corner);
            }
        }
        if (clippedPolygon.size() >= 3U && glm::length(clippedPolygon.front() - clippedPolygon.back()) <= 1.0e-5) {
            clippedPolygon.pop_back();
        }
        if (clippedPolygon.size() < 3U) {
            continue;
        }

        const auto baseVertexIndex = static_cast<std::uint32_t>(boulderMesh.vertices.size());
        const glm::vec3 facetNormalFloat{static_cast<float>(facePlane.unitNormal.x),
                                         static_cast<float>(facePlane.unitNormal.y),
                                         static_cast<float>(facePlane.unitNormal.z)};
        for (const glm::dvec3& corner : clippedPolygon) {
            boulderMesh.vertices.push_back(ProceduralRockVertex{
                .positionMeters =
                    glm::vec3{static_cast<float>(corner.x), static_cast<float>(corner.y), static_cast<float>(corner.z)},
                .unitNormal = facetNormalFloat,
                .localTextureCoordinates = computeTriplanarTextureCoordinates(corner, facePlane.unitNormal),
            });
        }
        for (std::size_t fanIndex = 1U; fanIndex + 1U < clippedPolygon.size(); ++fanIndex) {
            boulderMesh.triangleIndices.push_back(baseVertexIndex);
            boulderMesh.triangleIndices.push_back(baseVertexIndex + static_cast<std::uint32_t>(fanIndex));
            boulderMesh.triangleIndices.push_back(baseVertexIndex + static_cast<std::uint32_t>(fanIndex + 1U));
        }
    }

    centerAndNormalizeBoulderMesh(boulderMesh);
    return boulderMesh;
}

} // namespace derivean::engine::proceduralRockMesh
