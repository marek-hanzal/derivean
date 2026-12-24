#include "dual-contouring/fn/ComputeCreasedMeshNormals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <numbers>

namespace derivean::engine::dualContouring {
namespace {

struct IncidentTriangleCorner {
    std::uint32_t triangleIndex = 0U;
    std::uint8_t cornerSlot = 0U;
};

[[nodiscard]] glm::vec2 computeDeterministicTriplanarCoordinates(glm::dvec3 positionMeters,
                                                                 glm::dvec3 unitNormal) noexcept {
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

[[nodiscard]] DualContouringVertex buildOutputVertex(glm::dvec3 positionMeters, glm::dvec3 unitNormal) noexcept {
    return DualContouringVertex{
        .positionMeters = glm::vec3{static_cast<float>(positionMeters.x), static_cast<float>(positionMeters.y),
                                    static_cast<float>(positionMeters.z)},
        .unitNormal = glm::vec3{static_cast<float>(unitNormal.x), static_cast<float>(unitNormal.y),
                                static_cast<float>(unitNormal.z)},
        .localTextureCoordinates = computeDeterministicTriplanarCoordinates(positionMeters, unitNormal),
    };
}

} // namespace

DualContouringMesh computeCreasedMeshNormals(const std::vector<glm::dvec3>& sharedVertexPositionsMeters,
                                             const std::vector<std::uint32_t>& sharedTriangleIndices,
                                             double creaseSplitAngleDegrees) {
    DualContouringMesh mesh{};
    mesh.dualCellVertexCount = static_cast<std::uint32_t>(sharedVertexPositionsMeters.size());

    const std::size_t sharedVertexCount = sharedVertexPositionsMeters.size();
    const std::size_t triangleCount = sharedTriangleIndices.size() / 3U;
    if (sharedVertexCount == 0U || triangleCount == 0U) {
        return mesh;
    }

    const double clampedAngleDegrees = std::isfinite(creaseSplitAngleDegrees)
                                           ? std::clamp(creaseSplitAngleDegrees, 0.0, 180.0)
                                           : defaultCreaseNormalSplitAngleDegrees;
    const double cosineThreshold = std::cos(clampedAngleDegrees * (std::numbers::pi / 180.0));

    std::vector<glm::dvec3> areaWeightedFaceNormals(triangleCount, glm::dvec3{0.0, 0.0, 0.0});
    std::vector<glm::dvec3> unitFaceNormals(triangleCount, glm::dvec3{0.0, 1.0, 0.0});
    std::vector<bool> faceHasValidNormal(triangleCount, false);
    std::vector<std::vector<IncidentTriangleCorner>> incidentCornersPerVertex(sharedVertexCount);

    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const std::uint32_t vertexIndexZero = sharedTriangleIndices[triangleIndex * 3U + 0U];
        const std::uint32_t vertexIndexOne = sharedTriangleIndices[triangleIndex * 3U + 1U];
        const std::uint32_t vertexIndexTwo = sharedTriangleIndices[triangleIndex * 3U + 2U];
        if (vertexIndexZero >= sharedVertexCount || vertexIndexOne >= sharedVertexCount ||
            vertexIndexTwo >= sharedVertexCount) {
            continue;
        }

        const glm::dvec3 positionZero = sharedVertexPositionsMeters[vertexIndexZero];
        const glm::dvec3 positionOne = sharedVertexPositionsMeters[vertexIndexOne];
        const glm::dvec3 positionTwo = sharedVertexPositionsMeters[vertexIndexTwo];
        const glm::dvec3 crossProduct = glm::cross(positionOne - positionZero, positionTwo - positionZero);
        const double crossLengthSquared = glm::dot(crossProduct, crossProduct);
        if (std::isfinite(crossLengthSquared) && crossLengthSquared > 1.0e-30) {
            areaWeightedFaceNormals[triangleIndex] = crossProduct;
            unitFaceNormals[triangleIndex] = crossProduct / std::sqrt(crossLengthSquared);
            faceHasValidNormal[triangleIndex] = true;
        }

        const auto triangleIndexValue = static_cast<std::uint32_t>(triangleIndex);
        incidentCornersPerVertex[vertexIndexZero].push_back(
            IncidentTriangleCorner{.triangleIndex = triangleIndexValue, .cornerSlot = 0U});
        incidentCornersPerVertex[vertexIndexOne].push_back(
            IncidentTriangleCorner{.triangleIndex = triangleIndexValue, .cornerSlot = 1U});
        incidentCornersPerVertex[vertexIndexTwo].push_back(
            IncidentTriangleCorner{.triangleIndex = triangleIndexValue, .cornerSlot = 2U});
    }

    mesh.vertices.reserve(sharedVertexCount);
    mesh.triangleIndices.assign(triangleCount * 3U, 0U);

    std::vector<bool> visitedIncident;
    std::vector<std::size_t> componentQueue;
    std::vector<std::size_t> componentMembers;

    for (std::size_t sharedVertexIndex = 0U; sharedVertexIndex < sharedVertexCount; ++sharedVertexIndex) {
        const auto& incidentCorners = incidentCornersPerVertex[sharedVertexIndex];
        if (incidentCorners.empty()) {
            continue;
        }

        visitedIncident.assign(incidentCorners.size(), false);
        bool hasEmittedClusterForVertex = false;
        std::uint32_t firstEmittedVertexIndex = 0U;

        for (std::size_t seedIndex = 0U; seedIndex < incidentCorners.size(); ++seedIndex) {
            if (visitedIncident[seedIndex] || !faceHasValidNormal[incidentCorners[seedIndex].triangleIndex]) {
                continue;
            }

            visitedIncident[seedIndex] = true;
            componentQueue.clear();
            componentMembers.clear();
            componentQueue.push_back(seedIndex);

            glm::dvec3 accumulatedNormal{0.0, 0.0, 0.0};
            std::size_t queueHeadIndex = 0U;
            while (queueHeadIndex < componentQueue.size()) {
                const std::size_t currentIncidentIndex = componentQueue[queueHeadIndex++];
                componentMembers.push_back(currentIncidentIndex);
                const std::uint32_t currentTriangleIndex = incidentCorners[currentIncidentIndex].triangleIndex;
                accumulatedNormal += areaWeightedFaceNormals[currentTriangleIndex];

                for (std::size_t candidateIndex = 0U; candidateIndex < incidentCorners.size(); ++candidateIndex) {
                    if (visitedIncident[candidateIndex]) {
                        continue;
                    }
                    const std::uint32_t candidateTriangleIndex = incidentCorners[candidateIndex].triangleIndex;
                    if (!faceHasValidNormal[candidateTriangleIndex]) {
                        continue;
                    }
                    if (glm::dot(unitFaceNormals[currentTriangleIndex], unitFaceNormals[candidateTriangleIndex]) >=
                        cosineThreshold) {
                        visitedIncident[candidateIndex] = true;
                        componentQueue.push_back(candidateIndex);
                    }
                }
            }

            const double accumulatedLengthSquared = glm::dot(accumulatedNormal, accumulatedNormal);
            const glm::dvec3 clusterUnitNormal =
                (std::isfinite(accumulatedLengthSquared) && accumulatedLengthSquared > 1.0e-30)
                    ? (accumulatedNormal / std::sqrt(accumulatedLengthSquared))
                    : unitFaceNormals[incidentCorners[seedIndex].triangleIndex];

            const auto emittedVertexIndex = static_cast<std::uint32_t>(mesh.vertices.size());
            mesh.vertices.push_back(
                buildOutputVertex(sharedVertexPositionsMeters[sharedVertexIndex], clusterUnitNormal));
            if (!hasEmittedClusterForVertex) {
                hasEmittedClusterForVertex = true;
                firstEmittedVertexIndex = emittedVertexIndex;
            }

            for (const std::size_t memberIndex : componentMembers) {
                const IncidentTriangleCorner& memberCorner = incidentCorners[memberIndex];
                mesh.triangleIndices[static_cast<std::size_t>(memberCorner.triangleIndex) * 3U +
                                     memberCorner.cornerSlot] = emittedVertexIndex;
            }
        }

        // Assign any degenerate zero-area incident triangles cleanly without bridging sharp crease clusters.
        for (std::size_t incidentIndex = 0U; incidentIndex < incidentCorners.size(); ++incidentIndex) {
            if (visitedIncident[incidentIndex]) {
                continue;
            }
            if (!hasEmittedClusterForVertex) {
                hasEmittedClusterForVertex = true;
                firstEmittedVertexIndex = static_cast<std::uint32_t>(mesh.vertices.size());
                mesh.vertices.push_back(
                    buildOutputVertex(sharedVertexPositionsMeters[sharedVertexIndex], glm::dvec3{0.0, 1.0, 0.0}));
            }
            const IncidentTriangleCorner& corner = incidentCorners[incidentIndex];
            mesh.triangleIndices[static_cast<std::size_t>(corner.triangleIndex) * 3U + corner.cornerSlot] =
                firstEmittedVertexIndex;
        }
    }

    return mesh;
}

} // namespace derivean::engine::dualContouring
