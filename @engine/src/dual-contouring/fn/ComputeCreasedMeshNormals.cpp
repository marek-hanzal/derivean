// Cohesive owner (259 lines): single-pass crease-angle vertex splitting and degenerate-triangle-safe smooth normal
// welding.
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
    const std::size_t inputTriangleCount = sharedTriangleIndices.size() / 3U;
    if (sharedVertexCount == 0U || inputTriangleCount == 0U) {
        return mesh;
    }

    const double clampedAngleDegrees = std::isfinite(creaseSplitAngleDegrees)
                                           ? std::clamp(creaseSplitAngleDegrees, 0.0, 180.0)
                                           : defaultCreaseNormalSplitAngleDegrees;
    const double cosineThreshold = std::cos(clampedAngleDegrees * (std::numbers::pi / 180.0));

    thread_local std::vector<glm::dvec3> areaWeightedFaceNormals;
    thread_local std::vector<glm::dvec3> unitFaceNormals;
    thread_local std::vector<std::uint8_t> faceHasValidNormal;
    thread_local std::vector<std::uint32_t> validTriangleCorners;
    thread_local std::vector<std::uint32_t> incidentCounts;
    thread_local std::vector<std::uint32_t> incidentOffsets;
    thread_local std::vector<IncidentTriangleCorner> flatIncidentCorners;
    thread_local std::vector<std::uint32_t> writeCursors;
    thread_local std::vector<std::uint8_t> visitedIncident;
    thread_local std::vector<std::size_t> componentQueue;
    thread_local std::vector<std::size_t> componentMembers;

    areaWeightedFaceNormals.clear();
    unitFaceNormals.clear();
    faceHasValidNormal.clear();
    validTriangleCorners.clear();
    incidentCounts.assign(sharedVertexCount, 0U);

    for (std::size_t inputTriangleIndex = 0U; inputTriangleIndex < inputTriangleCount; ++inputTriangleIndex) {
        const std::uint32_t vertexIndexZero = sharedTriangleIndices[inputTriangleIndex * 3U + 0U];
        const std::uint32_t vertexIndexOne = sharedTriangleIndices[inputTriangleIndex * 3U + 1U];
        const std::uint32_t vertexIndexTwo = sharedTriangleIndices[inputTriangleIndex * 3U + 2U];
        if (vertexIndexZero >= sharedVertexCount || vertexIndexOne >= sharedVertexCount ||
            vertexIndexTwo >= sharedVertexCount) {
            continue;
        }
        // Skip zero-area degenerate triangles whose corners collapse to identical float3 positions (e.g. when a flat
        // surface sits on an exact cell plane and two neighboring cells clamp to the same face point).
        const glm::vec3 positionZeroFloat{static_cast<float>(sharedVertexPositionsMeters[vertexIndexZero].x),
                                          static_cast<float>(sharedVertexPositionsMeters[vertexIndexZero].y),
                                          static_cast<float>(sharedVertexPositionsMeters[vertexIndexZero].z)};
        const glm::vec3 positionOneFloat{static_cast<float>(sharedVertexPositionsMeters[vertexIndexOne].x),
                                         static_cast<float>(sharedVertexPositionsMeters[vertexIndexOne].y),
                                         static_cast<float>(sharedVertexPositionsMeters[vertexIndexOne].z)};
        const glm::vec3 positionTwoFloat{static_cast<float>(sharedVertexPositionsMeters[vertexIndexTwo].x),
                                         static_cast<float>(sharedVertexPositionsMeters[vertexIndexTwo].y),
                                         static_cast<float>(sharedVertexPositionsMeters[vertexIndexTwo].z)};
        if (positionZeroFloat == positionOneFloat || positionOneFloat == positionTwoFloat ||
            positionTwoFloat == positionZeroFloat) {
            continue;
        }
        const glm::dvec3 crossProduct =
            glm::cross(sharedVertexPositionsMeters[vertexIndexOne] - sharedVertexPositionsMeters[vertexIndexZero],
                       sharedVertexPositionsMeters[vertexIndexTwo] - sharedVertexPositionsMeters[vertexIndexZero]);
        const double crossLengthSquared = glm::dot(crossProduct, crossProduct);
        const bool validNormal = std::isfinite(crossLengthSquared) && crossLengthSquared > 1.0e-30;
        areaWeightedFaceNormals.push_back(validNormal ? crossProduct : glm::dvec3{0.0, 0.0, 0.0});
        unitFaceNormals.push_back(validNormal ? (crossProduct / std::sqrt(crossLengthSquared))
                                              : glm::dvec3{0.0, 1.0, 0.0});
        faceHasValidNormal.push_back(validNormal ? 1U : 0U);
        validTriangleCorners.insert(validTriangleCorners.end(), {vertexIndexZero, vertexIndexOne, vertexIndexTwo});
        ++incidentCounts[vertexIndexZero];
        ++incidentCounts[vertexIndexOne];
        ++incidentCounts[vertexIndexTwo];
    }

    const std::size_t validTriangleCount = areaWeightedFaceNormals.size();
    if (validTriangleCount == 0U) {
        return mesh;
    }

    incidentOffsets.assign(sharedVertexCount + 1U, 0U);
    for (std::size_t vertexIndex = 0U; vertexIndex < sharedVertexCount; ++vertexIndex) {
        incidentOffsets[vertexIndex + 1U] = incidentOffsets[vertexIndex] + incidentCounts[vertexIndex];
    }
    flatIncidentCorners.resize(incidentOffsets.back());
    writeCursors = incidentOffsets;
    for (std::size_t validTriangleIndex = 0U; validTriangleIndex < validTriangleCount; ++validTriangleIndex) {
        const auto triangleIndexUnsigned = static_cast<std::uint32_t>(validTriangleIndex);
        for (std::uint8_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
            const std::uint32_t vertexIndex = validTriangleCorners[validTriangleIndex * 3U + cornerSlot];
            flatIncidentCorners[writeCursors[vertexIndex]++] =
                IncidentTriangleCorner{.triangleIndex = triangleIndexUnsigned, .cornerSlot = cornerSlot};
        }
    }

    mesh.vertices.reserve(sharedVertexCount);
    mesh.triangleIndices.assign(validTriangleCount * 3U, 0U);

    for (std::size_t sharedVertexIndex = 0U; sharedVertexIndex < sharedVertexCount; ++sharedVertexIndex) {
        const std::uint32_t incidentBegin = incidentOffsets[sharedVertexIndex];
        const std::size_t incidentCount = incidentOffsets[sharedVertexIndex + 1U] - incidentBegin;
        if (incidentCount == 0U) {
            continue;
        }
        const IncidentTriangleCorner* incidentCorners = flatIncidentCorners.data() + incidentBegin;

        // Fast path for smooth vertices where all incident faces are valid and agree within creaseSplitAngleDegrees.
        const std::uint32_t firstTriangleIndex = incidentCorners[0U].triangleIndex;
        if (faceHasValidNormal[firstTriangleIndex] != 0U) {
            const glm::dvec3 referenceNormal = unitFaceNormals[firstTriangleIndex];
            glm::dvec3 smoothNormal = areaWeightedFaceNormals[firstTriangleIndex];
            bool allSmoothAndValid = true;
            for (std::size_t index = 1U; index < incidentCount; ++index) {
                const std::uint32_t triangleIndex = incidentCorners[index].triangleIndex;
                if (faceHasValidNormal[triangleIndex] == 0U ||
                    glm::dot(referenceNormal, unitFaceNormals[triangleIndex]) < cosineThreshold) {
                    allSmoothAndValid = false;
                    break;
                }
                smoothNormal += areaWeightedFaceNormals[triangleIndex];
            }
            if (allSmoothAndValid) {
                const double lengthSquared = glm::dot(smoothNormal, smoothNormal);
                const glm::dvec3 unitNormal = (std::isfinite(lengthSquared) && lengthSquared > 1.0e-30)
                                                  ? (smoothNormal / std::sqrt(lengthSquared))
                                                  : referenceNormal;
                const auto emittedVertexIndex = static_cast<std::uint32_t>(mesh.vertices.size());
                mesh.vertices.push_back(buildOutputVertex(sharedVertexPositionsMeters[sharedVertexIndex], unitNormal));
                for (std::size_t index = 0U; index < incidentCount; ++index) {
                    const IncidentTriangleCorner& corner = incidentCorners[index];
                    mesh.triangleIndices[static_cast<std::size_t>(corner.triangleIndex) * 3U + corner.cornerSlot] =
                        emittedVertexIndex;
                }
                continue;
            }
        }

        visitedIncident.assign(incidentCount, 0U);
        bool hasEmittedClusterForVertex = false;
        std::uint32_t firstEmittedVertexIndex = 0U;

        for (std::size_t seedIndex = 0U; seedIndex < incidentCount; ++seedIndex) {
            if (visitedIncident[seedIndex] != 0U ||
                faceHasValidNormal[incidentCorners[seedIndex].triangleIndex] == 0U) {
                continue;
            }

            visitedIncident[seedIndex] = 1U;
            componentQueue.clear();
            componentMembers.clear();
            componentQueue.push_back(seedIndex);

            // Transitive < creaseSplitAngleDegrees chaining across adjacent faces is intentional so gently curved
            // smooth manifolds remain a single normal cluster while sharp creases above the threshold split cleanly.
            glm::dvec3 accumulatedNormal{0.0, 0.0, 0.0};
            std::size_t queueHeadIndex = 0U;
            while (queueHeadIndex < componentQueue.size()) {
                const std::size_t currentIncidentIndex = componentQueue[queueHeadIndex++];
                componentMembers.push_back(currentIncidentIndex);
                const std::uint32_t currentTriangleIndex = incidentCorners[currentIncidentIndex].triangleIndex;
                accumulatedNormal += areaWeightedFaceNormals[currentTriangleIndex];

                for (std::size_t candidateIndex = 0U; candidateIndex < incidentCount; ++candidateIndex) {
                    const std::uint32_t candidateTriangleIndex = incidentCorners[candidateIndex].triangleIndex;
                    if (visitedIncident[candidateIndex] == 0U && faceHasValidNormal[candidateTriangleIndex] != 0U &&
                        glm::dot(unitFaceNormals[currentTriangleIndex], unitFaceNormals[candidateTriangleIndex]) >=
                            cosineThreshold) {
                        visitedIncident[candidateIndex] = 1U;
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
        for (std::size_t incidentIndex = 0U; incidentIndex < incidentCount; ++incidentIndex) {
            if (visitedIncident[incidentIndex] != 0U) {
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
