#include "dual-contouring/fn/BuildProceduralRockBoulderMesh.hpp"

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"
#include "dual-contouring/fn/InternalRockCleavagePlanes.hpp"
#include "dual-contouring/fn/SampleHermiteScalarField.hpp"
#include "dual-contouring/schema/DualContouringGridSpecification.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::engine::dualContouring {
namespace {

void centerAndNormalizeBoulderMesh(DualContouringMesh& mesh) noexcept {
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

    for (DualContouringVertex& vertex : mesh.vertices) {
        const glm::dvec3 normalizedPositionMeters =
            (glm::dvec3(vertex.positionMeters) - volumeCentroidMeters) * inverseScaleFactor;
        vertex.positionMeters =
            glm::vec3{static_cast<float>(normalizedPositionMeters.x), static_cast<float>(normalizedPositionMeters.y),
                      static_cast<float>(normalizedPositionMeters.z)};
        vertex.localTextureCoordinates *= static_cast<float>(inverseScaleFactor);
    }
}

} // namespace

DualContouringMesh buildProceduralRockBoulderMesh(std::uint32_t archetypeSeed, std::uint32_t gridResolution) {
    const std::uint32_t clampedResolution = std::max(gridResolution, 6U);
    constexpr double domainHalfExtentMeters = 1.0;
    const double cellSpacingMeters = (2.0 * domainHalfExtentMeters) / static_cast<double>(clampedResolution);
    const double safeHalfExtentMeters = domainHalfExtentMeters - 1.35 * cellSpacingMeters;

    const std::vector<detail::CleavageHalfSpace> planes =
        detail::buildSeededCleavagePlanes(archetypeSeed, safeHalfExtentMeters);

    const DualContouringGridSpecification specification{
        .originMeters = glm::dvec3{-domainHalfExtentMeters, -domainHalfExtentMeters, -domainHalfExtentMeters},
        .cellSpacingMeters = cellSpacingMeters,
        .cellCountX = clampedResolution,
        .cellCountY = clampedResolution,
        .cellCountZ = clampedResolution,
        .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
        .clampVerticesToCells = true,
    };

    const auto evaluateCleavageSignedDistance = [&](glm::dvec3 queryPointMeters) {
        double maximumPlaneDistanceMeters = -std::numeric_limits<double>::infinity();
        for (const detail::CleavageHalfSpace& plane : planes) {
            const double signedDistanceMeters = glm::dot(plane.unitNormal, queryPointMeters) - plane.offsetMeters;
            maximumPlaneDistanceMeters = std::max(maximumPlaneDistanceMeters, signedDistanceMeters);
        }
        return maximumPlaneDistanceMeters;
    };

    const auto evaluateActivePlaneNormal = [&](glm::dvec3 queryPointMeters) {
        std::size_t activePlaneIndex = 0U;
        double maximumPlaneDistanceMeters = -std::numeric_limits<double>::infinity();
        for (std::size_t planeIndex = 0U; planeIndex < planes.size(); ++planeIndex) {
            const double signedDistanceMeters =
                glm::dot(planes[planeIndex].unitNormal, queryPointMeters) - planes[planeIndex].offsetMeters;
            if (signedDistanceMeters > maximumPlaneDistanceMeters) {
                maximumPlaneDistanceMeters = signedDistanceMeters;
                activePlaneIndex = planeIndex;
            }
        }
        return planes[activePlaneIndex].unitNormal;
    };

    const HermiteSampledGrid sampledGrid =
        sampleHermiteScalarField(specification, evaluateCleavageSignedDistance, evaluateActivePlaneNormal);
    DualContouringMesh boulderMesh = extractDualContouringMesh(sampledGrid);
    centerAndNormalizeBoulderMesh(boulderMesh);
    return boulderMesh;
}

} // namespace derivean::engine::dualContouring
