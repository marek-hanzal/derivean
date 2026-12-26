// Cohesive dual-contouring solver, creased-normal, saddle-resolution, manifold-geometry, boulder-determinism, and
// watertight 2D/3D ghost-apron brick-stitching regression suite (1150 lines).
#include "dual-contouring/DualContouringTests.hpp"

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/fn/BuildProceduralRockBoulderMesh.hpp"
#include "dual-contouring/fn/ComputeCreasedMeshNormals.hpp"
#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"
#include "dual-contouring/fn/SampleHermiteScalarField.hpp"
#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"
#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/DualContouringMesh.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/mat3x3.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <map>
#include <numbers>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::dualContouring;

struct WeldedManifoldMetrics {
    bool isClosedTwoManifold = false;
    std::size_t sharedVertexCount = 0U;
    std::size_t undirectedEdgeCount = 0U;
    std::size_t triangleCount = 0U;
    std::int64_t eulerCharacteristic = 0;
    double signedVolumeCubicMeters = 0.0;
    glm::dvec3 volumeCentroidMeters{};
    double minimumAdjacentFaceDot = 1.0;
};

[[nodiscard]] std::tuple<std::uint32_t, std::uint32_t, std::uint32_t> encodePositionKey(
    glm::vec3 positionMeters) noexcept {
    const auto encodeFloat = [](float value) noexcept {
        return value == 0.0f ? 0U : std::bit_cast<std::uint32_t>(value);
    };
    return {encodeFloat(positionMeters.x), encodeFloat(positionMeters.y), encodeFloat(positionMeters.z)};
}

[[nodiscard]] bool verifyFiniteUnitNormals(const DualContouringMesh& mesh) noexcept {
    for (const DualContouringVertex& vertex : mesh.vertices) {
        if (!std::isfinite(vertex.positionMeters.x) || !std::isfinite(vertex.positionMeters.y) ||
            !std::isfinite(vertex.positionMeters.z) || !std::isfinite(vertex.unitNormal.x) ||
            !std::isfinite(vertex.unitNormal.y) || !std::isfinite(vertex.unitNormal.z) ||
            !std::isfinite(vertex.localTextureCoordinates.x) || !std::isfinite(vertex.localTextureCoordinates.y)) {
            return false;
        }
        if (std::abs(glm::length(vertex.unitNormal) - 1.0f) > 1.0e-4f) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] double computeDistancePointToSegmentMeters(glm::dvec3 pointMeters, glm::dvec3 segmentStartMeters,
                                                         glm::dvec3 segmentEndMeters) noexcept {
    const glm::dvec3 segmentVector = segmentEndMeters - segmentStartMeters;
    const double segmentLengthSquared = glm::dot(segmentVector, segmentVector);
    if (segmentLengthSquared <= 1.0e-24) {
        return glm::length(pointMeters - segmentStartMeters);
    }
    const double projectionFraction =
        std::clamp(glm::dot(pointMeters - segmentStartMeters, segmentVector) / segmentLengthSquared, 0.0, 1.0);
    return glm::length(pointMeters - (segmentStartMeters + projectionFraction * segmentVector));
}

[[nodiscard]] WeldedManifoldMetrics analyzeWeldedManifold(const DualContouringMesh& mesh) {
    WeldedManifoldMetrics metrics{};
    const std::size_t triangleCount = mesh.triangleIndices.size() / 3U;
    metrics.triangleCount = triangleCount;
    if (mesh.vertices.empty() || triangleCount == 0U || mesh.triangleIndices.size() % 3U != 0U) {
        return metrics;
    }

    std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint32_t>, std::uint32_t> positionToWeldedIndex;
    std::vector<std::uint32_t> vertexToWeldedIndex(mesh.vertices.size(), 0U);
    for (std::size_t vertexIndex = 0U; vertexIndex < mesh.vertices.size(); ++vertexIndex) {
        const auto key = encodePositionKey(mesh.vertices[vertexIndex].positionMeters);
        const auto [iterator, inserted] =
            positionToWeldedIndex.emplace(key, static_cast<std::uint32_t>(positionToWeldedIndex.size()));
        vertexToWeldedIndex[vertexIndex] = iterator->second;
    }
    metrics.sharedVertexCount = positionToWeldedIndex.size();

    std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> directedEdgeCounts;
    std::map<std::pair<std::uint32_t, std::uint32_t>, std::vector<glm::dvec3>> undirectedEdgeFaceNormals;
    double sixTimesSignedVolume = 0.0;
    glm::dvec3 weightedCentroidAccumulator{};

    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const std::uint32_t rawZero = mesh.triangleIndices[triangleIndex * 3U + 0U];
        const std::uint32_t rawOne = mesh.triangleIndices[triangleIndex * 3U + 1U];
        const std::uint32_t rawTwo = mesh.triangleIndices[triangleIndex * 3U + 2U];
        if (rawZero >= mesh.vertices.size() || rawOne >= mesh.vertices.size() || rawTwo >= mesh.vertices.size()) {
            return metrics;
        }

        const glm::dvec3 positionZero = glm::dvec3(mesh.vertices[rawZero].positionMeters);
        const glm::dvec3 positionOne = glm::dvec3(mesh.vertices[rawOne].positionMeters);
        const glm::dvec3 positionTwo = glm::dvec3(mesh.vertices[rawTwo].positionMeters);
        const double signedTetrahedronTerm = glm::dot(positionZero, glm::cross(positionOne, positionTwo));
        sixTimesSignedVolume += signedTetrahedronTerm;
        weightedCentroidAccumulator += signedTetrahedronTerm * (positionZero + positionOne + positionTwo);

        const glm::dvec3 crossProduct = glm::cross(positionOne - positionZero, positionTwo - positionZero);
        const double crossLength = glm::length(crossProduct);
        const bool hasUnitFaceNormal = crossLength > 1.0e-12;
        const glm::dvec3 unitFaceNormal = hasUnitFaceNormal ? (crossProduct / crossLength) : glm::dvec3{0.0, 1.0, 0.0};

        const std::array<std::uint32_t, 3> weldedCorners{
            vertexToWeldedIndex[rawZero],
            vertexToWeldedIndex[rawOne],
            vertexToWeldedIndex[rawTwo],
        };
        for (std::size_t edgeSlot = 0U; edgeSlot < 3U; ++edgeSlot) {
            const std::uint32_t startVertex = weldedCorners[edgeSlot];
            const std::uint32_t endVertex = weldedCorners[(edgeSlot + 1U) % 3U];
            if (startVertex == endVertex) {
                return metrics;
            }
            ++directedEdgeCounts[{startVertex, endVertex}];
            if (hasUnitFaceNormal) {
                const auto canonicalEdge =
                    startVertex < endVertex ? std::pair{startVertex, endVertex} : std::pair{endVertex, startVertex};
                undirectedEdgeFaceNormals[canonicalEdge].push_back(unitFaceNormal);
            }
        }
    }

    metrics.signedVolumeCubicMeters = sixTimesSignedVolume / 6.0;
    if (std::abs(sixTimesSignedVolume) > 1.0e-12) {
        metrics.volumeCentroidMeters = weightedCentroidAccumulator / (4.0 * sixTimesSignedVolume);
    }

    bool allEdgesMatchedOppositePairs = !directedEdgeCounts.empty();
    for (const auto& [directedEdge, count] : directedEdgeCounts) {
        if (count != 1U) {
            allEdgesMatchedOppositePairs = false;
            break;
        }
        const auto reverseIterator = directedEdgeCounts.find({directedEdge.second, directedEdge.first});
        if (reverseIterator == directedEdgeCounts.end() || reverseIterator->second != 1U) {
            allEdgesMatchedOppositePairs = false;
            break;
        }
    }

    metrics.undirectedEdgeCount = directedEdgeCounts.size() / 2U;
    metrics.eulerCharacteristic = static_cast<std::int64_t>(metrics.sharedVertexCount) -
                                  static_cast<std::int64_t>(metrics.undirectedEdgeCount) +
                                  static_cast<std::int64_t>(metrics.triangleCount);
    metrics.isClosedTwoManifold = allEdgesMatchedOppositePairs && (directedEdgeCounts.size() % 2U == 0U);

    for (const auto& [edgeKey, incidentNormals] : undirectedEdgeFaceNormals) {
        if (incidentNormals.size() == 2U) {
            metrics.minimumAdjacentFaceDot =
                std::min(metrics.minimumAdjacentFaceDot, glm::dot(incidentNormals[0], incidentNormals[1]));
        }
    }

    return metrics;
}

[[nodiscard]] bool checkAnalyticalQuadricSolver() {
    // Rank 0: empty quadric returns exact cell center with zero residual.
    const glm::dvec3 cellMinimum{1.0, 2.0, 3.0};
    const glm::dvec3 cellMaximum{1.5, 2.5, 3.5};
    const QuadricErrorFunction emptyQuadric = initializeQuadricErrorFunction(0.5 * (cellMinimum + cellMaximum));
    const QuadricSolution rankZero = solveQuadricErrorFunction(emptyQuadric, cellMinimum, cellMaximum);
    if (rankZero.effectiveRank != 0U || rankZero.clampedToCellBounds || rankZero.residualErrorSquareMeters != 0.0 ||
        glm::length(rankZero.positionMeters - glm::dvec3{1.25, 2.25, 3.25}) > 1.0e-14) {
        std::printf("[dual-contouring] FAIL rank 0 solver\n");
        return false;
    }

    // Rank 1: single tilted plane with residual < 1e-14.
    const glm::dvec3 planeNormal = glm::normalize(glm::dvec3{1.0, 2.0, -1.5});
    const glm::dvec3 planeAnchor{1.22, 2.31, 3.18};
    const glm::dvec3 tangentOne = glm::normalize(glm::cross(planeNormal, glm::dvec3{0.0, 0.0, 1.0}));
    const glm::dvec3 tangentTwo = glm::cross(planeNormal, tangentOne);
    QuadricErrorFunction rankOneQuadric = initializeQuadricErrorFunction(0.5 * (cellMinimum + cellMaximum));
    accumulateQuadricPlane(rankOneQuadric, planeAnchor + 0.05 * tangentOne, planeNormal);
    accumulateQuadricPlane(rankOneQuadric, planeAnchor - 0.04 * tangentOne + 0.06 * tangentTwo, planeNormal);
    accumulateQuadricPlane(rankOneQuadric, planeAnchor - 0.03 * tangentTwo, planeNormal);
    const QuadricSolution rankOne = solveQuadricErrorFunction(rankOneQuadric, cellMinimum, cellMaximum);
    const double distanceToPlane = std::abs(glm::dot(planeNormal, rankOne.positionMeters - planeAnchor));
    if (rankOne.effectiveRank != 1U || rankOne.clampedToCellBounds || rankOne.residualErrorSquareMeters >= 1.0e-14 ||
        distanceToPlane >= 1.0e-12) {
        std::printf("[dual-contouring] FAIL rank 1 solver rank=%u residual=%.3e distance=%.3e\n", rankOne.effectiveRank,
                    rankOne.residualErrorSquareMeters, distanceToPlane);
        return false;
    }

    // Rank 2: sharp two-plane ridge line inside cell, distance < 1e-12 to both planes.
    const glm::dvec3 ridgePoint{1.30, 2.20, 3.28};
    const glm::dvec3 firstPlaneNormal = glm::normalize(glm::dvec3{1.0, 0.7, -0.2});
    const glm::dvec3 secondPlaneNormal = glm::normalize(glm::dvec3{-0.4, 0.9, 0.5});
    const glm::dvec3 ridgeDirection = glm::normalize(glm::cross(firstPlaneNormal, secondPlaneNormal));
    const glm::dvec3 firstPlaneTangent = glm::normalize(glm::cross(firstPlaneNormal, ridgeDirection));
    const glm::dvec3 secondPlaneTangent = glm::normalize(glm::cross(secondPlaneNormal, ridgeDirection));
    QuadricErrorFunction rankTwoQuadric = initializeQuadricErrorFunction(0.5 * (cellMinimum + cellMaximum));
    accumulateQuadricPlane(rankTwoQuadric, ridgePoint + 0.08 * firstPlaneTangent + 0.03 * ridgeDirection,
                           firstPlaneNormal);
    accumulateQuadricPlane(rankTwoQuadric, ridgePoint + 0.05 * firstPlaneTangent - 0.04 * ridgeDirection,
                           firstPlaneNormal);
    accumulateQuadricPlane(rankTwoQuadric, ridgePoint + 0.07 * secondPlaneTangent + 0.02 * ridgeDirection,
                           secondPlaneNormal);
    accumulateQuadricPlane(rankTwoQuadric, ridgePoint + 0.06 * secondPlaneTangent - 0.05 * ridgeDirection,
                           secondPlaneNormal);
    const QuadricSolution rankTwo = solveQuadricErrorFunction(rankTwoQuadric, cellMinimum, cellMaximum);
    const double ridgePlaneDistanceOne = std::abs(glm::dot(firstPlaneNormal, rankTwo.positionMeters - ridgePoint));
    const double ridgePlaneDistanceTwo = std::abs(glm::dot(secondPlaneNormal, rankTwo.positionMeters - ridgePoint));
    if (rankTwo.effectiveRank != 2U || rankTwo.clampedToCellBounds || ridgePlaneDistanceOne >= 1.0e-12 ||
        ridgePlaneDistanceTwo >= 1.0e-12 || rankTwo.residualErrorSquareMeters >= 1.0e-14) {
        std::printf("[dual-contouring] FAIL rank 2 solver rank=%u distances=(%.3e, %.3e) residual=%.3e\n",
                    rankTwo.effectiveRank, ridgePlaneDistanceOne, ridgePlaneDistanceTwo,
                    rankTwo.residualErrorSquareMeters);
        return false;
    }

    // Rank 3: axis-aligned corner and rotated corner at large world coordinates.
    const glm::dvec3 axisAlignedCorner{1.37, 2.14, 3.41};
    QuadricErrorFunction axisCornerQuadric = initializeQuadricErrorFunction(0.5 * (cellMinimum + cellMaximum));
    accumulateQuadricPlane(axisCornerQuadric, axisAlignedCorner + glm::dvec3{0.0, 0.09, -0.05},
                           glm::dvec3{1.0, 0.0, 0.0});
    accumulateQuadricPlane(axisCornerQuadric, axisAlignedCorner + glm::dvec3{-0.07, 0.0, 0.04},
                           glm::dvec3{0.0, 1.0, 0.0});
    accumulateQuadricPlane(axisCornerQuadric, axisAlignedCorner + glm::dvec3{0.05, -0.06, 0.0},
                           glm::dvec3{0.0, 0.0, 1.0});
    const QuadricSolution axisCornerSolution = solveQuadricErrorFunction(axisCornerQuadric, cellMinimum, cellMaximum);
    const double axisCornerError = glm::length(axisCornerSolution.positionMeters - axisAlignedCorner);
    if (axisCornerSolution.effectiveRank != 3U || axisCornerSolution.clampedToCellBounds ||
        axisCornerError >= 1.0e-12 || axisCornerSolution.residualErrorSquareMeters >= 1.0e-14) {
        std::printf("[dual-contouring] FAIL rank 3 axis-aligned error=%.3e\n", axisCornerError);
        return false;
    }

    const glm::dvec3 largeWorldMinimum{10000.0, -5000.0, 25000.0};
    const glm::dvec3 largeWorldMaximum = largeWorldMinimum + glm::dvec3{0.5, 0.5, 0.5};
    const glm::dvec3 rotatedCorner = largeWorldMinimum + glm::dvec3{0.31, 0.19, 0.37};
    const glm::dvec3 rotatedAxisOne = glm::normalize(glm::dvec3{0.6, 0.7, -0.4});
    const glm::dvec3 rotatedAxisTwo = glm::normalize(glm::cross(rotatedAxisOne, glm::dvec3{-0.2, 0.4, 0.9}));
    const glm::dvec3 rotatedAxisThree = glm::cross(rotatedAxisOne, rotatedAxisTwo);
    QuadricErrorFunction rotatedCornerQuadric =
        initializeQuadricErrorFunction(0.5 * (largeWorldMinimum + largeWorldMaximum));
    accumulateQuadricPlane(rotatedCornerQuadric, rotatedCorner + 0.08 * rotatedAxisTwo, rotatedAxisOne);
    accumulateQuadricPlane(rotatedCornerQuadric, rotatedCorner - 0.06 * rotatedAxisThree, rotatedAxisTwo);
    accumulateQuadricPlane(rotatedCornerQuadric, rotatedCorner + 0.07 * rotatedAxisOne, rotatedAxisThree);
    const QuadricSolution rotatedCornerSolution =
        solveQuadricErrorFunction(rotatedCornerQuadric, largeWorldMinimum, largeWorldMaximum);
    const double rotatedCornerError = glm::length(rotatedCornerSolution.positionMeters - rotatedCorner);
    if (rotatedCornerSolution.effectiveRank != 3U || rotatedCornerSolution.clampedToCellBounds ||
        rotatedCornerError >= 1.0e-12) {
        std::printf("[dual-contouring] FAIL rank 3 rotated corner error=%.3e\n", rotatedCornerError);
        return false;
    }

    // Ill-conditioned near-parallel planes: singular value truncation stabilizes rank to 1.
    const double tinyTiltRadians = 0.005;
    const glm::dvec3 nearParallelOne{0.0, 1.0, 0.0};
    const glm::dvec3 nearParallelTwo{std::sin(tinyTiltRadians), std::cos(tinyTiltRadians), 0.0};
    QuadricErrorFunction illConditionedQuadric = initializeQuadricErrorFunction(0.5 * (cellMinimum + cellMaximum));
    accumulateQuadricPlane(illConditionedQuadric, glm::dvec3{1.15, 2.25, 3.25}, nearParallelOne);
    accumulateQuadricPlane(illConditionedQuadric, glm::dvec3{1.35, 2.27, 3.25}, nearParallelTwo);
    const QuadricSolution stabilizedSolution =
        solveQuadricErrorFunction(illConditionedQuadric, cellMinimum, cellMaximum, 0.05, true);
    if (stabilizedSolution.effectiveRank != 1U || stabilizedSolution.clampedToCellBounds) {
        std::printf("[dual-contouring] FAIL ill-conditioned truncation rank=%u clamped=%d\n",
                    stabilizedSolution.effectiveRank, stabilizedSolution.clampedToCellBounds ? 1 : 0);
        return false;
    }

    // Out-of-cell intersection: ray clamp keeps vertex inside bounds with residual(clamped) <= residual(massPoint).
    QuadricErrorFunction outOfBoundsQuadric = initializeQuadricErrorFunction(0.5 * (cellMinimum + cellMaximum));
    const glm::dvec3 farTarget{2.4, 2.25, 3.25};
    const glm::dvec3 clampNormalOne = glm::normalize(glm::dvec3{0.45, 0.89, 0.0});
    const glm::dvec3 clampNormalTwo = glm::normalize(glm::dvec3{0.45, -0.89, 0.0});
    const glm::dvec3 clampPointOne{1.25, 2.25 + (farTarget.x - 1.25) * (clampNormalOne.x / clampNormalOne.y), 3.25};
    const glm::dvec3 clampPointTwo{1.25, 2.25 - (farTarget.x - 1.25) * (clampNormalOne.x / clampNormalOne.y), 3.25};
    accumulateQuadricPlane(outOfBoundsQuadric, clampPointOne, clampNormalOne);
    accumulateQuadricPlane(outOfBoundsQuadric, clampPointTwo, clampNormalTwo);
    const glm::dvec3 massPointMeters =
        outOfBoundsQuadric.referenceOriginMeters +
        outOfBoundsQuadric.massPointSumMeters / static_cast<double>(outOfBoundsQuadric.crossingCount);
    const double massPointResidual = evaluateQuadricResidualSquareMeters(outOfBoundsQuadric, massPointMeters);
    const QuadricSolution clampedSolution =
        solveQuadricErrorFunction(outOfBoundsQuadric, cellMinimum, cellMaximum, 0.05, true);
    const bool insideCell = clampedSolution.positionMeters.x >= cellMinimum.x - 1.0e-12 &&
                            clampedSolution.positionMeters.x <= cellMaximum.x + 1.0e-12 &&
                            clampedSolution.positionMeters.y >= cellMinimum.y - 1.0e-12 &&
                            clampedSolution.positionMeters.y <= cellMaximum.y + 1.0e-12 &&
                            clampedSolution.positionMeters.z >= cellMinimum.z - 1.0e-12 &&
                            clampedSolution.positionMeters.z <= cellMaximum.z + 1.0e-12;
    if (!clampedSolution.clampedToCellBounds || !insideCell ||
        clampedSolution.residualErrorSquareMeters > massPointResidual + 1.0e-15) {
        std::printf("[dual-contouring] FAIL cell ray clamp clamped=%d inside=%d residual=%.3e massResidual=%.3e\n",
                    clampedSolution.clampedToCellBounds ? 1 : 0, insideCell ? 1 : 0,
                    clampedSolution.residualErrorSquareMeters, massPointResidual);
        return false;
    }

    // Out-of-cell crossings and mass point: bounded anchor must guarantee final vertex stays inside [lower, upper].
    const glm::dvec3 unitCellMinimum{0.0, 0.0, 0.0};
    const glm::dvec3 unitCellMaximum{1.0, 1.0, 1.0};
    const glm::dvec3 unitCellCenter{0.5, 0.5, 0.5};
    const glm::dvec3 exteriorNormalOne = glm::normalize(glm::dvec3{1.0, 0.5, 0.0});
    const glm::dvec3 exteriorNormalTwo = glm::normalize(glm::dvec3{1.0, -0.5, 0.0});

    QuadricErrorFunction exteriorCrossingsQuadric = initializeQuadricErrorFunction(unitCellCenter);
    accumulateQuadricPlane(exteriorCrossingsQuadric, glm::dvec3{1.5, 0.6, 0.5}, exteriorNormalOne);
    accumulateQuadricPlane(exteriorCrossingsQuadric, glm::dvec3{1.5, 0.4, 0.5}, exteriorNormalTwo);
    const QuadricSolution exteriorCrossingsSolution =
        solveQuadricErrorFunction(exteriorCrossingsQuadric, unitCellMinimum, unitCellMaximum, 0.05, true);

    QuadricErrorFunction exteriorPlanesQuadric = initializeQuadricErrorFunction(unitCellCenter);
    accumulateQuadricPlane(exteriorPlanesQuadric, glm::dvec3{1.5, 1.5, 0.5}, exteriorNormalOne);
    accumulateQuadricPlane(exteriorPlanesQuadric, glm::dvec3{1.5, -0.5, 0.5}, exteriorNormalTwo);
    const QuadricSolution exteriorPlanesSolution =
        solveQuadricErrorFunction(exteriorPlanesQuadric, unitCellMinimum, unitCellMaximum, 0.05, true);

    const auto isInsideUnitCell = [&](glm::dvec3 pointMeters) noexcept {
        return pointMeters.x >= unitCellMinimum.x && pointMeters.x <= unitCellMaximum.x &&
               pointMeters.y >= unitCellMinimum.y && pointMeters.y <= unitCellMaximum.y &&
               pointMeters.z >= unitCellMinimum.z && pointMeters.z <= unitCellMaximum.z;
    };
    if (!exteriorCrossingsSolution.clampedToCellBounds || !isInsideUnitCell(exteriorCrossingsSolution.positionMeters) ||
        !exteriorPlanesSolution.clampedToCellBounds || !isInsideUnitCell(exteriorPlanesSolution.positionMeters)) {
        std::printf("[dual-contouring] FAIL exterior mass-point clamping p1=(%.3f,%.3f,%.3f) p2=(%.3f,%.3f,%.3f)\n",
                    exteriorCrossingsSolution.positionMeters.x, exteriorCrossingsSolution.positionMeters.y,
                    exteriorCrossingsSolution.positionMeters.z, exteriorPlanesSolution.positionMeters.x,
                    exteriorPlanesSolution.positionMeters.y, exteriorPlanesSolution.positionMeters.z);
        return false;
    }

    std::printf("[dual-contouring] quadric-solver PASS (ranks 0..3, large-origin, singular truncation, ray clamp, "
                "exterior mass-point clamp)\n");
    return true;
}

[[nodiscard]] glm::dmat3 buildRotationMatrix(glm::dvec3 unitAxis, double angleRadians) noexcept {
    const double cosine = std::cos(angleRadians);
    const double sine = std::sin(angleRadians);
    const double oneMinusCosine = 1.0 - cosine;
    return glm::dmat3{
        glm::dvec3{cosine + unitAxis.x * unitAxis.x * oneMinusCosine,
                   unitAxis.y * unitAxis.x * oneMinusCosine + unitAxis.z * sine,
                   unitAxis.z * unitAxis.x * oneMinusCosine - unitAxis.y * sine},
        glm::dvec3{unitAxis.x * unitAxis.y * oneMinusCosine - unitAxis.z * sine,
                   cosine + unitAxis.y * unitAxis.y * oneMinusCosine,
                   unitAxis.z * unitAxis.y * oneMinusCosine + unitAxis.x * sine},
        glm::dvec3{unitAxis.x * unitAxis.z * oneMinusCosine + unitAxis.y * sine,
                   unitAxis.y * unitAxis.z * oneMinusCosine - unitAxis.x * sine,
                   cosine + unitAxis.z * unitAxis.z * oneMinusCosine},
    };
}

[[nodiscard]] bool checkRotatedSharpCube() {
    const glm::dmat3 rotation = buildRotationMatrix(glm::normalize(glm::dvec3{0.35, -0.52, 0.78}), 0.67) *
                                buildRotationMatrix(glm::normalize(glm::dvec3{-0.61, 0.43, 0.66}), 0.49);
    const glm::dmat3 inverseRotation = glm::transpose(rotation);
    const glm::dvec3 cubeCenter{0.04, -0.03, 0.02};
    constexpr double halfExtentMeters = 0.62;

    const auto evaluateCubeSignedDistance = [&](glm::dvec3 worldPointMeters) {
        const glm::dvec3 localPoint = inverseRotation * (worldPointMeters - cubeCenter);
        return std::max({std::abs(localPoint.x) - halfExtentMeters, std::abs(localPoint.y) - halfExtentMeters,
                         std::abs(localPoint.z) - halfExtentMeters});
    };

    const auto evaluateCubeUnitNormal = [&](glm::dvec3 worldPointMeters) {
        const glm::dvec3 localPoint = inverseRotation * (worldPointMeters - cubeCenter);
        const double distanceX = std::abs(localPoint.x) - halfExtentMeters;
        const double distanceY = std::abs(localPoint.y) - halfExtentMeters;
        const double distanceZ = std::abs(localPoint.z) - halfExtentMeters;
        glm::dvec3 localNormal{0.0, 0.0, 0.0};
        if (distanceX >= distanceY && distanceX >= distanceZ) {
            localNormal.x = localPoint.x >= 0.0 ? 1.0 : -1.0;
        } else if (distanceY >= distanceZ) {
            localNormal.y = localPoint.y >= 0.0 ? 1.0 : -1.0;
        } else {
            localNormal.z = localPoint.z >= 0.0 ? 1.0 : -1.0;
        }
        return rotation * localNormal;
    };

    const DualContouringGridSpecification unclampedSpecification{
        .originMeters = glm::dvec3{-1.45, -1.45, -1.45},
        .cellSpacingMeters = 2.90 / 16.0,
        .cellCountX = 16U,
        .cellCountY = 16U,
        .cellCountZ = 16U,
        .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
        .clampVerticesToCells = false,
    };

    const HermiteSampledGrid sampledGrid =
        sampleHermiteScalarField(unclampedSpecification, evaluateCubeSignedDistance, evaluateCubeUnitNormal);
    const DualContouringMesh mesh = extractDualContouringMesh(sampledGrid);
    if (!verifyFiniteUnitNormals(mesh)) {
        std::printf("[dual-contouring] FAIL rotated cube finite normals\n");
        return false;
    }

    const WeldedManifoldMetrics manifold = analyzeWeldedManifold(mesh);
    const double expectedVolumeCubicMeters = 8.0 * halfExtentMeters * halfExtentMeters * halfExtentMeters;
    const double relativeVolumeError =
        std::abs(manifold.signedVolumeCubicMeters - expectedVolumeCubicMeters) / expectedVolumeCubicMeters;

    // Verify every vertex lies on the exact analytical cube surface and all 8 corners and 12 edges are recovered.
    double maximumSurfaceErrorMeters = 0.0;
    for (const DualContouringVertex& vertex : mesh.vertices) {
        maximumSurfaceErrorMeters = std::max(maximumSurfaceErrorMeters,
                                             std::abs(evaluateCubeSignedDistance(glm::dvec3(vertex.positionMeters))));
    }

    std::array<glm::dvec3, 8> exactCorners{};
    double worstCornerDistanceMeters = 0.0;
    for (std::size_t cornerIndex = 0U; cornerIndex < 8U; ++cornerIndex) {
        const double signX = (cornerIndex & 1U) != 0U ? 1.0 : -1.0;
        const double signY = (cornerIndex & 2U) != 0U ? 1.0 : -1.0;
        const double signZ = (cornerIndex & 4U) != 0U ? 1.0 : -1.0;
        exactCorners[cornerIndex] =
            cubeCenter +
            rotation * glm::dvec3{signX * halfExtentMeters, signY * halfExtentMeters, signZ * halfExtentMeters};
        double nearestDistanceMeters = std::numeric_limits<double>::infinity();
        for (const DualContouringVertex& vertex : mesh.vertices) {
            nearestDistanceMeters = std::min(
                nearestDistanceMeters, glm::length(glm::dvec3(vertex.positionMeters) - exactCorners[cornerIndex]));
        }
        worstCornerDistanceMeters = std::max(worstCornerDistanceMeters, nearestDistanceMeters);
    }

    constexpr std::array<std::array<std::size_t, 2>, 12> cubeEdgePairs{{{0U, 1U},
                                                                        {2U, 3U},
                                                                        {4U, 5U},
                                                                        {6U, 7U},
                                                                        {0U, 2U},
                                                                        {1U, 3U},
                                                                        {4U, 6U},
                                                                        {5U, 7U},
                                                                        {0U, 4U},
                                                                        {1U, 5U},
                                                                        {2U, 6U},
                                                                        {3U, 7U}}};
    std::uint32_t recoveredEdgeCount = 0U;
    for (const auto& edgePair : cubeEdgePairs) {
        const glm::dvec3 edgeStart = exactCorners[edgePair[0]];
        const glm::dvec3 edgeEnd = exactCorners[edgePair[1]];
        std::uint32_t interiorRidgeVerticesOnEdge = 0U;
        for (const DualContouringVertex& vertex : mesh.vertices) {
            const glm::dvec3 point = glm::dvec3(vertex.positionMeters);
            if (computeDistancePointToSegmentMeters(point, edgeStart, edgeEnd) < 1.0e-4 &&
                glm::length(point - edgeStart) > 0.05 && glm::length(point - edgeEnd) > 0.05) {
                ++interiorRidgeVerticesOnEdge;
            }
        }
        if (interiorRidgeVerticesOnEdge >= 2U) {
            ++recoveredEdgeCount;
        }
    }

    // Verify 90-degree creased normals match flat face normals closely on every triangle.
    double minimumFaceNormalAlignment = 1.0;
    const std::size_t triangleCount = mesh.triangleIndices.size() / 3U;
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const DualContouringVertex& vertexZero = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 0U]];
        const DualContouringVertex& vertexOne = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 1U]];
        const DualContouringVertex& vertexTwo = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 2U]];
        const glm::dvec3 crossProduct =
            glm::cross(glm::dvec3(vertexOne.positionMeters) - glm::dvec3(vertexZero.positionMeters),
                       glm::dvec3(vertexTwo.positionMeters) - glm::dvec3(vertexZero.positionMeters));
        const double crossLength = glm::length(crossProduct);
        if (crossLength <= 1.0e-9) {
            continue;
        }
        const glm::dvec3 unitFaceNormal = crossProduct / crossLength;
        minimumFaceNormalAlignment =
            std::min(minimumFaceNormalAlignment, glm::dot(unitFaceNormal, glm::dvec3(vertexZero.unitNormal)));
        minimumFaceNormalAlignment =
            std::min(minimumFaceNormalAlignment, glm::dot(unitFaceNormal, glm::dvec3(vertexOne.unitNormal)));
        minimumFaceNormalAlignment =
            std::min(minimumFaceNormalAlignment, glm::dot(unitFaceNormal, glm::dvec3(vertexTwo.unitNormal)));
    }

    // Also verify clamped extraction on the exact same rotated cube stays a closed watertight two-manifold.
    HermiteSampledGrid clampedGrid = sampledGrid;
    clampedGrid.specification.clampVerticesToCells = true;
    const DualContouringMesh clampedMesh = extractDualContouringMesh(clampedGrid);
    const WeldedManifoldMetrics clampedManifold = analyzeWeldedManifold(clampedMesh);

    const bool passed = manifold.isClosedTwoManifold && manifold.eulerCharacteristic == 2 &&
                        clampedManifold.isClosedTwoManifold && clampedManifold.eulerCharacteristic == 2 &&
                        relativeVolumeError < 1.0e-4 && worstCornerDistanceMeters < 1.0e-4 &&
                        maximumSurfaceErrorMeters < 1.0e-4 && recoveredEdgeCount == 12U &&
                        minimumFaceNormalAlignment > 0.999 && mesh.vertices.size() > mesh.dualCellVertexCount;
    std::printf("[dual-contouring] rotated-cube manifold=%d/%d euler=%lld volumeError=%.6f cornerError=%.6f "
                "surfaceError=%.6f edges=%u/12 creaseDot=%.6f vertices=%zu/%u\n",
                manifold.isClosedTwoManifold ? 1 : 0, clampedManifold.isClosedTwoManifold ? 1 : 0,
                static_cast<long long>(manifold.eulerCharacteristic), relativeVolumeError, worstCornerDistanceMeters,
                maximumSurfaceErrorMeters, recoveredEdgeCount, minimumFaceNormalAlignment, mesh.vertices.size(),
                mesh.dualCellVertexCount);
    return passed;
}

[[nodiscard]] bool checkSmoothSphere() {
    const glm::dvec3 sphereCenter{0.03, -0.02, 0.01};
    constexpr double sphereRadiusMeters = 0.72;

    const auto evaluateSphereSignedDistance = [&](glm::dvec3 worldPointMeters) {
        return glm::length(worldPointMeters - sphereCenter) - sphereRadiusMeters;
    };
    const auto evaluateSphereUnitNormal = [&](glm::dvec3 worldPointMeters) {
        const glm::dvec3 offset = worldPointMeters - sphereCenter;
        const double length = glm::length(offset);
        return length > 1.0e-12 ? (offset / length) : glm::dvec3{0.0, 1.0, 0.0};
    };

    const DualContouringGridSpecification specification{
        .originMeters = glm::dvec3{-0.90, -0.90, -0.90},
        .cellSpacingMeters = 1.80 / 30.0,
        .cellCountX = 30U,
        .cellCountY = 30U,
        .cellCountZ = 30U,
        .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
        .clampVerticesToCells = true,
    };

    const HermiteSampledGrid sampledGrid =
        sampleHermiteScalarField(specification, evaluateSphereSignedDistance, evaluateSphereUnitNormal);
    const DualContouringMesh mesh = extractDualContouringMesh(sampledGrid);
    if (!verifyFiniteUnitNormals(mesh)) {
        std::printf("[dual-contouring] FAIL sphere finite normals\n");
        return false;
    }

    const WeldedManifoldMetrics manifold = analyzeWeldedManifold(mesh);
    const double expectedVolumeCubicMeters =
        (4.0 / 3.0) * std::numbers::pi * sphereRadiusMeters * sphereRadiusMeters * sphereRadiusMeters;
    const double relativeVolumeError =
        std::abs(manifold.signedVolumeCubicMeters - expectedVolumeCubicMeters) / expectedVolumeCubicMeters;

    double maximumNormalAngleDegrees = 0.0;
    for (const DualContouringVertex& vertex : mesh.vertices) {
        const glm::dvec3 radialUnitNormal = glm::normalize(glm::dvec3(vertex.positionMeters) - sphereCenter);
        const double cosineAngle = std::clamp(glm::dot(radialUnitNormal, glm::dvec3(vertex.unitNormal)), -1.0, 1.0);
        const double angleDegrees = std::acos(cosineAngle) * (180.0 / std::numbers::pi);
        maximumNormalAngleDegrees = std::max(maximumNormalAngleDegrees, angleDegrees);
    }

    const bool passed = manifold.isClosedTwoManifold && manifold.eulerCharacteristic == 2 &&
                        manifold.signedVolumeCubicMeters > 0.0 && relativeVolumeError < 0.01 &&
                        mesh.vertices.size() == mesh.dualCellVertexCount && maximumNormalAngleDegrees <= 2.5;
    std::printf("[dual-contouring] smooth-sphere manifold=%d euler=%lld volumeError=%.5f maximumNormalAngle=%.3f "
                "degrees clamped=%u vertices=%zu/%u\n",
                manifold.isClosedTwoManifold ? 1 : 0, static_cast<long long>(manifold.eulerCharacteristic),
                relativeVolumeError, maximumNormalAngleDegrees, mesh.clampedCellCount, mesh.vertices.size(),
                mesh.dualCellVertexCount);
    return passed;
}

[[nodiscard]] bool checkOverhangCliffCavity() {
    // Three-dimensional cliff ledge with an undercut overhang cavity carved beneath the solid upper plateau.
    const auto evaluateCliffSignedDistance = [](glm::dvec3 worldPointMeters) {
        const double upperPlateauDistance = worldPointMeters.y - 0.55;
        const double lowerFloorDistance = worldPointMeters.y + 0.55;
        const double cliffWallDistance = worldPointMeters.x - 0.15;
        const double baseCliffDistance =
            std::min(std::max(upperPlateauDistance, cliffWallDistance), lowerFloorDistance);

        const glm::dvec3 cavityOffset = worldPointMeters - glm::dvec3{-0.08, 0.02, 0.0};
        const glm::dvec3 scaledCavity{cavityOffset.x / 0.48, cavityOffset.y / 0.28, cavityOffset.z / 0.65};
        const double cavityDistance = (glm::length(scaledCavity) - 1.0) * 0.28;
        return std::max(baseCliffDistance, -cavityDistance);
    };

    const auto evaluateCliffNormal = [&](glm::dvec3 worldPointMeters) {
        constexpr double stepMeters = 1.0e-5;
        const double gradientX = evaluateCliffSignedDistance(worldPointMeters + glm::dvec3{stepMeters, 0.0, 0.0}) -
                                 evaluateCliffSignedDistance(worldPointMeters - glm::dvec3{stepMeters, 0.0, 0.0});
        const double gradientY = evaluateCliffSignedDistance(worldPointMeters + glm::dvec3{0.0, stepMeters, 0.0}) -
                                 evaluateCliffSignedDistance(worldPointMeters - glm::dvec3{0.0, stepMeters, 0.0});
        const double gradientZ = evaluateCliffSignedDistance(worldPointMeters + glm::dvec3{0.0, 0.0, stepMeters}) -
                                 evaluateCliffSignedDistance(worldPointMeters - glm::dvec3{0.0, 0.0, stepMeters});
        return glm::dvec3{gradientX, gradientY, gradientZ};
    };

    const DualContouringGridSpecification specification{
        .originMeters = glm::dvec3{-1.0, -1.0, -1.0},
        .cellSpacingMeters = 2.0 / 18.0,
        .cellCountX = 18U,
        .cellCountY = 18U,
        .cellCountZ = 18U,
        .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
        .clampVerticesToCells = true,
    };

    const HermiteSampledGrid sampledGrid =
        sampleHermiteScalarField(specification, evaluateCliffSignedDistance, evaluateCliffNormal);
    const DualContouringMesh mesh = extractDualContouringMesh(sampledGrid);
    if (mesh.vertices.empty() || mesh.triangleIndices.empty() || !verifyFiniteUnitNormals(mesh)) {
        std::printf("[dual-contouring] FAIL overhang cliff empty or non-finite\n");
        return false;
    }

    std::uint32_t plateauTriangleCount = 0U;
    std::uint32_t cliffWallTriangleCount = 0U;
    std::uint32_t overhangCeilingTriangleCount = 0U;
    std::uint32_t outwardOverhangTriangleCount = 0U;

    const std::size_t triangleCount = mesh.triangleIndices.size() / 3U;
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const DualContouringVertex& vertexZero = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 0U]];
        const DualContouringVertex& vertexOne = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 1U]];
        const DualContouringVertex& vertexTwo = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 2U]];
        const glm::dvec3 positionZero = glm::dvec3(vertexZero.positionMeters);
        const glm::dvec3 positionOne = glm::dvec3(vertexOne.positionMeters);
        const glm::dvec3 positionTwo = glm::dvec3(vertexTwo.positionMeters);
        const glm::dvec3 crossProduct = glm::cross(positionOne - positionZero, positionTwo - positionZero);
        const double crossLength = glm::length(crossProduct);
        if (crossLength <= 1.0e-10) {
            continue;
        }
        const glm::dvec3 unitFaceNormal = crossProduct / crossLength;
        const glm::dvec3 centroidMeters = (positionZero + positionOne + positionTwo) / 3.0;

        if (unitFaceNormal.y > 0.9 && centroidMeters.y > 0.45) {
            ++plateauTriangleCount;
        }
        if (unitFaceNormal.x > 0.85 && centroidMeters.y > 0.15 && centroidMeters.y < 0.55) {
            ++cliffWallTriangleCount;
        }
        if (unitFaceNormal.y < -0.5 && vertexZero.unitNormal.y < -0.5f && vertexOne.unitNormal.y < -0.5f &&
            vertexTwo.unitNormal.y < -0.5f && centroidMeters.x < 0.15 && centroidMeters.y < 0.45) {
            ++overhangCeilingTriangleCount;
            const glm::dvec3 referenceGradient = evaluateCliffNormal(centroidMeters);
            if (glm::length(referenceGradient) > 1.0e-12 &&
                glm::dot(unitFaceNormal, glm::normalize(referenceGradient)) > 0.5) {
                ++outwardOverhangTriangleCount;
            }
        }
    }

    const bool passed = plateauTriangleCount >= 10U && cliffWallTriangleCount >= 4U &&
                        overhangCeilingTriangleCount >= 8U &&
                        outwardOverhangTriangleCount == overhangCeilingTriangleCount;
    std::printf("[dual-contouring] overhang-cliff plateau=%u wall=%u overhang=%u outwardOverhang=%u\n",
                plateauTriangleCount, cliffWallTriangleCount, overhangCeilingTriangleCount,
                outwardOverhangTriangleCount);
    return passed;
}

[[nodiscard]] bool checkMeshesBitwiseIdentical(const DualContouringMesh& firstMesh,
                                               const DualContouringMesh& secondMesh) noexcept {
    if (firstMesh.dualCellVertexCount != secondMesh.dualCellVertexCount ||
        firstMesh.emittedQuadCount != secondMesh.emittedQuadCount ||
        firstMesh.clampedCellCount != secondMesh.clampedCellCount ||
        firstMesh.vertices.size() != secondMesh.vertices.size() ||
        firstMesh.triangleIndices != secondMesh.triangleIndices) {
        return false;
    }
    for (std::size_t vertexIndex = 0U; vertexIndex < firstMesh.vertices.size(); ++vertexIndex) {
        const DualContouringVertex& firstVertex = firstMesh.vertices[vertexIndex];
        const DualContouringVertex& secondVertex = secondMesh.vertices[vertexIndex];
        if (std::bit_cast<std::uint32_t>(firstVertex.positionMeters.x) !=
                std::bit_cast<std::uint32_t>(secondVertex.positionMeters.x) ||
            std::bit_cast<std::uint32_t>(firstVertex.positionMeters.y) !=
                std::bit_cast<std::uint32_t>(secondVertex.positionMeters.y) ||
            std::bit_cast<std::uint32_t>(firstVertex.positionMeters.z) !=
                std::bit_cast<std::uint32_t>(secondVertex.positionMeters.z) ||
            std::bit_cast<std::uint32_t>(firstVertex.unitNormal.x) !=
                std::bit_cast<std::uint32_t>(secondVertex.unitNormal.x) ||
            std::bit_cast<std::uint32_t>(firstVertex.unitNormal.y) !=
                std::bit_cast<std::uint32_t>(secondVertex.unitNormal.y) ||
            std::bit_cast<std::uint32_t>(firstVertex.unitNormal.z) !=
                std::bit_cast<std::uint32_t>(secondVertex.unitNormal.z) ||
            std::bit_cast<std::uint32_t>(firstVertex.localTextureCoordinates.x) !=
                std::bit_cast<std::uint32_t>(secondVertex.localTextureCoordinates.x) ||
            std::bit_cast<std::uint32_t>(firstVertex.localTextureCoordinates.y) !=
                std::bit_cast<std::uint32_t>(secondVertex.localTextureCoordinates.y)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool checkCreasedNormalsOutOfRangeTriangleFiltering() {
    const std::vector<glm::dvec3> positions{
        glm::dvec3{0.0, 0.0, 0.0},
        glm::dvec3{1.0, 0.0, 0.0},
        glm::dvec3{0.0, 1.0, 0.0},
    };
    const std::vector<std::uint32_t> onlyInvalidTriangles{0U, 1U, 99U, 5U, 6U, 7U};
    const DualContouringMesh emptyResult = computeCreasedMeshNormals(positions, onlyInvalidTriangles, 32.0);
    if (!emptyResult.vertices.empty() || !emptyResult.triangleIndices.empty()) {
        std::printf("[dual-contouring] FAIL creased-normals emitted indices for all-invalid input (%zu/%zu)\n",
                    emptyResult.vertices.size(), emptyResult.triangleIndices.size());
        return false;
    }

    const std::vector<std::uint32_t> mixedTriangles{0U, 1U, 42U, 0U, 1U, 2U, 88U, 0U, 1U};
    const DualContouringMesh filteredResult = computeCreasedMeshNormals(positions, mixedTriangles, 32.0);
    if (filteredResult.vertices.size() != 3U || filteredResult.triangleIndices.size() != 3U ||
        !verifyFiniteUnitNormals(filteredResult)) {
        std::printf("[dual-contouring] FAIL creased-normals mixed filtering vertices=%zu indices=%zu\n",
                    filteredResult.vertices.size(), filteredResult.triangleIndices.size());
        return false;
    }
    for (const std::uint32_t indexValue : filteredResult.triangleIndices) {
        if (indexValue >= filteredResult.vertices.size()) {
            std::printf("[dual-contouring] FAIL creased-normals out-of-range emitted index %u\n", indexValue);
            return false;
        }
    }
    std::printf("[dual-contouring] creased-normals-filtering PASS\n");
    return true;
}

[[nodiscard]] bool checkSyntheticPinchedFourCrossingSaddleGrids() {
    const auto buildAndCheckSolidCornerGrid =
        [](const char* label, const std::vector<std::array<std::uint32_t, 3>>& solidCorners) -> bool {
        const DualContouringGridSpecification specification{
            .originMeters = glm::dvec3{0.0, 0.0, 0.0},
            .cellSpacingMeters = 0.25,
            .cellCountX = 4U,
            .cellCountY = 4U,
            .cellCountZ = 4U,
            .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
            .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
            .clampVerticesToCells = true,
        };
        HermiteSampledGrid grid{.specification = specification};
        grid.cornerSignedDistancesMeters.assign(computeCornerCount(specification), 1.0);
        grid.edgeCrossingsAlongX.resize(computeEdgeAlongXCount(specification));
        grid.edgeCrossingsAlongY.resize(computeEdgeAlongYCount(specification));
        grid.edgeCrossingsAlongZ.resize(computeEdgeAlongZCount(specification));

        for (const auto& corner : solidCorners) {
            grid.cornerSignedDistancesMeters[computeCornerLinearIndex(specification, corner[0], corner[1], corner[2])] =
                -2.0;
        }

        const auto populateEdge = [&](std::uint32_t startX, std::uint32_t startY, std::uint32_t startZ,
                                      std::uint32_t endX, std::uint32_t endY, std::uint32_t endZ) {
            const double startDistance =
                grid.cornerSignedDistancesMeters[computeCornerLinearIndex(specification, startX, startY, startZ)];
            const double endDistance =
                grid.cornerSignedDistancesMeters[computeCornerLinearIndex(specification, endX, endY, endZ)];
            if (isSignedDistanceSolid(startDistance) == isSignedDistanceSolid(endDistance)) {
                return HermiteEdgeCrossing{};
            }
            const glm::dvec3 startMeters = computeCornerPositionMeters(specification, startX, startY, startZ);
            const glm::dvec3 endMeters = computeCornerPositionMeters(specification, endX, endY, endZ);
            const double fraction = startDistance / (startDistance - endDistance);
            const glm::dvec3 edgeDirection = glm::normalize(endMeters - startMeters);
            return HermiteEdgeCrossing{
                .positionMeters = startMeters + fraction * (endMeters - startMeters),
                .unitNormal = isSignedDistanceSolid(startDistance) ? edgeDirection : -edgeDirection,
                .valid = true,
            };
        };

        for (std::uint32_t z = 0U; z <= specification.cellCountZ; ++z) {
            for (std::uint32_t y = 0U; y <= specification.cellCountY; ++y) {
                for (std::uint32_t x = 0U; x <= specification.cellCountX; ++x) {
                    if (x < specification.cellCountX) {
                        grid.edgeCrossingsAlongX[computeEdgeAlongXLinearIndex(specification, x, y, z)] =
                            populateEdge(x, y, z, x + 1U, y, z);
                    }
                    if (y < specification.cellCountY) {
                        grid.edgeCrossingsAlongY[computeEdgeAlongYLinearIndex(specification, x, y, z)] =
                            populateEdge(x, y, z, x, y + 1U, z);
                    }
                    if (z < specification.cellCountZ) {
                        grid.edgeCrossingsAlongZ[computeEdgeAlongZLinearIndex(specification, x, y, z)] =
                            populateEdge(x, y, z, x, y, z + 1U);
                    }
                }
            }
        }

        const DualContouringMesh mesh = extractDualContouringMesh(grid);
        if (!verifyFiniteUnitNormals(mesh)) {
            std::printf("[dual-contouring] FAIL pinched-saddle(%s) non-finite normals\n", label);
            return false;
        }
        const WeldedManifoldMetrics manifold = analyzeWeldedManifold(mesh);
        if (!manifold.isClosedTwoManifold || manifold.eulerCharacteristic != 2 ||
            !(manifold.signedVolumeCubicMeters > 0.0)) {
            std::printf("[dual-contouring] FAIL pinched-saddle(%s) manifold=%d euler=%lld volume=%.6f\n", label,
                        manifold.isClosedTwoManifold ? 1 : 0, static_cast<long long>(manifold.eulerCharacteristic),
                        manifold.signedVolumeCubicMeters);
            return false;
        }
        std::printf("[dual-contouring] pinched-saddle(%s) PASS manifold=1 euler=%lld tris=%zu\n", label,
                    static_cast<long long>(manifold.eulerCharacteristic), manifold.triangleCount);
        return true;
    };

    const bool singlePinchedPassed =
        buildAndCheckSolidCornerGrid("single-pinched-face", {{1U, 2U, 2U}, {2U, 2U, 2U}, {3U, 2U, 2U}, {2U, 3U, 3U}});
    const bool doublePinchedPassed = buildAndCheckSolidCornerGrid(
        "double-pinched-quad", {{1U, 2U, 2U}, {2U, 2U, 2U}, {3U, 2U, 2U}, {2U, 3U, 3U}, {2U, 1U, 3U}});
    return singlePinchedPassed && doublePinchedPassed;
}

[[nodiscard]] bool checkProceduralRockBoulders() {
    std::vector<DualContouringMesh> generatedArchetypes;
    constexpr std::array<std::uint32_t, 18> testedSeeds{0U, 1U,  2U,  3U,  4U,  5U,  6U,  7U,   8U,
                                                        9U, 10U, 11U, 12U, 13U, 14U, 15U, 129U, 257U};
    generatedArchetypes.reserve(testedSeeds.size());

    for (const std::uint32_t archetypeSeed : testedSeeds) {
        const DualContouringMesh firstBuild = buildProceduralRockBoulderMesh(archetypeSeed, 10U);
        const DualContouringMesh replayBuild = buildProceduralRockBoulderMesh(archetypeSeed, 10U);
        if (!checkMeshesBitwiseIdentical(firstBuild, replayBuild)) {
            std::printf("[dual-contouring] FAIL boulder seed=%u non-deterministic replay\n", archetypeSeed);
            return false;
        }
        if (!verifyFiniteUnitNormals(firstBuild)) {
            std::printf("[dual-contouring] FAIL boulder seed=%u non-finite or non-unit normal\n", archetypeSeed);
            return false;
        }

        const WeldedManifoldMetrics manifold = analyzeWeldedManifold(firstBuild);
        const double equivalentDiameterMeters =
            manifold.signedVolumeCubicMeters > 0.0
                ? std::cbrt((6.0 * manifold.signedVolumeCubicMeters) / std::numbers::pi)
                : 0.0;
        const double centroidOffsetMeters = glm::length(manifold.volumeCentroidMeters);
        const bool hasFacetedCreases =
            firstBuild.vertices.size() > firstBuild.dualCellVertexCount && manifold.minimumAdjacentFaceDot < 0.80;

        if (!manifold.isClosedTwoManifold || manifold.eulerCharacteristic != 2 ||
            !(manifold.signedVolumeCubicMeters > 0.0) || std::abs(equivalentDiameterMeters - 1.0) > 0.02 ||
            centroidOffsetMeters > 0.02 || !hasFacetedCreases) {
            std::printf("[dual-contouring] FAIL boulder seed=%u manifold=%d euler=%lld diameter=%.4f centroid=%.4f "
                        "minimumAdjacentDot=%.4f vertices=%zu/%u\n",
                        archetypeSeed, manifold.isClosedTwoManifold ? 1 : 0,
                        static_cast<long long>(manifold.eulerCharacteristic), equivalentDiameterMeters,
                        centroidOffsetMeters, manifold.minimumAdjacentFaceDot, firstBuild.vertices.size(),
                        firstBuild.dualCellVertexCount);
            return false;
        }

        for (const DualContouringMesh& priorMesh : generatedArchetypes) {
            if (checkMeshesBitwiseIdentical(firstBuild, priorMesh)) {
                std::printf("[dual-contouring] FAIL boulder seed=%u duplicated prior archetype\n", archetypeSeed);
                return false;
            }
        }
        generatedArchetypes.push_back(firstBuild);
    }

    std::printf("[dual-contouring] rock-boulders seeds=0..15,129,257 PASS (%zu distinct watertight faceted "
                "manifolds)\n",
                testedSeeds.size());
    return true;
}

[[nodiscard]] bool checkWatertightGhostApronTileStitching() {
    constexpr std::uint32_t interiorCells = 16U;
    constexpr std::uint32_t ghostMargin = 1U;
    constexpr double cellSpacingMeters = 0.25;
    constexpr double tileWidthMeters = static_cast<double>(interiorCells) * cellSpacingMeters;

    const auto verifyTwoTileStitch = [&](const char* label, std::int64_t expectedEuler,
                                         const auto& evaluateSignedDistance, const auto& evaluateUnitNormal) -> bool {
        const DualContouringGridSpecification leftTileSpecification{
            .originMeters = glm::dvec3{-cellSpacingMeters, -2.0, -2.0 - cellSpacingMeters},
            .cellSpacingMeters = cellSpacingMeters,
            .cellCountX = interiorCells + 2U * ghostMargin,
            .cellCountY = 16U,
            .cellCountZ = interiorCells + 2U * ghostMargin,
            .horizontalInteriorCellMargin = ghostMargin,
            .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
            .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
            .clampVerticesToCells = true,
        };
        DualContouringGridSpecification rightTileSpecification = leftTileSpecification;
        rightTileSpecification.originMeters.x += tileWidthMeters;

        const DualContouringGridSpecification unifiedSpecification{
            .originMeters = glm::dvec3{0.0, -2.0, -2.0},
            .cellSpacingMeters = cellSpacingMeters,
            .cellCountX = interiorCells * 2U,
            .cellCountY = 16U,
            .cellCountZ = interiorCells,
            .horizontalInteriorCellMargin = 0U,
            .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
            .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
            .clampVerticesToCells = true,
        };

        const DualContouringMesh leftMesh = extractDualContouringMesh(
            sampleHermiteScalarField(leftTileSpecification, evaluateSignedDistance, evaluateUnitNormal));
        const DualContouringMesh rightMesh = extractDualContouringMesh(
            sampleHermiteScalarField(rightTileSpecification, evaluateSignedDistance, evaluateUnitNormal));
        const DualContouringMesh unifiedMesh = extractDualContouringMesh(
            sampleHermiteScalarField(unifiedSpecification, evaluateSignedDistance, evaluateUnitNormal));
        if (leftMesh.vertices.empty() || rightMesh.vertices.empty() || !verifyFiniteUnitNormals(leftMesh) ||
            !verifyFiniteUnitNormals(rightMesh)) {
            std::printf("[dual-contouring] FAIL ghost-apron(%s) empty or invalid tile mesh\n", label);
            return false;
        }

        // Collect open boundary vertices on the shared seam in each tile and measure exact weld gap across tiles.
        const auto collectOpenBoundaryVertices = [](const DualContouringMesh& mesh) {
            std::map<std::tuple<std::uint32_t, std::uint32_t, std::uint32_t>, std::uint32_t> keyToIndex;
            std::vector<glm::dvec3> uniquePositions;
            std::vector<std::uint32_t> vertexToUnique(mesh.vertices.size(), 0U);
            for (std::size_t index = 0U; index < mesh.vertices.size(); ++index) {
                const auto key = encodePositionKey(mesh.vertices[index].positionMeters);
                const auto [iterator, inserted] =
                    keyToIndex.emplace(key, static_cast<std::uint32_t>(uniquePositions.size()));
                if (inserted) {
                    uniquePositions.emplace_back(mesh.vertices[index].positionMeters);
                }
                vertexToUnique[index] = iterator->second;
            }
            std::map<std::pair<std::uint32_t, std::uint32_t>, std::uint32_t> directedEdgeCounts;
            for (std::size_t triangleOffset = 0U; triangleOffset < mesh.triangleIndices.size(); triangleOffset += 3U) {
                const std::array<std::uint32_t, 3> corners{
                    vertexToUnique[mesh.triangleIndices[triangleOffset]],
                    vertexToUnique[mesh.triangleIndices[triangleOffset + 1U]],
                    vertexToUnique[mesh.triangleIndices[triangleOffset + 2U]],
                };
                for (std::size_t edge = 0U; edge < 3U; ++edge) {
                    ++directedEdgeCounts[{corners[edge], corners[(edge + 1U) % 3U]}];
                }
            }
            std::vector<glm::dvec3> boundaryVertices;
            std::vector<bool> marked(uniquePositions.size(), false);
            for (const auto& [edge, count] : directedEdgeCounts) {
                const auto reverse = directedEdgeCounts.find({edge.second, edge.first});
                if (count != 1U || reverse == directedEdgeCounts.end() || reverse->second != 1U) {
                    for (const std::uint32_t vertexIndex : {edge.first, edge.second}) {
                        if (!marked[vertexIndex]) {
                            marked[vertexIndex] = true;
                            boundaryVertices.push_back(uniquePositions[vertexIndex]);
                        }
                    }
                }
            }
            return boundaryVertices;
        };

        const std::vector<glm::dvec3> leftBoundaryVertices = collectOpenBoundaryVertices(leftMesh);
        const std::vector<glm::dvec3> rightBoundaryVertices = collectOpenBoundaryVertices(rightMesh);
        double maximumSeamGapMeters = 0.0;
        for (const glm::dvec3& leftPosition : leftBoundaryVertices) {
            double nearestDistance = std::numeric_limits<double>::infinity();
            for (const glm::dvec3& rightPosition : rightBoundaryVertices) {
                nearestDistance = std::min(nearestDistance, glm::length(leftPosition - rightPosition));
            }
            maximumSeamGapMeters = std::max(maximumSeamGapMeters, nearestDistance);
        }

        // Merge both tiles verbatim and verify closed two-manifold topology, exact Euler number, and zero duplicates.
        DualContouringMesh mergedMesh{};
        mergedMesh.vertices = leftMesh.vertices;
        mergedMesh.triangleIndices = leftMesh.triangleIndices;
        const auto rightVertexOffset = static_cast<std::uint32_t>(mergedMesh.vertices.size());
        mergedMesh.vertices.insert(mergedMesh.vertices.end(), rightMesh.vertices.begin(), rightMesh.vertices.end());
        for (const std::uint32_t index : rightMesh.triangleIndices) {
            mergedMesh.triangleIndices.push_back(rightVertexOffset + index);
        }
        const WeldedManifoldMetrics mergedManifold = analyzeWeldedManifold(mergedMesh);
        const std::uint32_t combinedQuads = leftMesh.emittedQuadCount + rightMesh.emittedQuadCount;

        const bool passed =
            !leftBoundaryVertices.empty() && leftBoundaryVertices.size() == rightBoundaryVertices.size() &&
            maximumSeamGapMeters < 1.0e-12 && mergedManifold.isClosedTwoManifold &&
            mergedManifold.eulerCharacteristic == expectedEuler && combinedQuads == unifiedMesh.emittedQuadCount &&
            mergedManifold.signedVolumeCubicMeters > 0.0;
        std::printf("[dual-contouring] ghost-apron-stitch(%s) seamVertices=%zu/%zu maxSeamGap=%.3e m manifold=%d "
                    "euler=%lld quads=%u/%u\n",
                    label, leftBoundaryVertices.size(), rightBoundaryVertices.size(), maximumSeamGapMeters,
                    mergedManifold.isClosedTwoManifold ? 1 : 0,
                    static_cast<long long>(mergedManifold.eulerCharacteristic), combinedQuads,
                    unifiedMesh.emittedQuadCount);
        return passed;
    };

    // 1. Genus-1 rock arch (torus) straddling the shared seam x = 4.0 m between Tile (0,0) and Tile (1,0).
    const glm::dvec3 archCenter{tileWidthMeters, 0.0, 0.0};
    constexpr double majorRadiusMeters = 1.05;
    constexpr double minorRadiusMeters = 0.42;
    const auto archSignedDistance = [&](glm::dvec3 pointMeters) noexcept {
        const glm::dvec3 local = pointMeters - archCenter;
        const double ringDistance = std::hypot(local.x, local.y) - majorRadiusMeters;
        return std::hypot(ringDistance, local.z) - minorRadiusMeters;
    };
    const auto archNormal = [&](glm::dvec3 pointMeters) noexcept {
        const glm::dvec3 local = pointMeters - archCenter;
        const double planarLength = std::max(std::hypot(local.x, local.y), 1.0e-12);
        const glm::dvec3 ringPoint{local.x * (majorRadiusMeters / planarLength),
                                   local.y * (majorRadiusMeters / planarLength), 0.0};
        return glm::normalize(local - ringPoint);
    };

    // 2. Genus-0 horizontal cylinder capsule crossing the seam x = 4.0 m obliquely.
    const glm::dvec3 segmentStart{tileWidthMeters - 1.35, -0.25, -0.30};
    const glm::dvec3 segmentEnd{tileWidthMeters + 1.35, 0.30, 0.25};
    constexpr double capsuleRadiusMeters = 0.58;
    const auto capsuleSignedDistance = [&](glm::dvec3 pointMeters) noexcept {
        return computeDistancePointToSegmentMeters(pointMeters, segmentStart, segmentEnd) - capsuleRadiusMeters;
    };
    const auto capsuleNormal = [&](glm::dvec3 pointMeters) noexcept {
        const glm::dvec3 segment = segmentEnd - segmentStart;
        const double fraction =
            std::clamp(glm::dot(pointMeters - segmentStart, segment) / glm::dot(segment, segment), 0.0, 1.0);
        const glm::dvec3 offset = pointMeters - (segmentStart + fraction * segment);
        const double length = glm::length(offset);
        return length > 1.0e-12 ? (offset / length) : glm::dvec3{0.0, 1.0, 0.0};
    };

    return verifyTwoTileStitch("genus1-arch", 0, archSignedDistance, archNormal) &&
           verifyTwoTileStitch("genus0-cylinder", 2, capsuleSignedDistance, capsuleNormal);
}

[[nodiscard]] bool checkWatertightThreeDimensionalBrickApronStitching() {
    constexpr std::uint32_t interiorCells = 8U;
    constexpr std::uint32_t apronMargin = 1U;
    constexpr double cellSpacingMeters = 0.25;
    constexpr double brickEdgeMeters = static_cast<double>(interiorCells) * cellSpacingMeters;

    // Tilted overhanging arch torus straddling BOTH the horizontal seam x = 2.0 m and the vertical seam y = 0.0 m.
    const glm::dvec3 archCenter{brickEdgeMeters, 0.0, 0.0};
    constexpr double majorRadiusMeters = 0.88;
    constexpr double minorRadiusMeters = 0.34;
    const auto overhangTorusDistance = [&](glm::dvec3 pointMeters) noexcept {
        const glm::dvec3 local = pointMeters - archCenter;
        const double ringDistance = std::hypot(local.x, local.y) - majorRadiusMeters;
        return std::hypot(ringDistance, local.z) - minorRadiusMeters;
    };
    const auto overhangTorusNormal = [&](glm::dvec3 pointMeters) noexcept {
        const glm::dvec3 local = pointMeters - archCenter;
        const double planarLength = std::max(std::hypot(local.x, local.y), 1.0e-12);
        const glm::dvec3 ringPoint{local.x * (majorRadiusMeters / planarLength),
                                   local.y * (majorRadiusMeters / planarLength), 0.0};
        return glm::normalize(local - ringPoint);
    };

    const auto buildBrickMesh = [&](double originEastMeters, double originElevationMeters) {
        const DualContouringGridSpecification specification{
            .originMeters = glm::dvec3{originEastMeters - cellSpacingMeters, originElevationMeters - cellSpacingMeters,
                                       -1.0 - cellSpacingMeters},
            .cellSpacingMeters = cellSpacingMeters,
            .cellCountX = interiorCells + 2U * apronMargin,
            .cellCountY = interiorCells + 2U * apronMargin,
            .cellCountZ = interiorCells + 2U * apronMargin,
            .horizontalInteriorCellMargin = apronMargin,
            .verticalInteriorCellMargin = apronMargin,
            .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
            .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
            .clampVerticesToCells = true,
        };
        return extractDualContouringMesh(
            sampleHermiteScalarField(specification, overhangTorusDistance, overhangTorusNormal));
    };

    const std::array<DualContouringMesh, 4U> bricks{{
        buildBrickMesh(0.0, -brickEdgeMeters),
        buildBrickMesh(brickEdgeMeters, -brickEdgeMeters),
        buildBrickMesh(0.0, 0.0),
        buildBrickMesh(brickEdgeMeters, 0.0),
    }};

    const DualContouringGridSpecification unifiedSpecification{
        .originMeters = glm::dvec3{0.0, -brickEdgeMeters, -1.0},
        .cellSpacingMeters = cellSpacingMeters,
        .cellCountX = interiorCells * 2U,
        .cellCountY = interiorCells * 2U,
        .cellCountZ = interiorCells,
        .horizontalInteriorCellMargin = 0U,
        .verticalInteriorCellMargin = 0U,
        .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
        .clampVerticesToCells = true,
    };
    const DualContouringMesh unifiedMesh = extractDualContouringMesh(
        sampleHermiteScalarField(unifiedSpecification, overhangTorusDistance, overhangTorusNormal));

    DualContouringMesh mergedMesh{};
    std::uint32_t combinedQuads = 0U;
    std::uint32_t overhangVertexCount = 0U;
    for (const DualContouringMesh& brickMesh : bricks) {
        if (brickMesh.vertices.empty() || !verifyFiniteUnitNormals(brickMesh)) {
            std::printf("[dual-contouring] FAIL 3d-brick-apron empty or invalid brick mesh\n");
            return false;
        }
        for (const DualContouringVertex& vertex : brickMesh.vertices) {
            if (vertex.unitNormal.y < -0.35f) {
                ++overhangVertexCount;
            }
        }
        const auto vertexOffset = static_cast<std::uint32_t>(mergedMesh.vertices.size());
        mergedMesh.vertices.insert(mergedMesh.vertices.end(), brickMesh.vertices.begin(), brickMesh.vertices.end());
        for (const std::uint32_t triangleIndex : brickMesh.triangleIndices) {
            mergedMesh.triangleIndices.push_back(vertexOffset + triangleIndex);
        }
        combinedQuads += brickMesh.emittedQuadCount;
    }

    const WeldedManifoldMetrics mergedManifold = analyzeWeldedManifold(mergedMesh);
    const bool passed = mergedManifold.isClosedTwoManifold && mergedManifold.eulerCharacteristic == 0 &&
                        mergedManifold.signedVolumeCubicMeters > 0.0 && combinedQuads == unifiedMesh.emittedQuadCount &&
                        overhangVertexCount >= 16U;
    std::printf("[dual-contouring] 3d-brick-apron-stitch(2x2-overhang-torus) manifold=%d euler=%lld quads=%u/%u "
                "overhangVertices=%u\n",
                mergedManifold.isClosedTwoManifold ? 1 : 0, static_cast<long long>(mergedManifold.eulerCharacteristic),
                combinedQuads, unifiedMesh.emittedQuadCount, overhangVertexCount);
    return passed;
}

} // namespace

bool checkDualContouring() {
    const bool solverPassed = checkAnalyticalQuadricSolver();
    const bool filteringPassed = checkCreasedNormalsOutOfRangeTriangleFiltering();
    const bool saddlePassed = checkSyntheticPinchedFourCrossingSaddleGrids();
    const bool cubePassed = checkRotatedSharpCube();
    const bool spherePassed = checkSmoothSphere();
    const bool cliffPassed = checkOverhangCliffCavity();
    const bool bouldersPassed = checkProceduralRockBoulders();
    const bool ghostApronStitchPassed = checkWatertightGhostApronTileStitching();
    const bool threeDimensionalBrickApronPassed = checkWatertightThreeDimensionalBrickApronStitching();
    return solverPassed && filteringPassed && saddlePassed && cubePassed && spherePassed && cliffPassed &&
           bouldersPassed && ghostApronStitchPassed && threeDimensionalBrickApronPassed;
}

} // namespace derivean::engine::test
