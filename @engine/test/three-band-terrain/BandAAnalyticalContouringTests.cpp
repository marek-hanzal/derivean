#include "three-band-terrain/InternalThreeBandTestHelpers.hpp"
#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "analytical-contouring/constant/AnalyticalContouringConstants.hpp"
#include "analytical-contouring/fn/BuildAnalyticalHermiteGrid.hpp"
#include "analytical-contouring/fn/EvaluateAnalyticalStratifiedField.hpp"
#include "analytical-contouring/fn/SolveAnalyticalPlaneQuadric.hpp"
#include "dual-contouring/fn/ExtractDualContouringMesh.hpp"
#include "dual-contouring/fn/SampleHermiteScalarField.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::analyticalContouring;
using namespace derivean::engine::dualContouring;
using threeBandDetail::encodeVertexPosition;
using threeBandDetail::enforceReleaseLatencyBudget;
using threeBandDetail::makeAxisAlignedBoxSolid;

[[nodiscard]] bool verifyMeshesBitwiseIdentical(const DualContouringMesh& firstMesh,
                                                const DualContouringMesh& secondMesh) noexcept {
    if (firstMesh.dualCellVertexCount != secondMesh.dualCellVertexCount ||
        firstMesh.emittedQuadCount != secondMesh.emittedQuadCount ||
        firstMesh.clampedCellCount != secondMesh.clampedCellCount ||
        firstMesh.vertices.size() != secondMesh.vertices.size() ||
        firstMesh.triangleIndices != secondMesh.triangleIndices) {
        return false;
    }
    for (std::size_t vertexIndex = 0U; vertexIndex < firstMesh.vertices.size(); ++vertexIndex) {
        if (encodeVertexPosition(firstMesh.vertices[vertexIndex].positionMeters) !=
                encodeVertexPosition(secondMesh.vertices[vertexIndex].positionMeters) ||
            encodeVertexPosition(firstMesh.vertices[vertexIndex].unitNormal) !=
                encodeVertexPosition(secondMesh.vertices[vertexIndex].unitNormal)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool checkAnalyticalMultiPlaneCornerAcrossScales() {
    const glm::dvec3 beddingNormal = glm::normalize(glm::dvec3{0.22, 1.0, -0.15});
    const glm::dvec3 firstCleavageNormal = glm::normalize(glm::dvec3{0.92, 0.14, 0.36});
    const glm::dvec3 secondCleavageNormal = glm::normalize(glm::dvec3{-0.28, 0.10, 0.95});

    for (const double cellSpacingMeters : {0.25, 16.0, 64.0}) {
        const glm::dvec3 cellMinimumMeters{cellSpacingMeters * 2.0, cellSpacingMeters * 1.0, cellSpacingMeters * 3.0};
        const glm::dvec3 cellMaximumMeters = cellMinimumMeters + glm::dvec3{cellSpacingMeters};
        const glm::dvec3 exactCornerMeters = cellMinimumMeters + glm::dvec3{0.63, 0.57, 0.41} * cellSpacingMeters;

        const std::array<AnalyticalHalfSpacePlane, 3> planes{
            AnalyticalHalfSpacePlane{.anchorPointMeters = exactCornerMeters, .outwardUnitNormal = beddingNormal},
            AnalyticalHalfSpacePlane{.anchorPointMeters = exactCornerMeters, .outwardUnitNormal = firstCleavageNormal},
            AnalyticalHalfSpacePlane{.anchorPointMeters = exactCornerMeters, .outwardUnitNormal = secondCleavageNormal},
        };
        const QuadricSolution directSolution =
            solveAnalyticalPlaneQuadric(planes, cellMinimumMeters, cellMaximumMeters);
        const double directErrorMeters = glm::length(directSolution.positionMeters - exactCornerMeters);

        AnalyticalStratifiedField cornerField{};
        cornerField.solidBlocks.push_back(AnalyticalConvexSolid{
            .boundaryPlanes =
                {
                    planes[0],
                    planes[1],
                    planes[2],
                    AnalyticalHalfSpacePlane{.anchorPointMeters =
                                                 exactCornerMeters - 4.0 * cellSpacingMeters * beddingNormal,
                                             .outwardUnitNormal = -beddingNormal},
                    AnalyticalHalfSpacePlane{.anchorPointMeters =
                                                 exactCornerMeters - 4.0 * cellSpacingMeters * firstCleavageNormal,
                                             .outwardUnitNormal = -firstCleavageNormal},
                    AnalyticalHalfSpacePlane{.anchorPointMeters =
                                                 exactCornerMeters - 4.0 * cellSpacingMeters * secondCleavageNormal,
                                             .outwardUnitNormal = -secondCleavageNormal},
                },
        });

        const DualContouringGridSpecification specification{
            .originMeters = cellMinimumMeters - glm::dvec3{cellSpacingMeters * 2.0},
            .cellSpacingMeters = cellSpacingMeters,
            .cellCountX = 6U,
            .cellCountY = 6U,
            .cellCountZ = 6U,
            .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
            .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
            .clampVerticesToCells = false,
        };
        const AnalyticalContouringResult analyticalResult = extractAnalyticalStratifiedMesh(specification, cornerField);

        double nearestAnalyticalErrorMeters = std::numeric_limits<double>::infinity();
        for (const DualContouringVertex& vertex : analyticalResult.mesh.vertices) {
            nearestAnalyticalErrorMeters = std::min(nearestAnalyticalErrorMeters,
                                                    glm::length(glm::dvec3(vertex.positionMeters) - exactCornerMeters));
        }

        const double smoothedStepMeters = 0.35 * cellSpacingMeters;
        const auto evaluateSignedDistance = [&](glm::dvec3 pointMeters) {
            return evaluateAnalyticalStratifiedSignedDistanceMeters(cornerField, pointMeters);
        };
        const auto evaluateSmoothedNormal = [&](glm::dvec3 pointMeters) {
            return glm::dvec3{
                evaluateSignedDistance(pointMeters + glm::dvec3{smoothedStepMeters, 0.0, 0.0}) -
                    evaluateSignedDistance(pointMeters - glm::dvec3{smoothedStepMeters, 0.0, 0.0}),
                evaluateSignedDistance(pointMeters + glm::dvec3{0.0, smoothedStepMeters, 0.0}) -
                    evaluateSignedDistance(pointMeters - glm::dvec3{0.0, smoothedStepMeters, 0.0}),
                evaluateSignedDistance(pointMeters + glm::dvec3{0.0, 0.0, smoothedStepMeters}) -
                    evaluateSignedDistance(pointMeters - glm::dvec3{0.0, 0.0, smoothedStepMeters}),
            };
        };
        const DualContouringMesh finiteDifferenceMesh = extractDualContouringMesh(
            sampleHermiteScalarField(specification, evaluateSignedDistance, evaluateSmoothedNormal));
        double nearestFiniteDifferenceErrorMeters = std::numeric_limits<double>::infinity();
        for (const DualContouringVertex& vertex : finiteDifferenceMesh.vertices) {
            nearestFiniteDifferenceErrorMeters = std::min(
                nearestFiniteDifferenceErrorMeters, glm::length(glm::dvec3(vertex.positionMeters) - exactCornerMeters));
        }

        const double floatCoordinateScale = std::max(1.0, glm::length(exactCornerMeters));
        const double floatMeshToleranceMeters = std::max(1.0e-5, 4.0e-7 * floatCoordinateScale);
        if (directSolution.effectiveRank != 3U || directErrorMeters >= 1.0e-11 ||
            nearestAnalyticalErrorMeters >= floatMeshToleranceMeters ||
            !(nearestFiniteDifferenceErrorMeters > nearestAnalyticalErrorMeters * 100.0)) {
            std::printf("[three-band-terrain] FAIL Band A scale=%.2f m directError=%.3e analyticalError=%.3e "
                        "finiteDiffError=%.3e\n",
                        cellSpacingMeters, directErrorMeters, nearestAnalyticalErrorMeters,
                        nearestFiniteDifferenceErrorMeters);
            return false;
        }
        std::printf("[three-band-terrain] Band A scale=%5.2f m | directQuadricError=%.2e m analyticalError=%.2e m "
                    "finiteDiffError=%.3f m\n",
                    cellSpacingMeters, directErrorMeters, nearestAnalyticalErrorMeters,
                    nearestFiniteDifferenceErrorMeters);
    }
    return true;
}

[[nodiscard]] bool checkSteppedOverhangSpanAndBrickLatency() {
    AnalyticalStratifiedField spanField{};
    spanField.solidBlocks.push_back(makeAxisAlignedBoxSolid({0.0, 0.0, 0.0}, {16.0, 5.0, 16.0}));
    spanField.solidBlocks.push_back(makeAxisAlignedBoxSolid({0.0, 5.0, 0.0}, {10.5, 9.0, 16.0}));
    spanField.solidBlocks.push_back(makeAxisAlignedBoxSolid({0.0, 9.0, 0.0}, {14.5, 13.0, 16.0}));
    spanField.voidCavities.push_back(makeAxisAlignedBoxSolid({3.5, 1.5, 4.5}, {16.5, 8.5, 11.5}));

    const DualContouringGridSpecification brickSpecification{
        .originMeters = glm::dvec3{-1.0, -1.0, -1.0},
        .cellSpacingMeters = 1.0,
        .cellCountX = defaultAnalyticalBrickCellSide + 2U * defaultAnalyticalBrickGhostMargin,
        .cellCountY = defaultAnalyticalBrickCellSide + 2U * defaultAnalyticalBrickGhostMargin,
        .cellCountZ = defaultAnalyticalBrickCellSide + 2U * defaultAnalyticalBrickGhostMargin,
        .horizontalInteriorCellMargin = defaultAnalyticalBrickGhostMargin,
        .verticalInteriorCellMargin = defaultAnalyticalBrickGhostMargin,
        .relativeSingularValueThreshold = defaultQuadricRelativeSingularValueThreshold,
        .creaseSplitAngleDegrees = defaultCreaseNormalSplitAngleDegrees,
        .clampVerticesToCells = true,
    };

    core::WorkQueue singleThreadQueue{1U};
    core::WorkQueue fourThreadQueue{4U};

    const auto startTime = std::chrono::steady_clock::now();
    const AnalyticalContouringResult singleThreadResult =
        extractAnalyticalStratifiedMesh(brickSpecification, spanField, &singleThreadQueue);
    const double brickMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count();

    const AnalyticalContouringResult fourThreadResult =
        extractAnalyticalStratifiedMesh(brickSpecification, spanField, &fourThreadQueue);

    std::uint32_t overhangCeilingTriangleCount = 0U;
    std::uint32_t benchTopTriangleCount = 0U;
    const std::size_t triangleCount = singleThreadResult.mesh.triangleIndices.size() / 3U;
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const auto& vertexZero =
            singleThreadResult.mesh.vertices[singleThreadResult.mesh.triangleIndices[triangleIndex * 3U]];
        const auto& vertexOne =
            singleThreadResult.mesh.vertices[singleThreadResult.mesh.triangleIndices[triangleIndex * 3U + 1U]];
        const auto& vertexTwo =
            singleThreadResult.mesh.vertices[singleThreadResult.mesh.triangleIndices[triangleIndex * 3U + 2U]];
        const glm::dvec3 crossProduct =
            glm::cross(glm::dvec3(vertexOne.positionMeters) - glm::dvec3(vertexZero.positionMeters),
                       glm::dvec3(vertexTwo.positionMeters) - glm::dvec3(vertexZero.positionMeters));
        const double crossLength = glm::length(crossProduct);
        if (crossLength <= 1.0e-9) {
            continue;
        }
        const glm::dvec3 unitNormal = crossProduct / crossLength;
        if (unitNormal.y < -0.95) {
            ++overhangCeilingTriangleCount;
        } else if (unitNormal.y > 0.95) {
            ++benchTopTriangleCount;
        }
    }

    const bool bitwiseDeterministic = verifyMeshesBitwiseIdentical(singleThreadResult.mesh, fourThreadResult.mesh);
    const bool latencyWithinBudget = !enforceReleaseLatencyBudget || brickMilliseconds < 5.0;
    const bool passed = bitwiseDeterministic && overhangCeilingTriangleCount >= 12U && benchTopTriangleCount >= 12U &&
                        singleThreadResult.maximumQuadricResidualSquareMeters < 1.0e-8 && latencyWithinBudget;
    std::printf("[three-band-terrain] Band A span-brick | triangles=%zu benchTops=%u overhangCeilings=%u "
                "maxResidualSq=%.2e m^2 time=%.2f ms 1T==4T=%s\n",
                triangleCount, benchTopTriangleCount, overhangCeilingTriangleCount,
                singleThreadResult.maximumQuadricResidualSquareMeters, brickMilliseconds,
                bitwiseDeterministic ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool checkBandAAnalyticalContouring() {
    return checkAnalyticalMultiPlaneCornerAcrossScales() && checkSteppedOverhangSpanAndBrickLatency();
}

} // namespace derivean::engine::test
