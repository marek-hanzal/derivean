#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "analytical-contouring/fn/BuildAnalyticalHermiteGrid.hpp"
#include "analytical-contouring/fn/EvaluateAnalyticalStratifiedField.hpp"
#include "analytical-contouring/fn/SolveAnalyticalPlaneQuadric.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::analyticalContouring;
using namespace derivean::engine::breaklineMeshlets;
using namespace derivean::engine::dualContouring;

[[nodiscard]] CompiledStratigraphicShellBlock buildStackedWallBlock() noexcept {
    CompiledStratigraphicShellBlock rawBlock{};
    rawBlock.shellDepthAndTransitionMeters = glm::vec4{6.0f, 3000.0f, 3300.0f, 54000.0f};
    rawBlock.farTransitionAndElevationBoundsMeters = glm::vec4{60000.0f, 0.0f, 40.0f, 0.0f};
    rawBlock.horizonCount = 4U;
    rawBlock.horizons[0].elevationRecessionAndCementation = {0.0f, 10.0f, 0.0f, 0.88f};
    rawBlock.horizons[1].elevationRecessionAndCementation = {10.0f, 18.0f, 2.0f, 0.72f};
    rawBlock.horizons[2].elevationRecessionAndCementation = {18.0f, 28.0f, 6.0f, 0.28f};
    rawBlock.horizons[3].elevationRecessionAndCementation = {28.0f, 40.0f, 0.0f, 0.94f};
    return sanitizeCompiledStratigraphicShellBlock(rawBlock);
}

[[nodiscard]] std::uint32_t countBuriedTrianglesNearBeddingSeam(const DualContouringMesh& mesh,
                                                                double beddingElevationMeters,
                                                                double interiorThresholdEastMeters) noexcept {
    std::uint32_t buriedCount = 0U;
    const std::size_t triangleCount = mesh.triangleIndices.size() / 3U;
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const glm::vec3 first = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U]].positionMeters;
        const glm::vec3 second = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 1U]].positionMeters;
        const glm::vec3 third = mesh.vertices[mesh.triangleIndices[triangleIndex * 3U + 2U]].positionMeters;
        const glm::vec3 centroid = (first + second + third) * (1.0f / 3.0f);
        if (static_cast<double>(centroid.x) < interiorThresholdEastMeters &&
            std::abs(static_cast<double>(centroid.y) - beddingElevationMeters) < 0.75) {
            ++buriedCount;
        }
    }
    return buriedCount;
}

} // namespace

bool checkBandAInternalBeddingCsg() {
    const CompiledStratigraphicShellBlock shellBlock = buildStackedWallBlock();
    const AnalyticalStratifiedField wallField =
        buildStratifiedWallAnalyticalField(shellBlock, {0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, 24.0, 32.0);

    // 1. Interior point sitting squarely on shared internal bedding seam y = 10.0 m must classify as strictly solid.
    const double seamInteriorDistanceMeters =
        evaluateAnalyticalStratifiedSignedDistanceMeters(wallField, {-6.0, 10.0, 0.0});
    const bool seamPointIsStrictlySolid = isSignedDistanceSolid(seamInteriorDistanceMeters);

    // 2. Horizontal grazing edge crossing [(-6, 10, 0), (+2, 10, 0)] must exit cleanly at (-2, 10, 0) with (+1, 0, 0).
    const HermiteEdgeCrossing forwardCrossing =
        intersectSegmentWithAnalyticalStratifiedField(wallField, {-6.0, 10.0, 0.0}, {2.0, 10.0, 0.0});
    const HermiteEdgeCrossing reverseCrossing =
        intersectSegmentWithAnalyticalStratifiedField(wallField, {2.0, 10.0, 0.0}, {-6.0, 10.0, 0.0});
    const double forwardPositionErrorMeters = glm::length(forwardCrossing.positionMeters - glm::dvec3{-2.0, 10.0, 0.0});
    const double reversePositionErrorMeters = glm::length(reverseCrossing.positionMeters - glm::dvec3{-2.0, 10.0, 0.0});
    const bool grazingEdgeExact = forwardCrossing.valid && reverseCrossing.valid &&
                                  forwardPositionErrorMeters < 1.0e-5 && reversePositionErrorMeters < 1.0e-5 &&
                                  glm::dot(forwardCrossing.unitNormal, glm::dvec3{1.0, 0.0, 0.0}) > 0.999999 &&
                                  glm::dot(reverseCrossing.unitNormal, glm::dvec3{1.0, 0.0, 0.0}) > 0.999999;

    // 3. Lattice-aligned grid (origin.y = -2.0, spacing = 2.0 hits y = 10.0, 18.0, 28.0 exactly) must emit 0 buried
    // phantom sheets inside x < -2.5 m and preserve consistent exterior surface topology under a +0.13 m origin shift.
    const DualContouringGridSpecification alignedSpecification{
        .originMeters = glm::dvec3{-10.0, -2.0, -6.0},
        .cellSpacingMeters = 2.0,
        .cellCountX = 8U,
        .cellCountY = 22U,
        .cellCountZ = 6U,
        .clampVerticesToCells = false,
    };
    DualContouringGridSpecification shiftedSpecification = alignedSpecification;
    shiftedSpecification.originMeters += glm::dvec3{0.0, 0.13, 0.0};

    const AnalyticalContouringResult alignedResult = extractAnalyticalStratifiedMesh(alignedSpecification, wallField);
    const AnalyticalContouringResult shiftedResult = extractAnalyticalStratifiedMesh(shiftedSpecification, wallField);

    const std::uint32_t buriedSeam10Count = countBuriedTrianglesNearBeddingSeam(alignedResult.mesh, 10.0, -2.5);
    const std::uint32_t buriedSeam18Count = countBuriedTrianglesNearBeddingSeam(alignedResult.mesh, 18.0, -6.5);
    const std::uint32_t buriedSeam28Count = countBuriedTrianglesNearBeddingSeam(alignedResult.mesh, 28.0, -6.5);
    const std::size_t alignedTriangles = alignedResult.mesh.triangleIndices.size() / 3U;
    const std::size_t shiftedTriangles = shiftedResult.mesh.triangleIndices.size() / 3U;
    const std::size_t triangleDelta = alignedTriangles > shiftedTriangles ? (alignedTriangles - shiftedTriangles)
                                                                          : (shiftedTriangles - alignedTriangles);
    const bool consistentTopology = alignedTriangles > 0U && shiftedTriangles > 0U && triangleDelta <= 48U;

    const bool passed = seamPointIsStrictlySolid && grazingEdgeExact && buriedSeam10Count == 0U &&
                        buriedSeam18Count == 0U && buriedSeam28Count == 0U && consistentTopology &&
                        alignedResult.maximumQuadricResidualSquareMeters < 1.0e-8;
    std::printf("[three-band-terrain] Band A internal CSG | seamDist=%.3e grazingErr=%.2e m buried=(%u,%u,%u) "
                "alignedTris=%zu shiftedTris=%zu\n",
                seamInteriorDistanceMeters, std::max(forwardPositionErrorMeters, reversePositionErrorMeters),
                buriedSeam10Count, buriedSeam18Count, buriedSeam28Count, alignedTriangles, shiftedTriangles);
    return passed;
}

} // namespace derivean::engine::test
