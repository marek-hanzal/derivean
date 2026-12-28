#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::breaklineMeshlets;

[[nodiscard]] bool checkPlanarBasinAndObliqueBreaklineFidelity() {
    StratifiedReliefTileInput planarTile{
        .gridPointCountEast = 33U,
        .gridPointCountSouth = 33U,
        .originEastMeters = 3000.0,
        .originSouthMeters = 0.0,
        .nodeSpacingMeters = defaultMesoscaleTileSpacingMeters,
        .surfaceElevationMeters = std::vector<double>(33U * 33U, 0.0),
    };
    for (std::uint32_t southIndex = 0U; southIndex < 33U; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 33U; ++eastIndex) {
            const double eastMeters = planarTile.originEastMeters + static_cast<double>(eastIndex) * 16.0;
            const double southMeters = planarTile.originSouthMeters + static_cast<double>(southIndex) * 16.0;
            planarTile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 33U + eastIndex] =
                12.0 + 0.015 * (eastMeters - 3000.0) - 0.010 * southMeters;
        }
    }
    BreaklineMeshletCompileOptions planarOptions{};
    planarOptions.boundaryStitch.westBorderStepCells = 2U;
    planarOptions.boundaryStitch.eastBorderStepCells = 2U;
    planarOptions.boundaryStitch.northBorderStepCells = 2U;
    planarOptions.boundaryStitch.southBorderStepCells = 2U;
    const BreaklineAlignedMeshlet planarMeshlet = compileBreaklineAlignedMeshlet(planarTile, planarOptions);
    const double planarReductionFraction =
        1.0 - static_cast<double>(planarMeshlet.finalTriangleCount) /
                  static_cast<double>(std::max(1U, planarMeshlet.initialTriangleCount));

    StratifiedReliefTileInput obliqueTile{
        .gridPointCountEast = 33U,
        .gridPointCountSouth = 33U,
        .originEastMeters = 10000.0,
        .originSouthMeters = 4000.0,
        .nodeSpacingMeters = defaultMesoscaleTileSpacingMeters,
        .surfaceElevationMeters = std::vector<double>(33U * 33U, 0.0),
    };
    const double lineSlope = 0.5;
    const double crestInterceptSouthMeters = 4120.0;
    const double rampWidthSouthMeters = 48.0;
    for (std::uint32_t southIndex = 0U; southIndex < 33U; ++southIndex) {
        const double southMeters = obliqueTile.originSouthMeters + static_cast<double>(southIndex) * 16.0;
        for (std::uint32_t eastIndex = 0U; eastIndex < 33U; ++eastIndex) {
            const double localEast = static_cast<double>(eastIndex) * 16.0;
            const double crestSouthMeters = crestInterceptSouthMeters + lineSlope * localEast;
            const double rampFraction = std::clamp((southMeters - crestSouthMeters) / rampWidthSouthMeters, 0.0, 1.0);
            obliqueTile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 33U + eastIndex] =
                200.0 * (1.0 - rampFraction);
        }
    }
    obliqueTile.explicitBreaklines = {
        BreaklineFeatureSegment{
            .startEastMeters = 10000.0,
            .startSouthMeters = crestInterceptSouthMeters,
            .endEastMeters = 10512.0,
            .endSouthMeters = crestInterceptSouthMeters + lineSlope * 512.0,
            .startElevationMeters = 200.0,
            .endElevationMeters = 200.0,
            .hasExplicitElevation = true,
            .featureKind = BreaklineFeatureKind::DiscontinuityCrest,
            .penaltyWeight = defaultBreaklineQuadricPenaltyWeight,
        },
        BreaklineFeatureSegment{
            .startEastMeters = 10000.0,
            .startSouthMeters = crestInterceptSouthMeters + rampWidthSouthMeters,
            .endEastMeters = 10512.0,
            .endSouthMeters = crestInterceptSouthMeters + rampWidthSouthMeters + lineSlope * 512.0,
            .startElevationMeters = 0.0,
            .endElevationMeters = 0.0,
            .hasExplicitElevation = true,
            .featureKind = BreaklineFeatureKind::DiscontinuityToe,
            .penaltyWeight = defaultBreaklineQuadricPenaltyWeight,
        },
    };

    const BreaklineAlignedMeshlet obliqueMeshlet = compileBreaklineAlignedMeshlet(obliqueTile);
    double maximumCrestEdgeErrorMeters = 0.0;
    std::uint32_t verifiedCrestVertices = 0U;
    for (const BreaklineMeshletVertex& vertex : obliqueMeshlet.vertices) {
        if ((vertex.breaklineFeatureMask & static_cast<std::uint8_t>(BreaklineFeatureKind::DiscontinuityCrest)) != 0U) {
            const double localEast = static_cast<double>(vertex.positionMeters.x) - obliqueTile.originEastMeters;
            const double expectedCrestSouth = crestInterceptSouthMeters + lineSlope * localEast;
            const double perpendicularDeviation =
                std::abs(static_cast<double>(vertex.positionMeters.z) - expectedCrestSouth) /
                std::hypot(1.0, lineSlope);
            const double elevationDeviation = std::abs(static_cast<double>(vertex.positionMeters.y) - 200.0);
            maximumCrestEdgeErrorMeters =
                std::max({maximumCrestEdgeErrorMeters, perpendicularDeviation, elevationDeviation});
            ++verifiedCrestVertices;
        }
    }

    const double obliqueReductionFraction =
        1.0 - static_cast<double>(obliqueMeshlet.finalTriangleCount) /
                  static_cast<double>(std::max(1U, obliqueMeshlet.initialTriangleCount));

    const bool passed = planarReductionFraction >= 0.75 && verifiedCrestVertices >= 2U &&
                        maximumCrestEdgeErrorMeters < 0.05 && obliqueMeshlet.steepWallTriangleCount > 0U &&
                        !obliqueMeshlet.lockedBreaklineEdges.empty() && obliqueReductionFraction >= 0.50;
    std::printf("[three-band-terrain] Band B quadric | planarReduction=%.1f%% (%u->%u) obliqueReduction=%.1f%% "
                "scarpError=%.4f m steepWallTris=%u breaklineEdges=%zu\n",
                planarReductionFraction * 100.0, planarMeshlet.initialTriangleCount, planarMeshlet.finalTriangleCount,
                obliqueReductionFraction * 100.0, maximumCrestEdgeErrorMeters, obliqueMeshlet.steepWallTriangleCount,
                obliqueMeshlet.lockedBreaklineEdges.size());
    return passed;
}

[[nodiscard]] bool checkBorderRibbonBreaklineNoFoldover() {
    // 36.87-degree (slope = 0.75) ridge breakline crossing directly across a coarse northBorderStepCells = 4 ribbon:
    // snap guard must reject any move inverting conformal ribbon fan triangles (0 triangles with normal.y <= 0).
    StratifiedReliefTileInput ribbonTile{
        .gridPointCountEast = 33U,
        .gridPointCountSouth = 33U,
        .originEastMeters = 12000.0,
        .originSouthMeters = 8000.0,
        .nodeSpacingMeters = defaultMesoscaleTileSpacingMeters,
        .surfaceElevationMeters = std::vector<double>(33U * 33U, 0.0),
    };
    const double ridgeSlope = 0.75;
    for (std::uint32_t southIndex = 0U; southIndex < 33U; ++southIndex) {
        const double localSouth = static_cast<double>(southIndex) * 16.0;
        for (std::uint32_t eastIndex = 0U; eastIndex < 33U; ++eastIndex) {
            const double localEast = static_cast<double>(eastIndex) * 16.0;
            const double distanceToRidgeMeters =
                std::abs(localSouth - (8.0 + ridgeSlope * localEast)) / std::hypot(1.0, ridgeSlope);
            ribbonTile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 33U + eastIndex] =
                std::max(0.0, 140.0 - 1.5 * distanceToRidgeMeters);
        }
    }
    ribbonTile.explicitBreaklines.push_back(BreaklineFeatureSegment{
        .startEastMeters = 12000.0,
        .startSouthMeters = 8008.0,
        .endEastMeters = 12512.0,
        .endSouthMeters = 8008.0 + ridgeSlope * 512.0,
        .startElevationMeters = 140.0,
        .endElevationMeters = 140.0,
        .hasExplicitElevation = true,
        .featureKind = BreaklineFeatureKind::RidgeCrest,
        .penaltyWeight = defaultBreaklineQuadricPenaltyWeight,
    });

    BreaklineMeshletCompileOptions ribbonOptions{};
    ribbonOptions.boundaryStitch.northBorderStepCells = 4U;
    const BreaklineAlignedMeshlet ribbonMeshlet = compileBreaklineAlignedMeshlet(ribbonTile, ribbonOptions);

    std::uint32_t invertedTriangleCount = 0U;
    double minimumTriangleNormalY = 1.0e9;
    const std::size_t triangleCount = ribbonMeshlet.triangleIndices.size() / 3U;
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const glm::dvec3 first(
            ribbonMeshlet.vertices[ribbonMeshlet.triangleIndices[triangleIndex * 3U]].positionMeters);
        const glm::dvec3 second(
            ribbonMeshlet.vertices[ribbonMeshlet.triangleIndices[triangleIndex * 3U + 1U]].positionMeters);
        const glm::dvec3 third(
            ribbonMeshlet.vertices[ribbonMeshlet.triangleIndices[triangleIndex * 3U + 2U]].positionMeters);
        const glm::dvec3 areaNormal = glm::cross(second - first, third - first);
        minimumTriangleNormalY = std::min(minimumTriangleNormalY, areaNormal.y);
        if (areaNormal.y <= 0.0) {
            ++invertedTriangleCount;
        }
    }

    const bool passed = triangleCount > 0U && invertedTriangleCount == 0U;
    std::printf("[three-band-terrain] Band B border-ribbon guard | tris=%zu invertedTris=%u minAreaNormalY=%.2f\n",
                triangleCount, invertedTriangleCount, minimumTriangleNormalY);
    return passed;
}

} // namespace

bool checkBandBBreaklineMeshlets() {
    return checkPlanarBasinAndObliqueBreaklineFidelity() && checkBorderRibbonBreaklineNoFoldover();
}

} // namespace derivean::engine::test
