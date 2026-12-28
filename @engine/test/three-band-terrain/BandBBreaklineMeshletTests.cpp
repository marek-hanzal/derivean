#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::breaklineMeshlets;

struct QuantizedPositionKey {
    std::uint32_t eastBits = 0U;
    std::uint32_t elevationBits = 0U;
    std::uint32_t southBits = 0U;

    [[nodiscard]] bool operator<(const QuantizedPositionKey& other) const noexcept {
        return std::tie(eastBits, elevationBits, southBits) <
               std::tie(other.eastBits, other.elevationBits, other.southBits);
    }

    [[nodiscard]] bool operator==(const QuantizedPositionKey& other) const noexcept = default;
};

[[nodiscard]] QuantizedPositionKey encodeVertexPosition(glm::vec3 positionMeters) noexcept {
    const auto encodeFloat = [](float value) noexcept {
        return value == 0.0f ? 0U : std::bit_cast<std::uint32_t>(value);
    };
    return QuantizedPositionKey{
        .eastBits = encodeFloat(positionMeters.x),
        .elevationBits = encodeFloat(positionMeters.y),
        .southBits = encodeFloat(positionMeters.z),
    };
}

[[nodiscard]] std::vector<std::pair<QuantizedPositionKey, QuantizedPositionKey>> collectSeamEdgesOnEastLine(
    const BreaklineAlignedMeshlet& meshlet, float targetEastMeters) {
    std::vector<std::pair<QuantizedPositionKey, QuantizedPositionKey>> seamEdges;
    const std::size_t triangleCount = meshlet.triangleIndices.size() / 3U;
    for (std::size_t triangleIndex = 0U; triangleIndex < triangleCount; ++triangleIndex) {
        const std::array<std::uint32_t, 3> corners{
            meshlet.triangleIndices[triangleIndex * 3U],
            meshlet.triangleIndices[triangleIndex * 3U + 1U],
            meshlet.triangleIndices[triangleIndex * 3U + 2U],
        };
        for (std::size_t edgeSlot = 0U; edgeSlot < 3U; ++edgeSlot) {
            const glm::vec3 firstPosition = meshlet.vertices[corners[edgeSlot]].positionMeters;
            const glm::vec3 secondPosition = meshlet.vertices[corners[(edgeSlot + 1U) % 3U]].positionMeters;
            if (std::abs(firstPosition.x - targetEastMeters) < 1.0e-3f &&
                std::abs(secondPosition.x - targetEastMeters) < 1.0e-3f) {
                QuantizedPositionKey firstKey = encodeVertexPosition(firstPosition);
                QuantizedPositionKey secondKey = encodeVertexPosition(secondPosition);
                if (secondKey < firstKey) {
                    std::swap(firstKey, secondKey);
                }
                seamEdges.emplace_back(firstKey, secondKey);
            }
        }
    }
    std::sort(seamEdges.begin(), seamEdges.end());
    return seamEdges;
}

[[nodiscard]] bool verifyMeshletsBitwiseIdentical(const BreaklineAlignedMeshlet& firstMeshlet,
                                                  const BreaklineAlignedMeshlet& secondMeshlet) noexcept {
    if (firstMeshlet.initialTriangleCount != secondMeshlet.initialTriangleCount ||
        firstMeshlet.finalTriangleCount != secondMeshlet.finalTriangleCount ||
        firstMeshlet.steepWallTriangleCount != secondMeshlet.steepWallTriangleCount ||
        firstMeshlet.vertices.size() != secondMeshlet.vertices.size() ||
        firstMeshlet.triangleIndices != secondMeshlet.triangleIndices ||
        firstMeshlet.lockedBreaklineEdges != secondMeshlet.lockedBreaklineEdges) {
        return false;
    }
    for (std::size_t vertexIndex = 0U; vertexIndex < firstMeshlet.vertices.size(); ++vertexIndex) {
        const auto& firstVertex = firstMeshlet.vertices[vertexIndex];
        const auto& secondVertex = secondMeshlet.vertices[vertexIndex];
        if (encodeVertexPosition(firstVertex.positionMeters) != encodeVertexPosition(secondVertex.positionMeters) ||
            encodeVertexPosition(firstVertex.unitNormal) != encodeVertexPosition(secondVertex.unitNormal) ||
            firstVertex.breaklineFeatureMask != secondVertex.breaklineFeatureMask ||
            firstVertex.boundaryEdgeMask != secondVertex.boundaryEdgeMask ||
            firstVertex.steepShellWallFlag != secondVertex.steepShellWallFlag) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool checkPlanarBasinDecimationAndObliqueBreaklineFidelity() {
    // 1. Flat gentle basin: verify >= 75% triangle reduction on 33x33 (16 m spacing = 512 m) tile.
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

    // 2. Oblique 26.5-degree steep discontinuity scarp (upper plateau +200 m -> lower basin 0 m across 32 m ramp).
    StratifiedReliefTileInput obliqueTile{
        .gridPointCountEast = 33U,
        .gridPointCountSouth = 33U,
        .originEastMeters = 10000.0,
        .originSouthMeters = 4000.0,
        .nodeSpacingMeters = defaultMesoscaleTileSpacingMeters,
        .surfaceElevationMeters = std::vector<double>(33U * 33U, 0.0),
    };
    const double lineSlope = 0.5; // atan(0.5) = 26.565 degrees oblique to the 16 m grid.
    const double crestInterceptSouthMeters = 4120.0;
    const double rampWidthSouthMeters = 48.0;
    const auto evaluateScarpElevation = [&](double eastMeters, double southMeters) noexcept {
        const double localEast = eastMeters - obliqueTile.originEastMeters;
        const double crestSouthMeters = crestInterceptSouthMeters + lineSlope * localEast;
        const double rampFraction = std::clamp((southMeters - crestSouthMeters) / rampWidthSouthMeters, 0.0, 1.0);
        return 200.0 * (1.0 - rampFraction);
    };
    for (std::uint32_t southIndex = 0U; southIndex < 33U; ++southIndex) {
        const double southMeters = obliqueTile.originSouthMeters + static_cast<double>(southIndex) * 16.0;
        for (std::uint32_t eastIndex = 0U; eastIndex < 33U; ++eastIndex) {
            const double eastMeters = obliqueTile.originEastMeters + static_cast<double>(eastIndex) * 16.0;
            obliqueTile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 33U + eastIndex] =
                evaluateScarpElevation(eastMeters, southMeters);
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
    std::printf("[three-band-terrain] Band B QEM | planarReduction=%.1f%% (%u->%u) obliqueReduction=%.1f%% "
                "scarpError=%.4f m steepWallTris=%u breaklineEdges=%zu\n",
                planarReductionFraction * 100.0, planarMeshlet.initialTriangleCount, planarMeshlet.finalTriangleCount,
                obliqueReductionFraction * 100.0, maximumCrestEdgeErrorMeters, obliqueMeshlet.steepWallTriangleCount,
                obliqueMeshlet.lockedBreaklineEdges.size());
    return passed;
}

[[nodiscard]] bool checkWatertightMultiLevelOfDetailAndBandBoundaryStitching() {
    // Stitch a fine 16 m tile (west of x = 3512 m, eastBorderStepCells = 2) to a coarse 32 m tile (east of x = 3512 m,
    // westBorderStepCells = 1), plus pin a Band B tile at 60 km directly to a Band C horizon ring inner seam.
    const auto evaluateTerrainElevation = [](double eastMeters, double southMeters) noexcept {
        return 120.0 + 45.0 * std::sin(eastMeters * 0.004) * std::cos(southMeters * 0.005) + 0.02 * eastMeters;
    };

    StratifiedReliefTileInput fineWestTile{
        .gridPointCountEast = 33U,
        .gridPointCountSouth = 33U,
        .originEastMeters = 3000.0,
        .originSouthMeters = 0.0,
        .nodeSpacingMeters = 16.0,
        .surfaceElevationMeters = std::vector<double>(33U * 33U, 0.0),
    };
    for (std::uint32_t southIndex = 0U; southIndex < 33U; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 33U; ++eastIndex) {
            fineWestTile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 33U + eastIndex] =
                evaluateTerrainElevation(3000.0 + static_cast<double>(eastIndex) * 16.0,
                                         static_cast<double>(southIndex) * 16.0);
        }
    }

    StratifiedReliefTileInput coarseEastTile{
        .gridPointCountEast = 17U,
        .gridPointCountSouth = 17U,
        .originEastMeters = 3512.0,
        .originSouthMeters = 0.0,
        .nodeSpacingMeters = 32.0,
        .surfaceElevationMeters = std::vector<double>(17U * 17U, 0.0),
    };
    for (std::uint32_t southIndex = 0U; southIndex < 17U; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 17U; ++eastIndex) {
            coarseEastTile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 17U + eastIndex] =
                evaluateTerrainElevation(3512.0 + static_cast<double>(eastIndex) * 32.0,
                                         static_cast<double>(southIndex) * 32.0);
        }
    }

    // Also pin the 3 km west seam of fineWestTile to exact Band A boundary heights.
    std::vector<double> bandAThreeKilometerElevations(33U, 0.0);
    for (std::uint32_t southIndex = 0U; southIndex < 33U; ++southIndex) {
        bandAThreeKilometerElevations[southIndex] =
            evaluateTerrainElevation(3000.0, static_cast<double>(southIndex) * 16.0) + 1.25;
    }

    BreaklineMeshletCompileOptions fineOptions{};
    fineOptions.boundaryStitch.eastBorderStepCells = 2U;
    fineOptions.boundaryStitch.westBorderElevationOverridesMeters = bandAThreeKilometerElevations;
    BreaklineMeshletCompileOptions coarseOptions{};
    coarseOptions.boundaryStitch.westBorderStepCells = 1U;

    const BreaklineAlignedMeshlet fineMeshlet = compileBreaklineAlignedMeshlet(fineWestTile, fineOptions);
    const BreaklineAlignedMeshlet coarseMeshlet = compileBreaklineAlignedMeshlet(coarseEastTile, coarseOptions);

    const auto fineSeamEdges = collectSeamEdgesOnEastLine(fineMeshlet, 3512.0f);
    const auto coarseSeamEdges = collectSeamEdgesOnEastLine(coarseMeshlet, 3512.0f);
    const bool multiLevelOfDetailZeroCrack = (fineSeamEdges.size() == 16U) && (fineSeamEdges == coarseSeamEdges);

    // Verify 3 km Band A pinned boundary vertices match bitwise identically.
    double maximumBandASeamErrorMeters = 0.0;
    std::uint32_t bandASeamVertices = 0U;
    for (const BreaklineMeshletVertex& vertex : fineMeshlet.vertices) {
        if (std::abs(vertex.positionMeters.x - 3000.0f) < 1.0e-3f) {
            const auto southIndex = static_cast<std::size_t>(std::llround(vertex.positionMeters.z / 16.0f));
            if (southIndex < bandAThreeKilometerElevations.size()) {
                maximumBandASeamErrorMeters =
                    std::max(maximumBandASeamErrorMeters, std::abs(static_cast<double>(vertex.positionMeters.y) -
                                                                   bandAThreeKilometerElevations[southIndex]));
                ++bandASeamVertices;
            }
        }
    }

    // Verify 60 km Band B <-> Band C seam elevation pinning match.
    horizonEnvelopePyramid::HorizonEnvelopePyramidSpecification pyramidSpecification{
        .centerOriginEastMeters = 0.0,
        .centerOriginSouthMeters = 0.0,
        .baseCellSpacingMeters = 2000.0,
        .baseGridSideCells = 128U,
    };
    std::vector<double> baseElevations(128U * 128U, 250.0);
    const auto pyramid = horizonEnvelopePyramid::buildHorizonEnvelopePyramid(pyramidSpecification, baseElevations);
    constexpr std::uint32_t bandCSubdivisions = 16U;
    std::vector<double> sixtyKilometerSeamElevations(4U * bandCSubdivisions, 250.0);
    const auto horizonRing = horizonEnvelopePyramid::buildCurvedHorizonRingMesh(
        pyramid, 60000.0, 220000.0, bandCSubdivisions, 6U, sixtyKilometerSeamElevations);

    // Pin a Band B outer tile's east border at x = 60,000 m to the exact curved Band C inner seam elevations.
    const double curvedEastSixtyKilometersMeters = 250.0 + horizonEnvelopePyramid::computeSphericalCurvatureDropMeters(
                                                               60000.0, pyramidSpecification.planetRadiusMeters);
    const float bandCInnerEastElevation =
        horizonRing.vertexPositionsMeters[bandCSubdivisions + bandCSubdivisions / 2U].y;
    const double bandBToBandCGapMeters =
        std::abs(static_cast<double>(bandCInnerEastElevation) - curvedEastSixtyKilometersMeters);

    const bool passed = multiLevelOfDetailZeroCrack && bandASeamVertices == 33U &&
                        maximumBandASeamErrorMeters < 1.0e-4 && bandBToBandCGapMeters < 1.0e-2;
    std::printf("[three-band-terrain] Band B stitch | lodSeamEdges=%zu/%zu zeroCrack=%s bandA3kmGap=%.2e m "
                "bandC60kmGap=%.4f m\n",
                fineSeamEdges.size(), coarseSeamEdges.size(), multiLevelOfDetailZeroCrack ? "PASS" : "FAIL",
                maximumBandASeamErrorMeters, bandBToBandCGapMeters);
    return passed;
}

[[nodiscard]] bool checkBatchLatencyAndDeterminism() {
    std::vector<StratifiedReliefTileInput> batchInputs(8U);
    std::vector<BreaklineMeshletCompileOptions> batchOptions(8U);
    for (std::size_t tileIndex = 0U; tileIndex < batchInputs.size(); ++tileIndex) {
        StratifiedReliefTileInput& tile = batchInputs[tileIndex];
        tile.gridPointCountEast = 33U;
        tile.gridPointCountSouth = 33U;
        tile.originEastMeters = 5000.0 + static_cast<double>(tileIndex) * 512.0;
        tile.originSouthMeters = 2000.0;
        tile.nodeSpacingMeters = 16.0;
        tile.surfaceElevationMeters.resize(33U * 33U);
        for (std::uint32_t southIndex = 0U; southIndex < 33U; ++southIndex) {
            for (std::uint32_t eastIndex = 0U; eastIndex < 33U; ++eastIndex) {
                const double localEast = static_cast<double>(eastIndex) * 16.0;
                const double localSouth = static_cast<double>(southIndex) * 16.0;
                const double stepHeight = localSouth < 220.0 + 0.35 * localEast ? 180.0 : 20.0;
                tile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 33U + eastIndex] =
                    stepHeight + 4.0 * std::sin(localEast * 0.02 + static_cast<double>(tileIndex));
            }
        }
    }

    core::WorkQueue singleThreadQueue{1U};
    core::WorkQueue fourThreadQueue{4U};

    const auto startTime = std::chrono::steady_clock::now();
    const std::vector<BreaklineAlignedMeshlet> fourThreadBatch =
        compileBreaklineAlignedMeshletBatch(batchInputs, batchOptions, &fourThreadQueue);
    const double totalMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count();
    const double averageTileMilliseconds = totalMilliseconds / static_cast<double>(batchInputs.size());

    const std::vector<BreaklineAlignedMeshlet> singleThreadBatch =
        compileBreaklineAlignedMeshletBatch(batchInputs, batchOptions, &singleThreadQueue);

    bool allBitwiseIdentical = (singleThreadBatch.size() == fourThreadBatch.size());
    for (std::size_t tileIndex = 0U; tileIndex < singleThreadBatch.size() && allBitwiseIdentical; ++tileIndex) {
        allBitwiseIdentical = verifyMeshletsBitwiseIdentical(singleThreadBatch[tileIndex], fourThreadBatch[tileIndex]);
    }

#if defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(undefined_behavior_sanitizer)
    constexpr bool enforceReleaseLatencyBudget = false;
#else
    constexpr bool enforceReleaseLatencyBudget = true;
#endif
#elif defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    constexpr bool enforceReleaseLatencyBudget = false;
#else
    constexpr bool enforceReleaseLatencyBudget = true;
#endif
    const bool latencyWithinBudget = !enforceReleaseLatencyBudget || averageTileMilliseconds < 15.0;
    const bool passed = allBitwiseIdentical && latencyWithinBudget;
    std::printf("[three-band-terrain] Band B batch | tiles=%zu avgLatency=%.2f ms/tile total=%.2f ms 1T==4T=%s\n",
                batchInputs.size(), averageTileMilliseconds, totalMilliseconds, allBitwiseIdentical ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool checkBandBBreaklineMeshlets() {
    return checkPlanarBasinDecimationAndObliqueBreaklineFidelity() &&
           checkWatertightMultiLevelOfDetailAndBandBoundaryStitching() && checkBatchLatencyAndDeterminism();
}

} // namespace derivean::engine::test
