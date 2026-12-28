#include "three-band-terrain/InternalThreeBandTestHelpers.hpp"
#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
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
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::breaklineMeshlets;
using threeBandDetail::encodeVertexPosition;
using threeBandDetail::enforceReleaseLatencyBudget;
using threeBandDetail::QuantizedPositionKey;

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

[[nodiscard]] StratifiedReliefTileInput makeElevationTile(std::uint32_t sidePoints, double originEastMeters,
                                                          double originSouthMeters, double spacingMeters,
                                                          const auto& evaluateElevation) {
    StratifiedReliefTileInput tile{
        .gridPointCountEast = sidePoints,
        .gridPointCountSouth = sidePoints,
        .originEastMeters = originEastMeters,
        .originSouthMeters = originSouthMeters,
        .nodeSpacingMeters = spacingMeters,
        .surfaceElevationMeters = std::vector<double>(static_cast<std::size_t>(sidePoints) * sidePoints, 0.0),
    };
    for (std::uint32_t southIndex = 0U; southIndex < sidePoints; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < sidePoints; ++eastIndex) {
            tile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * sidePoints + eastIndex] =
                evaluateElevation(originEastMeters + static_cast<double>(eastIndex) * spacingMeters,
                                  originSouthMeters + static_cast<double>(southIndex) * spacingMeters);
        }
    }
    return tile;
}

[[nodiscard]] bool checkWatertightMultiResolutionAndSixtyKilometerGnomonicSeam() {
    const auto evaluateTerrainElevation = [](double eastMeters, double southMeters) noexcept {
        return 120.0 + 45.0 * std::sin(eastMeters * 0.004) * std::cos(southMeters * 0.005) + 0.02 * eastMeters;
    };
    const StratifiedReliefTileInput fineWestTile = makeElevationTile(33U, 3000.0, 0.0, 16.0, evaluateTerrainElevation);
    const StratifiedReliefTileInput coarseEastTile =
        makeElevationTile(17U, 3512.0, 0.0, 32.0, evaluateTerrainElevation);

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
    const bool multiResolutionZeroCrack = (fineSeamEdges.size() == 16U) && (fineSeamEdges == coarseSeamEdges);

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

    // Verify full 3D (X, Y, Z) gnomonic coincidence (< 1e-2 m) between a compiled 60 km Band B corner meshlet projected
    // identically to SurfaceHeightfieldVertex.slang/VolumetricTerrain.vert.slang and Band C CurvedHorizonRingMesh.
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

    StratifiedReliefTileInput cornerSixtyKilometerTile{
        .gridPointCountEast = 17U,
        .gridPointCountSouth = 17U,
        .originEastMeters = 52500.0,
        .originSouthMeters = 52500.0,
        .nodeSpacingMeters = 468.75,
        .surfaceElevationMeters = std::vector<double>(17U * 17U, 250.0),
    };
    const BreaklineAlignedMeshlet sixtyKilometerMeshlet = compileBreaklineAlignedMeshlet(cornerSixtyKilometerTile);
    glm::dvec3 bandBCornerChartMeters{0.0, 0.0, 0.0};
    bool foundCornerVertex = false;
    for (const BreaklineMeshletVertex& vertex : sixtyKilometerMeshlet.vertices) {
        if (std::abs(vertex.positionMeters.x - 60000.0f) < 1.0e-2f &&
            std::abs(vertex.positionMeters.z - 60000.0f) < 1.0e-2f) {
            bandBCornerChartMeters = glm::dvec3(vertex.positionMeters);
            foundCornerVertex = true;
            break;
        }
    }
    const glm::dvec3 bandBCornerProjectedMeters = horizonEnvelopePyramid::projectChartPointGnomonicSphereMeters(
        bandBCornerChartMeters.x, bandBCornerChartMeters.y, bandBCornerChartMeters.z,
        pyramidSpecification.planetRadiusMeters);
    const glm::dvec3 bandCCornerProjectedMeters(horizonRing.vertexPositionsMeters[2U * bandCSubdivisions]);
    const double sixtyKilometerThreeDimensionalGapMeters =
        glm::length(bandBCornerProjectedMeters - bandCCornerProjectedMeters);

    const bool passed = multiResolutionZeroCrack && bandASeamVertices == 33U && maximumBandASeamErrorMeters < 1.0e-4 &&
                        foundCornerVertex && sixtyKilometerThreeDimensionalGapMeters < 1.0e-2;
    std::printf("[three-band-terrain] Band B stitch | seamEdges=%zu/%zu zeroCrack=%s bandA3kmGap=%.2e m "
                "bandC60kmCorner3dGap=%.4f m\n",
                fineSeamEdges.size(), coarseSeamEdges.size(), multiResolutionZeroCrack ? "PASS" : "FAIL",
                maximumBandASeamErrorMeters, sixtyKilometerThreeDimensionalGapMeters);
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

    const bool latencyWithinBudget = !enforceReleaseLatencyBudget || averageTileMilliseconds < 15.0;
    const bool passed = allBitwiseIdentical && latencyWithinBudget;
    std::printf("[three-band-terrain] Band B batch | tiles=%zu avgLatency=%.2f ms/tile total=%.2f ms 1T==4T=%s\n",
                batchInputs.size(), averageTileMilliseconds, totalMilliseconds, allBitwiseIdentical ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool checkBandBMeshletStitchingAndBatch() {
    return checkWatertightMultiResolutionAndSixtyKilometerGnomonicSeam() && checkBatchLatencyAndDeterminism();
}

} // namespace derivean::engine::test
