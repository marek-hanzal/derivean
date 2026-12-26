#include "surface-volumetric-terrain/VolumetricTerrainTests.hpp"

#include "surface-volumetric-terrain/VolumetricTerrainBenchmarkTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCollisionTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainSeamTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] bool checkTrueThreeDimensionalOverhangs() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.0,
                                                                           .eastSlopeGradient = 1.15,
                                                                           .coarseSiliciclasticMeters = 240.0f,
                                                                           .fineSiliciclasticMeters = 160.0f,
                                                                           .lithificationFraction = 0.90f,
                                                                           .brittleDamage = 0.45f,
                                                                       });

    const VolumetricTerrainColumnGrid columnGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *canyonPlanet, testEarthRadiusMeters, 0, 0, 4U, {0.0, 0.0});
    std::uint32_t maximumVerticalCrossings = 0U;
    for (std::uint32_t cornerZ = 1U; cornerZ <= 17U; ++cornerZ) {
        for (std::uint32_t cornerX = 1U; cornerX <= 17U; ++cornerX) {
            const VolumetricTerrainColumnContext& column =
                columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * columnGrid.cornerCountPerSide + cornerX];
            const double startY = column.solidBedElevationMeters - 5.5;
            constexpr int verticalProbeSteps = 138;
            constexpr double verticalProbeStepMeters = 11.0 / static_cast<double>(verticalProbeSteps);
            bool previousSolid =
                evaluateVolumetricTerrainSignedDistanceMeters(
                    column, {column.chartPositionMeters.x, startY, column.chartPositionMeters.y}) < 0.0;
            std::uint32_t crossingCount = 0U;
            for (int probeIndex = 1; probeIndex <= verticalProbeSteps; ++probeIndex) {
                const double elevationY = startY + static_cast<double>(probeIndex) * verticalProbeStepMeters;
                const bool currentSolid =
                    evaluateVolumetricTerrainSignedDistanceMeters(
                        column, {column.chartPositionMeters.x, elevationY, column.chartPositionMeters.y}) < 0.0;
                if (currentSolid != previousSolid) {
                    ++crossingCount;
                    previousSolid = currentSolid;
                }
            }
            maximumVerticalCrossings = std::max(maximumVerticalCrossings, crossingCount);
        }
    }

    const std::vector<VolumetricTerrainBrickKey> activeKeys = planVolumetricTerrainBricksFromColumnGrid(columnGrid);
    std::uint32_t overhangTriangleCount = 0U;
    float minimumOverhangNormalY = 1.0f;
    for (const VolumetricTerrainBrickKey& key : activeKeys) {
        const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(columnGrid, key);
        for (std::size_t offset = 0U; offset + 2U < mesh.triangleIndices.size(); offset += 3U) {
            const auto& vertexZero = mesh.vertices[mesh.triangleIndices[offset]];
            const auto& vertexOne = mesh.vertices[mesh.triangleIndices[offset + 1U]];
            const auto& vertexTwo = mesh.vertices[mesh.triangleIndices[offset + 2U]];
            const float averageNormalY =
                (vertexZero.unitNormal.y + vertexOne.unitNormal.y + vertexTwo.unitNormal.y) / 3.0f;
            minimumOverhangNormalY = std::min(minimumOverhangNormalY, averageNormalY);
            if (averageNormalY < -0.15f) {
                ++overhangTriangleCount;
            }
        }
    }

    std::uint32_t detachedAirViolations = 0U;
    for (std::uint32_t cornerZ = 1U; cornerZ <= 17U; cornerZ += 4U) {
        for (std::uint32_t cornerX = 1U; cornerX <= 17U; cornerX += 4U) {
            const VolumetricTerrainColumnContext& column =
                columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * columnGrid.cornerCountPerSide + cornerX];
            const double inverseCosine = std::sqrt(1.0 + column.macroGradientEast * column.macroGradientEast +
                                                   column.macroGradientSouth * column.macroGradientSouth);
            for (const double excessMeters : {3.10, 4.80}) {
                const double airY = column.solidBedElevationMeters + excessMeters * std::min(inverseCosine, 4.0);
                if (evaluateVolumetricTerrainSignedDistanceMeters(
                        column, {column.chartPositionMeters.x, airY, column.chartPositionMeters.y}) <= 0.0) {
                    ++detachedAirViolations;
                }
            }
        }
    }
    const bool passed = maximumVerticalCrossings >= 3U && overhangTriangleCount >= 8U &&
                        minimumOverhangNormalY < -0.15f && detachedAirViolations == 0U;
    std::printf("[volumetric-terrain] overhangs maxVerticalCrossings=%u overhangTris=%u minNormalY=%.3f "
                "detachedAirViolations=%u\n",
                maximumVerticalCrossings, overhangTriangleCount, minimumOverhangNormalY, detachedAirViolations);
    return passed;
}

[[nodiscard]] bool checkSmoothClayHillAndLocalCracks() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto clayPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                         .baseElevationMeters = 120.0,
                                                                         .eastSlopeGradient = 0.12,
                                                                         .soilThicknessMeters = 1.25f,
                                                                         .budykoAridityIndex = 1.50f,
                                                                         .runoffDischargeCubicMetersPerSecond = 4.0f,
                                                                     });

    const glm::vec3 expectedHillNormal = glm::normalize(glm::vec3{-0.12f, 1.0f, 0.0f});
    std::uint32_t smoothClayCount = 0U;
    std::uint32_t totalVertices = 0U;
    std::uint32_t deepCrackCount = 0U;
    float minimumCrackOcclusion = 1.0f;
    float smoothClayOcclusionSum = 0.0f;
    float smoothClayLuminanceSum = 0.0f;
    float crackWallLuminanceSum = 0.0f;

    for (std::int32_t originSouth : {0, 4}) {
        for (std::int32_t originEast : {0, 4}) {
            const VolumetricTerrainColumnGrid grid = sampleVolumetricTerrainColumnGrid(
                explorer, *clayPlanet, testEarthRadiusMeters, originEast, originSouth, 4U, {0.0, 0.0});
            for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(grid)) {
                const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(grid, key);
                for (const VolumetricTerrainVertex& vertex : mesh.vertices) {
                    ++totalVertices;
                    const VolumetricTerrainColumnContext column = interpolateVolumetricTerrainColumn(
                        grid, {vertex.positionChartMeters.x, vertex.positionChartMeters.z});
                    const double depthBelowSurface = column.solidBedElevationMeters - vertex.positionChartMeters.y;
                    const float luminance = 0.2126f * vertex.linearAlbedoRgb.r + 0.7152f * vertex.linearAlbedoRgb.g +
                                            0.0722f * vertex.linearAlbedoRgb.b;
                    if (depthBelowSurface < 0.08 && vertex.primaryMatterClass == volumetricMatterSoilClayLoam &&
                        glm::dot(vertex.unitNormal, expectedHillNormal) > 0.96f) {
                        ++smoothClayCount;
                        smoothClayOcclusionSum += vertex.bakedVolumetricOcclusion;
                        smoothClayLuminanceSum += luminance;
                    } else if (depthBelowSurface > 0.35) {
                        ++deepCrackCount;
                        minimumCrackOcclusion = std::min(minimumCrackOcclusion, vertex.bakedVolumetricOcclusion);
                        crackWallLuminanceSum += luminance;
                    }
                }
            }
        }
    }

    const float smoothClayShare = totalVertices > 0U ? static_cast<float>(smoothClayCount) / totalVertices : 0.0f;
    const float averageSmoothOcclusion = smoothClayCount > 0U ? smoothClayOcclusionSum / smoothClayCount : 0.0f;
    const float averageSmoothLuminance = smoothClayCount > 0U ? smoothClayLuminanceSum / smoothClayCount : 0.0f;
    const float averageCrackLuminance = deepCrackCount > 0U ? crackWallLuminanceSum / deepCrackCount : 1.0f;
    const bool passed = smoothClayShare > 0.45f && averageSmoothOcclusion > 0.90f && deepCrackCount >= 16U &&
                        minimumCrackOcclusion < 0.75f && averageCrackLuminance < averageSmoothLuminance;
    std::printf("[volumetric-terrain] clay-hill-cracks smoothShare=%.2f smoothAO=%.3f crackVerts=%u minCrackAO=%.3f "
                "luma=(%.3f->%.3f)\n",
                smoothClayShare, averageSmoothOcclusion, deepCrackCount, minimumCrackOcclusion, averageSmoothLuminance,
                averageCrackLuminance);
    return passed;
}

[[nodiscard]] bool checkSnowSheddingAndGlacierContinuity() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto flatSnowPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                             .baseElevationMeters = 120.0,
                                                                             .eastSlopeGradient = 0.04,
                                                                             .surfaceTemperatureKelvin = 256.0f,
                                                                             .snowIceFraction = 0.92f,
                                                                         });
    const auto alpineCliffPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                                .baseElevationMeters = 120.0,
                                                                                .eastSlopeGradient = 1.25,
                                                                                .surfaceTemperatureKelvin = 256.0f,
                                                                                .coarseSiliciclasticMeters = 200.0f,
                                                                                .fineSiliciclasticMeters = 100.0f,
                                                                                .lithificationFraction = 0.85f,
                                                                                .brittleDamage = 0.40f,
                                                                                .snowIceFraction = 0.92f,
                                                                            });
    const auto glacierPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                            .baseElevationMeters = 120.0,
                                                                            .eastSlopeGradient = 0.22,
                                                                            .surfaceTemperatureKelvin = 248.0f,
                                                                            .snowIceFraction = 0.90f,
                                                                            .glacierFraction = 0.95f,
                                                                        });

    std::uint32_t flatSnowTopCount = 0U;
    const VolumetricTerrainColumnGrid flatGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *flatSnowPlanet, testEarthRadiusMeters, 0, 0, 4U, {0.0, 0.0});
    for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(flatGrid)) {
        for (const VolumetricTerrainVertex& vertex : buildVolumetricTerrainBrickMesh(flatGrid, key).vertices) {
            if (vertex.primaryMatterClass == volumetricMatterSnowFirn) {
                ++flatSnowTopCount;
            }
        }
    }

    std::uint32_t steepRockVertices = 0U;
    std::uint32_t steepSnowViolations = 0U;
    const VolumetricTerrainColumnGrid cliffGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *alpineCliffPlanet, testEarthRadiusMeters, 0, 0, 4U, {0.0, 0.0});
    for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(cliffGrid)) {
        for (const VolumetricTerrainVertex& vertex : buildVolumetricTerrainBrickMesh(cliffGrid, key).vertices) {
            if (vertex.unitNormal.y < 0.60f) {
                ++steepRockVertices;
                if (vertex.primaryMatterClass == volumetricMatterSnowFirn) {
                    ++steepSnowViolations;
                }
            }
        }
    }

    std::uint32_t glacierBlueIceVertices = 0U;
    for (std::int32_t originEast : {0, 4}) {
        const VolumetricTerrainColumnGrid glacierGrid = sampleVolumetricTerrainColumnGrid(
            explorer, *glacierPlanet, testEarthRadiusMeters, originEast, 0, 4U, {0.0, 0.0});
        for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(glacierGrid)) {
            for (const VolumetricTerrainVertex& vertex : buildVolumetricTerrainBrickMesh(glacierGrid, key).vertices) {
                if (vertex.primaryMatterClass == volumetricMatterGlacialBlueIce) {
                    ++glacierBlueIceVertices;
                }
            }
        }
    }

    const bool passed = flatSnowTopCount >= 100U && steepRockVertices >= 60U && steepSnowViolations == 0U &&
                        glacierBlueIceVertices >= 100U;
    std::printf("[volumetric-terrain] cryosphere flatSnow=%u steepRock=%u steepSnowViolations=%u glacierBlueIce=%u\n",
                flatSnowTopCount, steepRockVertices, steepSnowViolations, glacierBlueIceVertices);
    return passed;
}

} // namespace

bool checkSurfaceVolumetricTerrain() {
    return checkTrueThreeDimensionalOverhangs() && checkSmoothClayHillAndLocalCracks() &&
           checkSnowSheddingAndGlacierContinuity() &&
           volumetricSeams::checkWatertightHorizontalAndVerticalBrickSeams() &&
           volumetricBenchmarks::checkHorizonTaperAndMagmaOceanIsolation() &&
           volumetricBenchmarks::checkPerformancePlanningAndCache() &&
           volumetricCollision::checkVolumetricTerrainCollisionAndFlight();
}

} // namespace derivean::engine::test
