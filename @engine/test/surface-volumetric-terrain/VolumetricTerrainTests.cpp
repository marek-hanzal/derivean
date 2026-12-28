// Cohesive 3D volumetric terrain entry suite: overhangs, clay cracks, cryosphere, regional coupling, submerged seabed,
// and orchestration of volumetric invariance, seam, collision, and live-overlay parity sub-suites (506 lines).
#include "surface-volumetric-terrain/VolumetricTerrainTests.hpp"

#include "surface-volumetric-terrain/SubmergedLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricCoastalFlowOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricLiveOverlayAndParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricSeaIceLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainBenchmarkTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCollisionTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainInvarianceTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainSeamTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataTable.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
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
        sampleVolumetricTerrainColumnGrid(explorer, *canyonPlanet, testEarthRadiusMeters, 0, 0, 4U);
    std::uint32_t maximumVerticalCrossings = 0U;
    for (std::uint32_t cornerZ = 1U; cornerZ <= 17U; ++cornerZ) {
        for (std::uint32_t cornerX = 1U; cornerX <= 17U; ++cornerX) {
            const VolumetricTerrainColumnContext& column =
                columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * columnGrid.cornerCountPerSide + cornerX];
            const double startY = column.solidBedElevationMeters - 9.0;
            constexpr int verticalProbeSteps = 225;
            constexpr double verticalProbeStepMeters = 18.0 / static_cast<double>(verticalProbeSteps);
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
            for (const double excessMeters : {8.65, 11.50}) {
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
                explorer, *clayPlanet, testEarthRadiusMeters, originEast, originSouth, 4U);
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
    const auto flatSnowPlanet = buildSyntheticVolumetricPlanet(explorer, {.baseElevationMeters = 120.0,
                                                                          .eastSlopeGradient = 0.04,
                                                                          .surfaceTemperatureKelvin = 256.0f,
                                                                          .snowIceFraction = 0.92f});
    const auto alpineCliffPlanet = buildSyntheticVolumetricPlanet(explorer, {.baseElevationMeters = 120.0,
                                                                             .eastSlopeGradient = 1.25,
                                                                             .surfaceTemperatureKelvin = 256.0f,
                                                                             .coarseSiliciclasticMeters = 200.0f,
                                                                             .fineSiliciclasticMeters = 100.0f,
                                                                             .lithificationFraction = 0.85f,
                                                                             .brittleDamage = 0.40f,
                                                                             .snowIceFraction = 0.92f});
    const auto glacierPlanet = buildSyntheticVolumetricPlanet(explorer, {.baseElevationMeters = 120.0,
                                                                         .eastSlopeGradient = 0.22,
                                                                         .surfaceTemperatureKelvin = 248.0f,
                                                                         .snowIceFraction = 0.90f,
                                                                         .glacierFraction = 0.95f});

    std::uint32_t flatSnowTopCount = 0U;
    const VolumetricTerrainColumnGrid flatGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *flatSnowPlanet, testEarthRadiusMeters, 0, 0, 4U);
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
        sampleVolumetricTerrainColumnGrid(explorer, *alpineCliffPlanet, testEarthRadiusMeters, 0, 0, 4U);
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
        const VolumetricTerrainColumnGrid glacierGrid =
            sampleVolumetricTerrainColumnGrid(explorer, *glacierPlanet, testEarthRadiusMeters, originEast, 0, 4U);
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

[[nodiscard]] bool checkRegionalCanyonAndFaultCoupling() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.0,
                                                                           .eastSlopeGradient = 1.15,
                                                                           .coarseSiliciclasticMeters = 240.0f,
                                                                           .fineSiliciclasticMeters = 160.0f,
                                                                           .lithificationFraction = 0.90f,
                                                                           .brittleDamage = 0.45f,
                                                                       });
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    VolumetricTerrainColumnContext baseColumn =
        sampleVolumetricTerrainColumn(explorer, *canyonPlanet, testEarthRadiusMeters, {6.0, 2.0}, hint, 0.25, 1.0);
    baseColumn.macroGradientEast = 1.15;
    baseColumn.macroGradientSouth = 0.0;
    baseColumn.regionalCanyonWallExposure = 0.0f;
    baseColumn.regionalExposedBedrockBoost = 0.0f;
    baseColumn.regionalFaultFractureWeight = 0.0f;
    baseColumn.regionalSedimentaryBedResistance = 0.5f;
    baseColumn.regionalTalusDepthMeters = 0.0f;
    baseColumn.usedRegionalLandscapeSolver = false;

    VolumetricTerrainColumnContext regionalColumn = baseColumn;
    regionalColumn.regionalCanyonWallExposure = 0.90f;
    regionalColumn.regionalExposedBedrockBoost = 0.85f;
    regionalColumn.regionalFaultFractureWeight = 0.85f;
    regionalColumn.regionalSedimentaryBedResistance = 0.78f;
    regionalColumn.regionalTalusDepthMeters = 8.0f;
    regionalColumn.usedRegionalLandscapeSolver = true;

    const detail::PreparedVolumetricColumn basePrepared = detail::prepareVolumetricColumn(baseColumn);
    const detail::PreparedVolumetricColumn regionalPrepared = detail::prepareVolumetricColumn(regionalColumn);

    const auto measurePeakOverhangShiftMeters = [](const VolumetricTerrainColumnContext& column,
                                                   const detail::PreparedVolumetricColumn& prepared) noexcept {
        double peakShiftMeters = 0.0;
        for (int stepIndex = -90; stepIndex <= 90; ++stepIndex) {
            const double elevationMeters = column.solidBedElevationMeters + static_cast<double>(stepIndex) * 0.10;
            const double baseDistance = (elevationMeters - column.solidBedElevationMeters) * prepared.cosineSlope;
            const detail::VolumetricTerrainLayerBreakdown layers = detail::evaluatePreparedVolumetricLayers(
                prepared, {column.chartPositionMeters.x, elevationMeters, column.chartPositionMeters.y});
            peakShiftMeters = std::max(peakShiftMeters, baseDistance - layers.signedDistanceMeters);
        }
        return peakShiftMeters;
    };
    const double basePeakOverhangShiftMeters = measurePeakOverhangShiftMeters(baseColumn, basePrepared);
    const double regionalPeakOverhangShiftMeters = measurePeakOverhangShiftMeters(regionalColumn, regionalPrepared);

    const auto plainPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                          .baseElevationMeters = 120.0,
                                                                          .eastSlopeGradient = 0.06,
                                                                          .coarseSiliciclasticMeters = 180.0f,
                                                                          .lithificationFraction = 0.85f,
                                                                      });
    VolumetricTerrainColumnContext alluvialPlainColumn =
        sampleVolumetricTerrainColumn(explorer, *plainPlanet, testEarthRadiusMeters, {6.0, 2.0}, hint, 0.25, 1.0);
    alluvialPlainColumn.macroGradientEast = 0.06;
    alluvialPlainColumn.macroGradientSouth = 0.0;
    alluvialPlainColumn.regionalSedimentAlluviumDepthMeters = 12.0f;
    alluvialPlainColumn.regionalCanyonWallExposure = 0.40f;
    alluvialPlainColumn.regionalFaultFractureWeight = 0.80f;
    alluvialPlainColumn.usedRegionalLandscapeSolver = true;
    const detail::PreparedVolumetricColumn alluvialPrepared = detail::prepareVolumetricColumn(alluvialPlainColumn);
    const double alluvialBedErrorMeters = std::abs(evaluateVolumetricTerrainSignedDistanceMeters(
        alluvialPlainColumn, {6.0, alluvialPlainColumn.solidBedElevationMeters, 2.0}));

    detail::StratigraphicWaveTable coarseBrickTable{};
    coarseBrickTable.build(-90.0, 90.0, canyonPlanet->planetSeed, 0.5);

    const bool passed = regionalPrepared.strataStrength > basePrepared.strataStrength + 0.30 &&
                        regionalPrepared.fractureActivity > basePrepared.fractureActivity + 0.35 &&
                        regionalPeakOverhangShiftMeters > basePeakOverhangShiftMeters + 1.0 &&
                        alluvialPrepared.strataStrength == 0.0 && alluvialPrepared.fractureActivity == 0.0 &&
                        alluvialBedErrorMeters < 1.0e-6 && coarseBrickTable.valid && coarseBrickTable.stepMeters == 0.5;
    std::printf("[volumetric-terrain] regional-coupling strata=(%.2f->%.2f) fracture=(%.2f->%.2f) "
                "peakShift=(%.2f->%.2f) m alluvialBedErr=%.2e m lod128TableStep=%.3f m\n",
                basePrepared.strataStrength, regionalPrepared.strataStrength, basePrepared.fractureActivity,
                regionalPrepared.fractureActivity, basePeakOverhangShiftMeters, regionalPeakOverhangShiftMeters,
                alluvialBedErrorMeters, coarseBrickTable.stepMeters);
    return passed;
}

[[nodiscard]] bool checkSteepCliffFootprintEnvelopeCoversColumnGrid() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto canyonPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.0,
                                                                           .eastSlopeGradient = 1.0,
                                                                           .coarseSiliciclasticMeters = 240.0f,
                                                                           .fineSiliciclasticMeters = 160.0f,
                                                                           .lithificationFraction = 0.90f,
                                                                           .brittleDamage = 0.45f,
                                                                       });
    const std::size_t cellCount = canyonPlanet->grid->totalCellCount;
    canyonPlanet->processFields.deformation.topographicGradientEast.assign(cellCount, 0.04f);
    canyonPlanet->processFields.deformation.topographicGradientNorth.assign(cellCount, 0.0f);
    canyonPlanet->processFields.cellTopographicReliefSlope.assign(cellCount, 0.04f);

    bool allEdgesCovered = true;
    std::int64_t fourMeterPlanSlabCount = 0;
    std::int64_t fourMeterGridSlabCount = 0;
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    for (const std::uint32_t brickEdgeMeters : {4U, 16U, 32U}) {
        const VolumetricTerrainColumnGrid columnGrid =
            sampleVolumetricTerrainColumnGrid(explorer, *canyonPlanet, testEarthRadiusMeters, 0, 0, brickEdgeMeters);
        const VolumetricTerrainElevationRange gridRange = computeActiveVolumetricBrickElevationRange(columnGrid);
        const VolumetricHorizontalFootprintPlan footprintPlan = evaluateVolumetricHorizontalFootprintPlan(
            explorer, *canyonPlanet, testEarthRadiusMeters, 0, 0, brickEdgeMeters, hint);
        const auto edgeSigned = static_cast<std::int64_t>(brickEdgeMeters);
        const std::int64_t planMinimumOrigin = footprintPlan.minimumSlabIndex * edgeSigned;
        const std::int64_t planMaximumOrigin = footprintPlan.maximumSlabIndex * edgeSigned;
        const bool edgeCovered =
            footprintPlan.valid && gridRange.hasActiveBricks &&
            planMinimumOrigin <= static_cast<std::int64_t>(gridRange.minimumBrickOriginElevationMeters) &&
            planMaximumOrigin >= static_cast<std::int64_t>(gridRange.maximumBrickOriginElevationMeters);
        if (!edgeCovered) {
            std::fprintf(
                stderr, "[FAIL] VolumetricFootprintPlan(edge=%u): plan=[%lld,%lld] m does not cover grid=[%d,%d] m\n",
                brickEdgeMeters, static_cast<long long>(planMinimumOrigin), static_cast<long long>(planMaximumOrigin),
                gridRange.minimumBrickOriginElevationMeters, gridRange.maximumBrickOriginElevationMeters);
            allEdgesCovered = false;
        }
        if (brickEdgeMeters == 4U) {
            fourMeterPlanSlabCount = footprintPlan.maximumSlabIndex - footprintPlan.minimumSlabIndex + 1;
            fourMeterGridSlabCount = static_cast<std::int64_t>(gridRange.activeBrickCount);
        }
    }
    const bool expandedForOverhangs = fourMeterPlanSlabCount >= fourMeterGridSlabCount && fourMeterPlanSlabCount >= 3;
    const bool passed = allEdgesCovered && expandedForOverhangs;
    std::printf("[volumetric-terrain] cliff-footprint-envelope edgesCovered=%d edge4Slabs=(plan=%lld,grid=%lld) "
                "pass=%d\n",
                allEdgesCovered ? 1 : 0, static_cast<long long>(fourMeterPlanSlabCount),
                static_cast<long long>(fourMeterGridSlabCount), passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool checkSubmergedVolumetricSeabedAndAbyssalExclusion() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const SyntheticVolumetricPlanetConfiguration dryBareBedrockConfiguration{
        .baseElevationMeters = -8.0,
        .eastSlopeGradient = 0.0,
        .surfaceTemperatureKelvin = 286.0f,
        .coarseSiliciclasticMeters = 120.0f,
        .lithificationFraction = 0.85f,
    };
    const SyntheticVolumetricPlanetConfiguration shallowConfiguration{
        .baseElevationMeters = -8.0,
        .eastSlopeGradient = 0.0,
        .surfaceTemperatureKelvin = 286.0f,
        .coarseSiliciclasticMeters = 120.0f,
        .lithificationFraction = 0.85f,
        .soilThicknessMeters = 1.25f,
        .vegetationBiomass = 4.0f,
        .snowIceFraction = 0.85f,
    };
    const auto dryControlPlanet = buildSyntheticVolumetricPlanet(explorer, dryBareBedrockConfiguration);
    const auto shallowOceanPlanet = buildSyntheticVolumetricPlanet(explorer, shallowConfiguration);
    const std::size_t shallowCellCount = shallowOceanPlanet->grid->totalCellCount;
    shallowOceanPlanet->hydrosphere.cellWaterDepthMeters.assign(shallowCellCount, 8.0f);
    shallowOceanPlanet->hydrosphere.cellWaterSurfaceElevationMeters.assign(shallowCellCount, 0.0);
    surfaceExplorer::refreshPlanetarySurfaceReliefBounds(*shallowOceanPlanet);

    const auto deepAbyssalPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                                .baseElevationMeters = -2'353.59,
                                                                                .eastSlopeGradient = 0.0,
                                                                                .surfaceTemperatureKelvin = 576.0f,
                                                                                .coarseSiliciclasticMeters = 120.0f,
                                                                                .lithificationFraction = 0.85f,
                                                                                .soilThicknessMeters = 0.80f,
                                                                            });
    const std::size_t deepCellCount = deepAbyssalPlanet->grid->totalCellCount;
    deepAbyssalPlanet->hydrosphere.cellWaterDepthMeters.assign(deepCellCount, 2'353.59f);
    deepAbyssalPlanet->hydrosphere.cellWaterSurfaceElevationMeters.assign(deepCellCount, 0.0);
    surfaceExplorer::refreshPlanetarySurfaceReliefBounds(*deepAbyssalPlanet);

    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricHorizontalFootprintPlan shallowPlan = evaluateVolumetricHorizontalFootprintPlan(
        explorer, *shallowOceanPlanet, testEarthRadiusMeters, 0, 0, 32U, hint);
    hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricHorizontalFootprintPlan deepPlan =
        evaluateVolumetricHorizontalFootprintPlan(explorer, *deepAbyssalPlanet, testEarthRadiusMeters, 0, 0, 32U, hint);

    hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext dryColumn =
        sampleVolumetricTerrainColumn(explorer, *dryControlPlanet, testEarthRadiusMeters, {4.0, 4.0}, hint, 0.25, 1.0);
    hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext shallowColumn = sampleVolumetricTerrainColumn(
        explorer, *shallowOceanPlanet, testEarthRadiusMeters, {4.0, 4.0}, hint, 0.25, 1.0);
    hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext deepColumn =
        sampleVolumetricTerrainColumn(explorer, *deepAbyssalPlanet, testEarthRadiusMeters, {4.0, 4.0}, hint, 0.25, 1.0);

    const detail::PreparedVolumetricColumn shallowPrepared = detail::prepareVolumetricColumn(shallowColumn);
    const detail::PreparedVolumetricColumn deepPrepared = detail::prepareVolumetricColumn(deepColumn);
    const VolumetricTerrainMatterSample shallowMatter = evaluateVolumetricTerrainMatterPrepared(
        shallowColumn, shallowPrepared, {4.0, shallowColumn.solidBedElevationMeters, 4.0}, {0.0, 1.0, 0.0});
    const VolumetricTerrainMatterSample deepMatter = evaluateVolumetricTerrainMatterPrepared(
        deepColumn, deepPrepared, {4.0, deepColumn.solidBedElevationMeters, 4.0}, {0.0, 1.0, 0.0});

    const auto computeLuminance = [](glm::vec3 linearAlbedoRgb) noexcept {
        return 0.2126f * linearAlbedoRgb.r + 0.7152f * linearAlbedoRgb.g + 0.0722f * linearAlbedoRgb.b;
    };
    const float dryBedrockLuminance = computeLuminance(dryColumn.matteAlbedoRgb);
    const float shallowSeabedLuminance = computeLuminance(shallowMatter.mineralogyAlbedoRgb);
    const float abyssalScatterLuminance = computeLuminance(volumetricDeepOceanAbyssalScatterRgb);
    const float deepAbyssalColorError =
        glm::length(deepMatter.mineralogyAlbedoRgb - volumetricDeepOceanAbyssalScatterRgb);

    const bool footprintExclusionValid = shallowPlan.valid && shallowPlan.hasWater &&
                                         !shallowPlan.hasConsolidatedSeaIce && !shallowPlan.allProbesAbyssalWater &&
                                         deepPlan.valid && deepPlan.hasWater && !deepPlan.hasConsolidatedSeaIce &&
                                         deepPlan.allProbesAbyssalWater;
    const bool shallowSubmergedValid =
        shallowColumn.hasWater && shallowColumn.soilThicknessMeters == 0.0 &&
        shallowColumn.snowBlanketThicknessMeters == 0.0 && shallowMatter.wetness == 0.0f &&
        shallowMatter.primaryMatterClass != volumetricMatterSoilClayLoam &&
        shallowMatter.primaryMatterClass != volumetricMatterOrganicTurfMoss &&
        shallowMatter.primaryMatterClass != volumetricMatterSnowFirn &&
        shallowMatter.primaryMatterClass != volumetricMatterTalusScree &&
        shallowSeabedLuminance < dryBedrockLuminance && shallowSeabedLuminance > abyssalScatterLuminance * 1.5f;
    const bool deepAbyssalValid = deepColumn.hasWater && std::abs(deepColumn.solidBedElevationMeters + 64.0) < 1.0e-6 &&
                                  deepColumn.waterDepthMeters > 2'300.0 && deepPrepared.sculptingWeight == 0.0 &&
                                  deepAbyssalColorError < 1.0e-4f && deepMatter.wetness == 0.0f;

    surfaceExplorer::SurfaceChunkStream singleChunkStream{};
    singleChunkStream.chunks.push_back(surfaceExplorer::SurfaceChunk{0, 0, 32, 0U, 0U});
    const std::vector<VolumetricTerrainBrickKey> shallowPlannedBricks = planVolumetricTerrainBricks(
        explorer, *shallowOceanPlanet, testEarthRadiusMeters, singleChunkStream, {0.0, 0.0});
    const std::vector<VolumetricTerrainBrickKey> deepPlannedBricks =
        planVolumetricTerrainBricks(explorer, *deepAbyssalPlanet, testEarthRadiusMeters, singleChunkStream, {0.0, 0.0});
    const bool brickPlannerParityValid = !shallowPlannedBricks.empty() && deepPlannedBricks.empty();

    const bool passed = footprintExclusionValid && shallowSubmergedValid && deepAbyssalValid && brickPlannerParityValid;
    std::printf(
        "[volumetric-terrain] submerged-seabed shallowAbyssal=%d deepAbyssal=%d shallowBricks=%zu deepBricks=%zu "
        "shallowLuma=(dry=%.3f wet=%.3f) deepBed=%.1f m deepDepth=%.1f m deepSculpt=%.2f deepErr=%.5f pass=%d\n",
        shallowPlan.allProbesAbyssalWater ? 1 : 0, deepPlan.allProbesAbyssalWater ? 1 : 0, shallowPlannedBricks.size(),
        deepPlannedBricks.size(), dryBedrockLuminance, shallowSeabedLuminance, deepColumn.solidBedElevationMeters,
        deepColumn.waterDepthMeters, deepPrepared.sculptingWeight, deepAbyssalColorError, passed ? 1 : 0);
    return passed;
}

} // namespace

bool checkSurfaceVolumetricTerrain() {
    bool allPassed = checkTrueThreeDimensionalOverhangs();
    allPassed = checkSmoothClayHillAndLocalCracks() && allPassed;
    allPassed = checkSnowSheddingAndGlacierContinuity() && allPassed;
    allPassed = checkRegionalCanyonAndFaultCoupling() && allPassed;
    allPassed = checkSteepCliffFootprintEnvelopeCoversColumnGrid() && allPassed;
    allPassed = checkSubmergedVolumetricSeabedAndAbyssalExclusion() && allPassed;
    allPassed = volumetricInvariance::checkObserverInvarianceAndCoarseLevelOfDetailHandoff() && allPassed;
    allPassed = volumetricInvariance::checkThreeDimensionalMeshNyquistAttenuation() && allPassed;
    allPassed = volumetricInvariance::checkChartRebaseInvariance() && allPassed;
    allPassed = volumetricSeams::checkWatertightHorizontalAndVerticalBrickSeams() && allPassed;
    allPassed = volumetricBenchmarks::checkHorizonTaperAndMagmaOceanIsolation() && allPassed;
    allPassed = volumetricBenchmarks::checkPerformancePlanningAndCache() && allPassed;
    allPassed = volumetricCollision::checkVolumetricTerrainCollisionAndFlight() && allPassed;
    allPassed = volumetricParity::checkVolumetricLiveOverlayAndParityContracts() && allPassed;
    allPassed = submergedOverlayParity::checkSubmergedLiveOverlayAndSeaIceCollisionParity() && allPassed;
    allPassed = volumetricSeaIceParity::checkVolumetricSeaIceLiveOverlayAndWaterCollisionParity() && allPassed;
    allPassed = volumetricCoastalFlowParity::checkCoastalFlowOverlayAndDrawdownParity() && allPassed;
    return allPassed;
}

} // namespace derivean::engine::test
