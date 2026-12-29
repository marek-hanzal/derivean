#include "surface-volumetric-terrain/VolumetricTerrainTests.hpp"

#include "surface-volumetric-terrain/DayTimeCacheContinuityTests.hpp"
#include "surface-volumetric-terrain/SubmergedLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricCoastalFlowOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricGeologicalStackBrickTests.hpp"
#include "surface-volumetric-terrain/VolumetricLiveOverlayAndParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricRendererPhaseOneChecks.hpp"
#include "surface-volumetric-terrain/VolumetricSeaIceLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainBenchmarkTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCollisionTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCoreChecks.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainFootprintTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainInvarianceTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainSeamTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;
using volumetricCoreChecks::buildOverhangTestStratifiedTile;

[[nodiscard]] bool checkTrueThreeDimensionalOverhangs() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto basePlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                         .baseElevationMeters = 118.0,
                                                                         .eastSlopeGradient = 0.0,
                                                                         .coarseSiliciclasticMeters = 240.0f,
                                                                         .fineSiliciclasticMeters = 160.0f,
                                                                         .lithificationFraction = 0.90f,
                                                                     });
    auto stratifiedCache = std::make_shared<stratifiedContinuum::StratifiedMatterVolumeTileCache>();
    stratifiedCache->registerMutableTile(buildOverhangTestStratifiedTile(explorer, 118.0, 120.2, 123.0));
    const surfaceExplorer::SurfaceRelief overhangRelief{
        .planetaryCells = basePlanet,
        .stratifiedContinuumCache = stratifiedCache,
        .baseRevision = 1U,
        .revision = 1U,
    };

    const VolumetricTerrainColumnGrid columnGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *basePlanet, testEarthRadiusMeters, -4, -4, 4U, &overhangRelief);
    std::uint32_t maximumVerticalCrossings = 0U;
    for (std::uint32_t cornerZ = 1U; cornerZ <= 17U; ++cornerZ) {
        for (std::uint32_t cornerX = 1U; cornerX <= 17U; ++cornerX) {
            const VolumetricTerrainColumnContext& column =
                columnGrid.cornerColumns[static_cast<std::size_t>(cornerZ) * columnGrid.cornerCountPerSide + cornerX];
            const double startY = 115.0;
            constexpr int verticalProbeSteps = 120;
            constexpr double verticalProbeStepMeters = 12.0 / static_cast<double>(verticalProbeSteps);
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
            const float averageNormalY = (mesh.vertices[mesh.triangleIndices[offset]].unitNormal.y +
                                          mesh.vertices[mesh.triangleIndices[offset + 1U]].unitNormal.y +
                                          mesh.vertices[mesh.triangleIndices[offset + 2U]].unitNormal.y) /
                                         3.0f;
            minimumOverhangNormalY = std::min(minimumOverhangNormalY, averageNormalY);
            if (averageNormalY < -0.90f) {
                ++overhangTriangleCount;
            }
        }
    }

    // Confirm a bare smooth synthetic hillside without a StratifiedMatterVolumeTile produces zero synthetic 1D
    // terraces.
    const auto bareHillPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                             .baseElevationMeters = 120.0,
                                                                             .eastSlopeGradient = 0.65,
                                                                             .coarseSiliciclasticMeters = 240.0f,
                                                                             .fineSiliciclasticMeters = 160.0f,
                                                                             .lithificationFraction = 0.90f,
                                                                             .brittleDamage = 0.0f,
                                                                         });
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext bareColumn =
        sampleVolumetricTerrainColumn(explorer, *bareHillPlanet, testEarthRadiusMeters, {6.0, 2.0}, hint, 0.25, 1.0);
    const double bareBedResidualMeters = std::abs(
        evaluateVolumetricTerrainSignedDistanceMeters(bareColumn, {6.0, bareColumn.solidBedElevationMeters, 2.0}));

    const bool passed = maximumVerticalCrossings >= 3U && overhangTriangleCount >= 8U &&
                        minimumOverhangNormalY < -0.90f && bareBedResidualMeters < 1.0e-6;
    std::printf("[volumetric-terrain] overhangs maxVerticalCrossings=%u overhangTris=%u minNormalY=%.3f "
                "bareHillResidual=%.2e m\n",
                maximumVerticalCrossings, overhangTriangleCount, minimumOverhangNormalY, bareBedResidualMeters);
    return passed;
}

[[nodiscard]] bool checkRegionalFractureAndAlluvialCoupling() {
    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto steepPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                          .baseElevationMeters = 120.0,
                                                                          .eastSlopeGradient = 1.15,
                                                                          .coarseSiliciclasticMeters = 240.0f,
                                                                          .fineSiliciclasticMeters = 160.0f,
                                                                          .lithificationFraction = 0.90f,
                                                                          .brittleDamage = 0.45f,
                                                                      });
    std::uint32_t hint = surfaceExplorer::invalidDelaunayTriangleHint;
    VolumetricTerrainColumnContext baseColumn =
        sampleVolumetricTerrainColumn(explorer, *steepPlanet, testEarthRadiusMeters, {6.0, 2.0}, hint, 0.25, 1.0);
    baseColumn.macroGradientEast = 1.15;
    baseColumn.macroGradientSouth = 0.0;
    baseColumn.regionalCanyonWallExposure = 0.0f;
    baseColumn.regionalExposedBedrockBoost = 0.0f;
    baseColumn.regionalFaultFractureWeight = 0.0f;
    baseColumn.regionalTalusDepthMeters = 0.0f;
    baseColumn.usedRegionalLandscapeSolver = false;

    baseColumn.primaryArchetype = terrainArchetypes::ArchetypeIdentifier::Fallback;
    baseColumn.isArchetypeFallbackGrey = true;
    const detail::PreparedVolumetricColumn fallbackPrepared = detail::prepareVolumetricColumn(baseColumn);
    baseColumn.isArchetypeFallbackGrey = false;
    VolumetricTerrainColumnContext regionalColumn = baseColumn;
    regionalColumn.regionalCanyonWallExposure = 0.90f;
    regionalColumn.regionalExposedBedrockBoost = 0.85f;
    regionalColumn.regionalFaultFractureWeight = 0.85f;
    regionalColumn.regionalSedimentaryBedResistance = 0.78f;
    regionalColumn.regionalTalusDepthMeters = 8.0f;
    regionalColumn.usedRegionalLandscapeSolver = true;

    const detail::PreparedVolumetricColumn basePrepared = detail::prepareVolumetricColumn(baseColumn);
    const detail::PreparedVolumetricColumn regionalPrepared = detail::prepareVolumetricColumn(regionalColumn);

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

    const bool passed = fallbackPrepared.sculptingWeight == 0.0 && fallbackPrepared.fractureActivity == 0.0 &&
                        regionalPrepared.fractureActivity > basePrepared.fractureActivity + 0.35 &&
                        regionalPrepared.talusWeight > basePrepared.talusWeight + 0.25 &&
                        alluvialPrepared.fractureActivity == 0.0 && alluvialBedErrorMeters < 1.0e-6;
    std::printf(
        "[volumetric-terrain] regional-coupling fracture=(%.2f->%.2f) talus=(%.2f->%.2f) alluvialBedErr=%.2e m\n",
        basePrepared.fractureActivity, regionalPrepared.fractureActivity, basePrepared.talusWeight,
        regionalPrepared.talusWeight, alluvialBedErrorMeters);
    return passed;
}

} // namespace

bool checkSurfaceVolumetricTerrain() {
    bool allPassed = checkTrueThreeDimensionalOverhangs();
    allPassed = volumetricCoreChecks::checkSmoothClayHillAndLocalCracks() && allPassed;
    allPassed = volumetricCoreChecks::checkSnowSheddingAndGlacierContinuity() && allPassed;
    allPassed = checkRegionalFractureAndAlluvialCoupling() && allPassed;
    allPassed = volumetricFootprintChecks::checkSteepFootprintAndSubmergedSeabed() && allPassed;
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
    allPassed = dayTimeContinuity::checkDayTimeCacheContinuityAndLocalizedInvalidation() && allPassed;
    allPassed = volumetricRendererPhaseOne::checkRendererPhaseOneVolumetricContracts() && allPassed;
    allPassed = volumetricGeologicalStackTests::checkVolumeStackBandADualContouringAndJolt() && allPassed;
    return allPassed;
}

} // namespace derivean::engine::test
